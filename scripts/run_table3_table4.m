%% run_table3_table4.m -- Table 3 (GPS L1C) and Table 4 (cropped 5G NR BG1):
%  Eb/N0 required for FER = 1e-4, for SP / NMS / OMS x Flooding / LBP / RBP, Imax = 10 and 25.
%  Each combination is simulated on a FINE grid (step 0.1 dB) in a +-WINDOW dB window around the paper's value.
%  The window only decides WHERE we sample; the crossing and its uncertainty come from our own data.
%  Time-budgeted, saves after every combination, can resume.  Results from different PCs are POOLED later.
%
%  HOW TO USE:  1) mex -O ldpc_rbp_mex.c   (once; needed for fast RBP)    2) smoke_test    3) edit CONFIG, run this file
clear; clc; close all;
%% ----------------------------- CONFIG (edit only this block) -----------------------------
CODE     = 'nr';                      % 'gps' -> Table 3      'nr' -> Table 4
ALGOS    = {'SP','NMS','OMS'};         % e.g. split across PCs: {'SP'} / {'NMS'} / {'OMS'}
SCHEDS   = {'Flooding','LBP','RBP'};   % e.g. {'Flooding','LBP'} on one PC and {'RBP'} on another
IMAXS    = [10 25];
BUDGET_H = 9;                          % hours THIS run may use in total
TAG      = 'A';                        % unique label per PC / per run (becomes part of the output file name)
WINDOW   = 0.4;  STEP = 0.1;           % sampling window (dB) around the paper's value, and grid step
minFE    = 100;  B = 250;  RESUME = true;
%% -----------------------------------------------------------------------------------------
try, pool = gcp; nW = pool.NumWorkers; catch, nW = 1; end
[H,Rc,punct,name] = load_code(CODE); G = build_graph(H);
fprintf('%s | algos %s | scheds %s | Imax %s | budget %.1f h | %d workers\n',name,strjoin(ALGOS,','),strjoin(SCHEDS,','),mat2str(IMAXS),BUDGET_H,nW);
outfile = sprintf('tbl34_%s_%s.mat',CODE,TAG);
RES = struct(); if RESUME && exist(outfile,'file'), S = load(outfile); RES = S.RES; end
tagseed = mod(sum(double(TAG))*1000003 + 777, 2^31-100000);
wS = struct('Flooding',1,'LBP',1,'RBP',3);

C = zeros(0,3);
for ia = 1:numel(ALGOS), for is = 1:numel(SCHEDS), for ii = 1:numel(IMAXS), C(end+1,:) = [ia is ii]; end, end, end %#ok<SAGROW>
nC = size(C,1); wC = zeros(nC,1);
for c = 1:nC, wC(c) = wS.(SCHEDS{C(c,2)}) * (1 + 0.5*strcmp(ALGOS{C(c,1)},'SP')); end
T0 = tic;
for c = 1:nC
    algo = ALGOS{C(c,1)}; sched = SCHEDS{C(c,2)}; Imax = IMAXS(C(c,3)); itag = sprintf('I%d',Imax);
    if is_done(RES,CODE,algo,sched,itag), continue; end
    remW = 0;
    for d = c:nC
        if ~is_done(RES,CODE,ALGOS{C(d,1)},SCHEDS{C(d,2)},sprintf('I%d',IMAXS(C(d,3)))), remW = remW + wC(d); end
    end
    remT  = BUDGET_H*3600 - toc(T0);
    allow = max(0.9*remT*wC(c)/remW, 60);
    centre = paper_cross(CODE,algo,sched,Imax);
    gdb   = round((centre-WINDOW:STEP:centre+WINDOW)*100)/100;       % fine grid around the paper's value
    tp    = max(allow/ceil(numel(gdb)/nW), 15);
    par   = get_par(algo,sched,CODE);
    sd0   = mod(tagseed + 100000*C(c,1) + 10000*C(c,2) + 1000*C(c,3), 2^31-100000);
    nfe = zeros(1,numel(gdb)); nf = nfe; sit = nfe; t1 = tic;
    parfor k = 1:numel(gdb)
        r = simulate_point(G,algo,par,sched,Imax,gdb(k),Rc,punct,minFE,5e7,B,sd0+k,tp);
        nfe(k) = r.nFE; nf(k) = r.nF; sit(k) = r.sumIt;
    end
    RES.(CODE).(algo).(sched).(itag) = struct('snr',gdb,'nFE',nfe,'nF',nf,'sumIt',sit,'par',par,'Imax',Imax);
    save(outfile,'RES');
    [x,sg,stt] = crossing_info(gdb,nfe,nf,1e-4);
    fprintf('[%d/%d] %s %-4s %-8s Imax=%d : crossing %.2f +- %.2f dB (paper %.2f) [%s] | %.1f min | elapsed %.2f h of %.1f h\n', ...
            c,nC,CODE,algo,sched,Imax,x,sg,centre,stt,toc(t1)/60,toc(T0)/3600,BUDGET_H);
end
fprintf('\nFinished. Result file: %s  (send this file to the project lead)\n',outfile);
plot_table34;
