%% run_fig3_fig4.m -- Fig. 3 (GPS L1C) and Fig. 4 (cropped 5G NR BG1): FER vs Eb/N0
%  SP / NMS / OMS  x  Flooding / LBP / RBP,  Imax = 10 and 25.   (Choi et al., ICT Express 2026)
%  Time-budgeted, saves after every finished curve, and can resume.  Results from different PCs are POOLED later.
%
%  HOW TO USE:  1) mex -O ldpc_rbp_mex.c   (once; needed for fast RBP)    2) smoke_test    3) edit CONFIG, run this file
clear; clc; close all;
%% ----------------------------- CONFIG (edit only this block) -----------------------------
CODE     = 'nr';                       % 'gps' -> Fig. 3        'nr' -> Fig. 4
ALGOS    = {'SP'};         % e.g. split across PCs: {'SP'} / {'NMS'} / {'OMS'}
SCHEDS   = {'Flooding','LBP','RBP'};   % e.g. {'Flooding','LBP'} on one PC and {'RBP'} on another
IMAXS    = [10 25];
BUDGET_H = 6;                          % hours THIS run may use in total
TAG      = 'F2';                       % unique label per PC / per run (becomes part of the output file name)
minFE    = 100;                        % target frame errors per point (relative std error = 1/sqrt(100) = 10%)
B        = 250;                        % frames per batch (lower it if MATLAB runs out of memory)
RESUME   = true;                       % continue from an existing output file of the same CODE and TAG
%% -----------------------------------------------------------------------------------------
try, pool = gcp; nW = pool.NumWorkers; catch, nW = 1; end
[H,Rc,punct,name] = load_code(CODE); G = build_graph(H);
fprintf('%s | algos %s | scheds %s | Imax %s | budget %.1f h | %d workers\n',name,strjoin(ALGOS,','),strjoin(SCHEDS,','),mat2str(IMAXS),BUDGET_H,nW);
outfile = sprintf('fig4_%s_%s.mat',CODE,TAG);
RES = struct(); if RESUME && exist(outfile,'file'), S = load(outfile); RES = S.RES; end
tagseed = mod(sum(double(TAG))*1000003, 2^31-100000);
wS = struct('Flooding',1,'LBP',1,'RBP',3);              % relative cost of a curve (RBP ~3x, SP a bit more: tanh)

C = zeros(0,3);                                          % curves: [algo sched imax] indices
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
    allow = max(0.9*remT*wC(c)/remW, 60);                 % wall-clock seconds this curve may use
    gdb   = 1:0.25:(3.75 + 0.25*strcmp(algo,'OMS'));      % Eb/N0 grid [dB]
    tp    = max(allow/ceil(numel(gdb)/nW), 15);           % time limit per point (s)
    par   = get_par(algo,sched,CODE);
    sd0   = mod(tagseed + 100000*C(c,1) + 10000*C(c,2) + 1000*C(c,3), 2^31-100000);
    nfe = zeros(1,numel(gdb)); nf = nfe; sit = nfe; t1 = tic;
    parfor k = 1:numel(gdb)
        r = simulate_point(G,algo,par,sched,Imax,gdb(k),Rc,punct,minFE,5e6,B,sd0+k,tp);
        nfe(k) = r.nFE; nf(k) = r.nF; sit(k) = r.sumIt;
    end
    RES.(CODE).(algo).(sched).(itag) = struct('snr',gdb,'nFE',nfe,'nF',nf,'sumIt',sit,'par',par,'Imax',Imax);
    save(outfile,'RES');
    fprintf('[%d/%d] %s %-4s %-8s Imax=%d done in %.1f min (allowed %.1f) | elapsed %.2f h of %.1f h\n', ...
            c,nC,CODE,algo,sched,Imax,toc(t1)/60,allow/60,toc(T0)/3600,BUDGET_H);
end
fprintf('\nFinished. Result file: %s  (send this file to the project lead)\n',outfile);
plot_fig34;                                              % plots whatever is available in this folder