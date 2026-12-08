%% run_table5_table6.m -- Table 5 (GPS L1C) and Table 6 (cropped 5G NR BG1):
%  average number of decoding iterations at Eb/N0 = 2 dB and 3 dB, Imax = 10,
%  for SP / NMS / OMS x Flooding / LBP / RBP.  (Choi et al., ICT Express 2026)
%  The paper collects 150 frame errors per point; we do the same (minFE = 150) unless the time limit hits first.
%  Time-budgeted, saves after every combination, can resume.  Results from different PCs are POOLED later.
%
%  HOW TO USE:  1) mex -O ldpc_rbp_mex.c   (once; needed for fast RBP)    2) smoke_test    3) edit CONFIG, run this file
%  Output file: tbl56_<CODE>_<TAG>.mat   -> then run plot_table56
clear; clc; close all;
%% ----------------------------- CONFIG (edit only this block) -----------------------------
CODE     = 'nr';                       % 'gps' -> Table 5      'nr' -> Table 6
ALGOS    = {'SP','NMS','OMS'};         % e.g. split across PCs: {'SP'} / {'NMS'} / {'OMS'}
SCHEDS   = {'Flooding','LBP','RBP'};   % e.g. {'Flooding','LBP'} on one PC and {'RBP'} on another
IMAX     = 10;                         % Tables 5-6 use Imax = 10
SNRS     = [2 3];                      % Eb/N0 points [dB]
BUDGET_H = 2;                          % hours THIS run may use in total
TAG      = 'A';                        % unique label per PC / per run
minFE    = 150;  B = 250;  RESUME = true;
%% -----------------------------------------------------------------------------------------
try, pool = gcp; nW = pool.NumWorkers; catch, nW = 1; end
[H,Rc,punct,name] = load_code(CODE); G = build_graph(H);
fprintf('%s | algos %s | scheds %s | Imax %d | SNR %s | budget %.1f h | %d workers\n', ...
        name,strjoin(ALGOS,','),strjoin(SCHEDS,','),IMAX,mat2str(SNRS),BUDGET_H,nW);
outfile = sprintf('tbl56_%s_%s.mat',CODE,TAG);
RES = struct(); if RESUME && exist(outfile,'file'), S = load(outfile); RES = S.RES; end
tagseed = mod(sum(double(TAG))*1000003 + 4242, 2^31-100000);
wS = struct('Flooding',1,'LBP',1,'RBP',3);
itag = sprintf('I%d',IMAX);

C = zeros(0,2);                                          % combinations: [algo sched]
for ia = 1:numel(ALGOS), for is = 1:numel(SCHEDS), C(end+1,:) = [ia is]; end, end %#ok<SAGROW>
nC = size(C,1); wC = zeros(nC,1);
for c = 1:nC, wC(c) = wS.(SCHEDS{C(c,2)}) * (1 + 0.5*strcmp(ALGOS{C(c,1)},'SP')); end
T0 = tic;
for c = 1:nC
    algo = ALGOS{C(c,1)}; sched = SCHEDS{C(c,2)};
    if is_done(RES,CODE,algo,sched,itag), continue; end
    remW = 0;
    for d = c:nC
        if ~is_done(RES,CODE,ALGOS{C(d,1)},SCHEDS{C(d,2)},itag), remW = remW + wC(d); end
    end
    remT  = BUDGET_H*3600 - toc(T0);
    allow = max(0.9*remT*wC(c)/remW, 30);                % seconds this combination may use
    tp    = max(allow/ceil(numel(SNRS)/nW), 15);         % time limit per point (s)
    par   = get_par(algo,sched,CODE);
    sd0   = mod(tagseed + 100000*C(c,1) + 10000*C(c,2), 2^31-100000);
    nfe = zeros(1,numel(SNRS)); nf = nfe; sit = nfe; t1 = tic;
    parfor k = 1:numel(SNRS)
        r = simulate_point(G,algo,par,sched,IMAX,SNRS(k),Rc,punct,minFE,5e7,B,sd0+k,tp);
        nfe(k) = r.nFE; nf(k) = r.nF; sit(k) = r.sumIt;
    end
    RES.(CODE).(algo).(sched).(itag) = struct('snr',SNRS,'nFE',nfe,'nF',nf,'sumIt',sit,'par',par,'Imax',IMAX);
    save(outfile,'RES');
    fprintf('[%d/%d] %s %-4s %-8s | avg iters %.2f (2 dB), %.2f (3 dB) | errors %d / %d | %.1f min | elapsed %.2f h of %.1f h\n', ...
            c,nC,CODE,algo,sched,sit(1)/nf(1),sit(2)/nf(2),nfe(1),nfe(2),toc(t1)/60,toc(T0)/3600,BUDGET_H);
end
fprintf('\nFinished. Result file: %s  (send this file to the project lead)\n',outfile);
plot_table56;
