%% run_sp_rbp_upi.m -- SP + RBP ONLY, with a shorter RBP iteration (upi = UPI_FRAC * E message updates per iteration).
%  Question tested: does the paper's SP+RBP crossing (2.90 dB at Imax 10 AND 25) appear when one RBP iteration is shorter than E updates?
%  Same method as run_table3_table4.m (fine grid around the paper's value, time-budgeted, resumable), but:
%    - only SP x RBP, Imax = 10 and 25;   - output file sprbp_<code>_<TAG>.mat  (NOT tbl34_*, so it can never be pooled with baseline runs);
%    - no plot_table34 at the end (it would mix variant and baseline) - a summary is printed instead.
%  HOW TO USE: put this file in the table3_table4_package folder (v2),  mex -O ldpc_rbp_mex.c  (once),  edit CONFIG, run.
clear; clc; close all;
%% ----------------------------- CONFIG (edit only this block) -----------------------------
CODE     = 'gps';                      % 'gps' -> Table 3      'nr' -> Table 4
ALGOS    = {'SP'};                     % this script is for SP+RBP only
SCHEDS   = {'RBP'};
IMAXS    = [10 25];
BUDGET_H = 4;                          % hours THIS run may use in total
TAG      = 'UPIHALF';                        % unique label per PC / per run (becomes part of the output file name)
WINDOW   = 0.6;  STEP = 0.1;           % sampling window (dB) around the paper's value, and grid step
minFE    = 100;  B = 250;  RESUME = true;
UPI_FRAC = 0.5;                        % one RBP iteration = UPI_FRAC*E message updates (0.5 = E/2; 0.6 also worth a run, with TAG 'UPI06')
%% -----------------------------------------------------------------------------------------
try, pool = gcp; nW = pool.NumWorkers; catch, nW = 1; end
[H,Rc,punct,name] = load_code(CODE); G = build_graph(H);
RBP_OPTS = [0 0 0 round(UPI_FRAC*G.E)];   % [clipT clipL resMode upi] : only upi is changed
fprintf('RBP iteration = %d message updates (E = %d)\n',RBP_OPTS(4),G.E);
if exist('ldpc_rbp_mex','file') ~= 3, error('Compile first:  mex -O ldpc_rbp_mex.c'); end
fprintf('%s | algos %s | scheds %s | Imax %s | budget %.1f h | %d workers\n',name,strjoin(ALGOS,','),strjoin(SCHEDS,','),mat2str(IMAXS),BUDGET_H,nW);
outfile = sprintf('sprbp_%s_%s.mat',CODE,TAG);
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
    ropts = []; if strcmp(sched,'RBP'), ropts = RBP_OPTS; end
    nfe = zeros(1,numel(gdb)); nf = nfe; sit = nfe; t1 = tic;
    parfor k = 1:numel(gdb)
        r = simulate_point(G,algo,par,sched,Imax,gdb(k),Rc,punct,minFE,5e7,B,sd0+k,tp,ropts);
        nfe(k) = r.nFE; nf(k) = r.nF; sit(k) = r.sumIt;
    end
    RES.(CODE).(algo).(sched).(itag) = struct('snr',gdb,'nFE',nfe,'nF',nf,'sumIt',sit,'par',par,'Imax',Imax,'opts',ropts);
    save(outfile,'RES');
    [x,sg,stt] = crossing_info(gdb,nfe,nf,1e-4);
    fprintf('[%d/%d] %s %-4s %-8s Imax=%d : crossing %.2f +- %.2f dB (paper %.2f) [%s] | %.1f min | elapsed %.2f h of %.1f h\n', ...
            c,nC,CODE,algo,sched,Imax,x,sg,centre,stt,toc(t1)/60,toc(T0)/3600,BUDGET_H);
end
fprintf('\nFinished. Result file: %s  (send this file to the project lead; baseline files are tbl34_*.mat)\n',outfile);

fprintf('\n=== SP+RBP, upi = %d (%.2f E): Eb/N0 [dB] for FER = 1e-4  (paper 2.90 at both Imax; our baseline 2.53 / 2.64) ===\n',RBP_OPTS(4),UPI_FRAC);
for Imax = IMAXS
    R = RES.(CODE).SP.RBP.(sprintf('I%d',Imax));
    [x,sg,stt] = crossing_info(R.snr,R.nFE,R.nF,1e-4);
    fprintf('Imax=%2d : %.2f +- %.2f dB [%s] | avg iterations (own unit) at lowest point: %.2f\n',Imax,x,sg,stt,R.sumIt(1)/R.nF(1));
end

function tf = is_done(RES,code,algo,sched,itag)   % local copy so this script does not depend on is_done.m
tf = isfield(RES,code) && isfield(RES.(code),algo) && isfield(RES.(code).(algo),sched) && isfield(RES.(code).(algo).(sched),itag);
end