%% sweep_scaling_overnight.m -- Figs. 1 and 2 of Choi et al. (GPS L1C, Imax = 10), time-budgeted run
% Needs: simulate_point.m (13-arg version), compiled ldpc_rbp_mex, plot_fig12.m, gps_l1c_H.txt
% It spends BUDGET_H hours in total, giving each curve a time share (RBP gets 3x), saves after every curve.
% If it stops for any reason, run it again (RESUME = true) or call plot_fig12 to plot what exists.
clear; clc; close all;
BUDGET_H = 6.5;          
RESUME   = true;         
minFE = 100; maxFrames = 5e6; B = 250; Imax = 10;
pool = gcp; nW = pool.NumWorkers;
[H,R,punct] = load_code('gps'); G = build_graph(H);
scheds = {'Flooding','LBP','RBP'}; wgt = [1 1 3];
algos  = {'NMS','OMS'}; P.NMS = [0.70 0.75 0.80 0.85 0.90]; P.OMS = [0.3 0.4 0.5 0.6];
grids.NMS = struct('Flooding',1.5:0.25:4,'LBP',1.5:0.25:3.5,'RBP',1.5:0.25:3.5);
grids.OMS = struct('Flooding',1.5:0.25:3.5,'LBP',1.0:0.25:2.75,'RBP',1.5:0.25:4.5);

res = struct();
if RESUME && exist('fig12_full_partial.mat','file'), S = load('fig12_full_partial.mat'); res = S.res; end
for a = 1:2
    for is = 1:3
        A = algos{a}; s = scheds{is}; g = grids.(A).(s);
        if ~isfield(res,A) || ~isfield(res.(A),s)
            n = numel(P.(A));
            res.(A).(s) = struct('snr',g,'fer',nan(n,numel(g)),'nFE',zeros(n,numel(g)),'nF',zeros(n,numel(g)));
        end
    end
end
C = zeros(0,3);                                   % list of curves [algo sched param]
for a = 1:2, for is = 1:3, for ip = 1:numel(P.(algos{a})), C(end+1,:) = [a is ip]; end, end, end %#ok<SAGROW>
nC = size(C,1); T0 = tic;

for c = 1:nC
    done = false(nC,1);
    for d = 1:nC, done(d) = ~isnan(res.(algos{C(d,1)}).(scheds{C(d,2)}).fer(C(d,3),1)); end
    if done(c), continue; end
    a = C(c,1); is = C(c,2); ip = C(c,3); A = algos{a}; s = scheds{is}; g = res.(A).(s).snr;
    todo = ~done & ((1:nC)' >= c);
    remW = sum(wgt(C(todo,2)));                   % weight of curves still to do (incl. this one)
    remT = BUDGET_H*3600 - toc(T0);
    allow = max(0.9*remT*wgt(is)/remW, 60);       % wall-clock seconds for this curve
    tp = max(allow/ceil(numel(g)/nW), 15);        % per-point time limit (s)
    par = P.(A)(ip); fer = zeros(1,numel(g)); nfe = fer; nf = fer; t1 = tic;
    parfor k = 1:numel(g)
        r = simulate_point(G,A,par,s,Imax,g(k),R,punct,minFE,maxFrames,B,100000*a+10000*is+1000*ip+k,tp);
        fer(k) = r.fer; nfe(k) = r.nFE; nf(k) = r.nF;
    end
    res.(A).(s).fer(ip,:) = fer; res.(A).(s).nFE(ip,:) = nfe; res.(A).(s).nF(ip,:) = nf;
    save('fig12_full_partial.mat','res');
    fprintf('[%d/%d] %s %-8s param %.2f done in %.1f min (budget %.1f min) | total %.2f h of %.1f h\n', ...
            c,nC,A,s,par,toc(t1)/60,allow/60,toc(T0)/3600,BUDGET_H);
end
save('fig12_full_results.mat','res');
plot_fig12('fig12_full_results.mat');
fprintf('\nALL DONE. Files: fig1_final.png, fig2_final.png (+ .fig), fig12_full_results.mat in %s\n',pwd);
