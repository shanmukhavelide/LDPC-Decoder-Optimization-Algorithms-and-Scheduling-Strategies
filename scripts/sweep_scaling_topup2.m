%% sweep_scaling_topup2.m -- SECOND top-up pass for Figs. 1-2: lifts the points that still have too few errors
% (in your data mainly the NMS + RBP tails). It ADDS new samples; nothing is overwritten.
% Needs in this folder (do NOT delete or rename them): fig12_full_results.mat (first run) and fig12_topup.mat (first top-up),
% plus the same code files as sweep_scaling_topup.m. New samples are saved in fig12_topup2.mat, and plot_fig12_pooled
% (updated version) pools ALL fig12_topup*.mat files with the first run.
% Rules: every point with fewer than TARGET_ALL total errors gets more frames (up to CAP_FRAMES per point);
%        the points near FER = 1e-4 of the paper's selected parameter (NMS-RBP: alpha=0.80) get up to TARGET_SEL errors,
%        because they decide the 1e-4 crossing in Table 3. Points with pooled FER below FER_MIN are skipped.
clear; clc; close all;
%% ----------------------------- CONFIG -----------------------------
BUDGET_H   = 4;          % hours you allow in total
TARGET_ALL = 20;         % total errors wanted at every thin point (old + top-up 1 + this pass)
TARGET_SEL = 40;         % total errors wanted near FER=1e-4 on the paper's selected parameter
FER_MIN    = 1e-5;       % ignore points whose pooled FER is below this
CAP_FRAMES = 8e5;        % maximum new frames per point (RBP: 8e5 frames = about 3 core-hours)
B = 250; RESUME = true;
ALGOS = {'NMS'}; SCHEDS = {'RBP'};
MAX_CURVES = inf;        % only for testing
%% ------------------------------------------------------------------
try, pool = gcp; nW = pool.NumWorkers; catch, nW = 1; end
[H,Rc,punct] = load_code('gps'); G = build_graph(H);
S0 = load('fig12_full_results.mat'); old = S0.res; S1 = load('fig12_topup.mat'); t1 = S1.top;
P.NMS = [0.70 0.75 0.80 0.85 0.90]; P.OMS = [0.3 0.4 0.5 0.6];
secPerFrame = struct('Flooding',0.0012,'LBP',0.0016,'RBP',0.014);
if exist('bench_speed.mat','file')
    Sb = load('bench_speed.mat'); fn = fieldnames(secPerFrame);
    for i = 1:numel(fn), if isfield(Sb.secPerFrame,fn{i}) && ~isnan(Sb.secPerFrame.(fn{i})), secPerFrame.(fn{i}) = Sb.secPerFrame.(fn{i}); end, end
end
top = struct();
if RESUME && exist('fig12_topup2.mat','file'), S2 = load('fig12_topup2.mat'); top = S2.top; end

C = zeros(0,3); costC = zeros(0,1); need = {};
for is = 1:numel(SCHEDS)
  for ia = 1:numel(ALGOS)
    A = ALGOS{ia}; s = SCHEDS{is}; O = old.(A).(s); T1 = t1.(A).(s);
    nFE0 = O.nFE + T1.nFE; nF0 = O.nF + T1.nF;                      % pooled counts so far
    if ~isfield(top,A) || ~isfield(top.(A),s)
        top.(A).(s) = struct('snr',O.snr,'nFE',zeros(size(O.nFE)),'nF',zeros(size(O.nF)),'done',false(size(O.nF,1),1));
    end
    if strcmp(A,'NMS'), if strcmp(s,'RBP'), selVal = 0.80; else, selVal = 0.85; end, else, selVal = 0.5; end
    for ip = 1:numel(P.(A))
        if top.(A).(s).done(ip), continue; end
        fer0 = max(nFE0(ip,:),0.5)./nF0(ip,:);
        tgt = TARGET_ALL*ones(1,numel(O.snr));
        if abs(P.(A)(ip) - selVal) < 1e-9, tgt(fer0 >= 3e-5 & fer0 <= 5e-4) = TARGET_SEL; end
        nd = max(tgt - nFE0(ip,:),0); nd(fer0 < FER_MIN) = 0;
        frames = min(nd./max(fer0,FER_MIN), CAP_FRAMES);
        C(end+1,:) = [is ia ip]; costC(end+1) = sum(frames)*secPerFrame.(s); need{end+1} = nd; %#ok<SAGROW>
    end
  end
end
nC = min(size(C,1), MAX_CURVES);
fprintf('%d curves to lift, estimated %.1f core-hours = about %.1f h on %d workers (budget %.1f h)\n', ...
        size(C,1), sum(costC)/3600, sum(costC)/3600/nW, nW, BUDGET_H);
if sum(costC)/3600/nW > BUDGET_H, fprintf('NOTE: the estimate exceeds the budget; time limits will cut the thinnest points short.\n'); end
T0 = tic;
for c = 1:nC
    is = C(c,1); ia = C(c,2); ip = C(c,3); s = SCHEDS{is}; A = ALGOS{ia}; O = old.(A).(s); nd = need{c};
    act = find(nd > 0);
    if isempty(act), top.(A).(s).done(ip) = true; continue; end
    remT = BUDGET_H*3600 - toc(T0); share = 0.9*remT*costC(c)/max(sum(costC(c:nC)),1);
    allow = max(min(share, 2*costC(c)/nW + 120), 90);
    tp = max(allow/ceil(numel(act)/nW), 15);
    par = P.(A)(ip); nfe = zeros(1,numel(O.snr)); nf = nfe; snr = O.snr;
    sd0 = 9000000 + 100000*ia + 10000*is + 1000*ip; t1c = tic;      % seeds disjoint from the first run and top-up 1
    parfor k = 1:numel(snr)
        if nd(k) > 0
            r = simulate_point(G,A,par,s,10,snr(k),Rc,punct,nd(k),CAP_FRAMES,B,sd0+k,tp);
            nfe(k) = r.nFE; nf(k) = r.nF;
        end
    end
    top.(A).(s).nFE(ip,:) = top.(A).(s).nFE(ip,:) + nfe; top.(A).(s).nF(ip,:) = top.(A).(s).nF(ip,:) + nf;
    top.(A).(s).done(ip) = true; save('fig12_topup2.mat','top');
    fprintf('[%d/%d] %s %-8s param %.2f: %d points lifted in %.1f min (allowed %.1f) | elapsed %.2f h of %.1f h\n', ...
            c,nC,A,s,par,numel(act),toc(t1c)/60,allow/60,toc(T0)/3600,BUDGET_H);
end
save('fig12_topup2.mat','top');
fprintf('\nFinished. Plotting (pools the first run, top-up 1 and top-up 2)...\n');
plot_fig12_pooled;
