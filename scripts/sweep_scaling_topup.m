%% sweep_scaling_topup.m -- improve the accuracy of Figs. 1 and 2 by ADDING new samples to your earlier results
% Needs in this folder: fig12_full_results.mat (your earlier overnight run), simulate_point.m (13-arg version), the decoders,
% ldpc_rbp_mex (compiled), crossing_info.m, plot_fig12_pooled.m.
% New samples use new random seeds and are saved in fig12_topup.mat; plot_fig12_pooled POOLS old + new (counts add up).
% Where the time goes:
%   1) every point inside the plotted range (old FER >= RANGE_MIN) is topped up to TARGET_MAIN errors in total  -> fixes the noise
%      that made alpha = 0.90 look best in places;
%   2) points just BELOW the old range get extra frames so the curves reach lower  -> fixes curves that ended early:
%      Flooding/LBP up to TARGET_TAIL errors (at most TAIL_FRAMES frames), RBP only up to TAIL_RBP_FRAMES frames;
%   3) time is shared between curves in proportion to their estimated cost; saves after every curve; resumes if re-run.
clear; clc; close all;
%% ----------------------------- CONFIG -----------------------------
BUDGET_H        = 10;       % hours you allow in total
TARGET_MAIN     = 100;      % total errors wanted per visible point (old + new); relative std error 1/sqrt(100) = 10%
TARGET_TAIL     = 15;       % total errors wanted for points below the old range (Flooding, LBP)
TAIL_FRAMES     = 1.5e6;    % max new frames per tail point (Flooding, LBP)
TAIL_RBP_TARGET = 5;        % errors wanted for RBP tail points ...
TAIL_RBP_FRAMES = 1.5e5;    % ... using at most this many new frames (RBP is ~10x slower per frame)
RANGE_MIN       = 1.5e-4;   % old FER >= this counts as "inside the range"
B = 250; RESUME = true;
ALGOS  = {'NMS','OMS'}; SCHEDS = {'Flooding','LBP','RBP'};
MAX_CURVES = inf;           % only for testing
%% ------------------------------------------------------------------
try, pool = gcp; nW = pool.NumWorkers; catch, nW = 1; end
[H,Rc,punct] = load_code('gps'); G = build_graph(H);
S0 = load('fig12_full_results.mat'); old = S0.res;
P.NMS = [0.70 0.75 0.80 0.85 0.90]; P.OMS = [0.3 0.4 0.5 0.6];
secPerFrame = struct('Flooding',0.0012,'LBP',0.0016,'RBP',0.014);   % rough, used only to share time between curves
top = struct();
if RESUME && exist('fig12_topup.mat','file'), S1 = load('fig12_topup.mat'); top = S1.top; end

% ---- list the curves (one curve = one parameter value of one algo/scheduler) with their needs ----
C = zeros(0,3); costC = zeros(0,1); need = {}; capF = {};
for is = 1:numel(SCHEDS)
  for ia = 1:numel(ALGOS)
    A = ALGOS{ia}; s = SCHEDS{is}; O = old.(A).(s);
    if ~isfield(top,A) || ~isfield(top.(A),s)
        top.(A).(s) = struct('snr',O.snr,'nFE',zeros(size(O.nFE)),'nF',zeros(size(O.nF)),'done',false(size(O.nF,1),1));
    end
    for ip = 1:numel(P.(A))
        if top.(A).(s).done(ip), continue; end
        fer0 = max(O.nFE(ip,:),0.5)./O.nF(ip,:); inRange = fer0 >= RANGE_MIN;
        nd = zeros(1,numel(O.snr)); cp = zeros(1,numel(O.snr));
        nd(inRange) = max(TARGET_MAIN - O.nFE(ip,inRange), 0); cp(inRange) = 3e7;
        tail = ~inRange;
        if strcmp(s,'RBP')
            tail = tail & (fer0 >= 2e-5);                           % only the first points below the range
            nd(tail) = max(TAIL_RBP_TARGET - O.nFE(ip,tail), 0); cp(tail) = TAIL_RBP_FRAMES;
        else
            nd(tail) = max(TARGET_TAIL - O.nFE(ip,tail), 0); cp(tail) = TAIL_FRAMES;
        end
        frames = min(nd./max(fer0,2e-6), cp);                       % frames expected to be needed (capped)
        C(end+1,:) = [is ia ip]; costC(end+1) = sum(frames)*secPerFrame.(s); need{end+1} = nd; capF{end+1} = cp; %#ok<SAGROW>
    end
  end
end
nC = min(size(C,1), MAX_CURVES);
fprintf('%d curves to top up, estimated %.1f core-hours = about %.1f h on %d workers (budget %.1f h)\n', ...
        size(C,1), sum(costC)/3600, sum(costC)/3600/nW, nW, BUDGET_H);
if sum(costC)/3600/nW > BUDGET_H, fprintf('NOTE: the estimate exceeds the budget; the time limits will cut the lowest-FER points short.\n'); end
T0 = tic;
for c = 1:nC
    is = C(c,1); ia = C(c,2); ip = C(c,3); s = SCHEDS{is}; A = ALGOS{ia}; O = old.(A).(s); nd = need{c}; cp = capF{c};
    act = find(nd > 0);
    if isempty(act), top.(A).(s).done(ip) = true; continue; end
    remT = BUDGET_H*3600 - toc(T0); share = 0.9*remT*costC(c)/max(sum(costC(c:nC)),1);
    allow = max(min(share, 2*costC(c)/nW + 120), 90);               % seconds of wall-clock for this curve
    tp = max(allow/ceil(numel(act)/nW), 15);                        % per-point time limit
    par = P.(A)(ip); nfe = zeros(1,numel(O.snr)); nf = nfe; snr = O.snr;
    sd0 = 5000000 + 100000*ia + 10000*is + 1000*ip; t1 = tic;       % seeds disjoint from the first run
    parfor k = 1:numel(snr)
        if nd(k) > 0
            r = simulate_point(G,A,par,s,10,snr(k),Rc,punct,nd(k),cp(k),B,sd0+k,tp);
            nfe(k) = r.nFE; nf(k) = r.nF;
        end
    end
    top.(A).(s).nFE(ip,:) = top.(A).(s).nFE(ip,:) + nfe; top.(A).(s).nF(ip,:) = top.(A).(s).nF(ip,:) + nf;
    top.(A).(s).done(ip) = true; save('fig12_topup.mat','top');
    fprintf('[%d/%d] %s %-8s param %.2f: %d points topped up in %.1f min (allowed %.1f) | elapsed %.2f h of %.1f h\n', ...
            c,nC,A,s,par,numel(act),toc(t1)/60,allow/60,toc(T0)/3600,BUDGET_H);
end
save('fig12_topup.mat','top');
fprintf('\nFinished. Plotting...\n');
plot_fig12_pooled;
