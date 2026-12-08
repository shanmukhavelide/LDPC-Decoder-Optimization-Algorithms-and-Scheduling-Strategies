%% run_all.m  -- reproduces Figs. 3-4 and Tables 3-6 of Choi et al., ICT Express 2026
% Setup once:  mex -O ldpc_rbp_mex.c      (needed for RBP only)
clear; clc;
cfg.quick     = true;                 % true = fast, noisy preview
cfg.minFE     = 150;  cfg.maxFrames = 2e6;  cfg.B = 2000;
if cfg.quick, cfg.minFE = 30; cfg.maxFrames = 2e5; end
codes  = {'gps','nr'}; algos = {'SP','NMS','OMS'}; scheds = {'Flooding','LBP','RBP'}; Imaxs = [10 25];
hasMex = exist('ldpc_rbp_mex','file') == 3;
if ~hasMex, warning('ldpc_rbp_mex not compiled: RBP skipped.'); end
Rs = struct();
for ci = 1:2
    code = codes{ci}; [H,R,punct,name] = load_code(code); G = build_graph(H);
    for ia = 1:3, for is = 1:3
        algo = algos{ia}; sched = scheds{is};
        if strcmp(sched,'RBP') && ~hasMex, continue; end
        par = get_par(algo,sched,code);
        top = 4 + 0.5*strcmp(code,'nr');                     % grid end (dB)
        if strcmp(algo,'OMS') && strcmp(sched,'RBP'), top = 5 + 1.5*strcmp(code,'nr'); end
        grid = 1:0.25:top;
        for Imax = Imaxs
            fer = zeros(size(grid)); itv = fer; nfe = fer;
            parfor k = 1:numel(grid)
                r = simulate_point(G,algo,par,sched,Imax,grid(k),R,punct,cfg.minFE,cfg.maxFrames,cfg.B,100*ci+10*ia+k);
                fer(k) = r.fer; itv(k) = r.avgIter; nfe(k) = r.nFE;
            end
            fprintf('%s %-3s %-8s Imax=%2d done\n',code,algo,sched,Imax);
            Rs.(code).(algo).(sched).(sprintf('I%d',Imax)) = struct('snr',grid,'fer',fer,'it',itv,'nfe',nfe);
        end
    end, end
end
save('ldpc_results.mat','Rs','cfg');

%% Tables 3/4 (required Eb/N0 @ FER=1e-4) and 5/6 (avg iterations, Imax=10)
for ci = 1:2
    code = codes{ci}; fprintf('\n=== Required Eb/N0 [dB] @ FER=1e-4 (%s)  [Table %d] ===\n',code,3+(ci-1));
    fprintf('%-5s | Imax=10: Flood   LBP   RBP | Imax=25: Flood   LBP   RBP\n','');
    for ia = 1:3
        row = nan(1,6);
        for ii = 1:2, for is = 1:3
            if isfield(Rs.(code).(algos{ia}),scheds{is})
                d = Rs.(code).(algos{ia}).(scheds{is}).(sprintf('I%d',Imaxs(ii)));
                row((ii-1)*3+is) = ebn0_at_fer(d.snr,d.fer,1e-4);
            end
        end, end
        fprintf('%-5s | %8.2f %6.2f %6.2f | %8.2f %6.2f %6.2f\n',algos{ia},row);
    end
    fprintf('\n=== Avg iterations, Imax=10 (%s)  [Table %d] ===\n',code,5+(ci-1));
    fprintf('%-5s | 2dB: Flood  LBP  RBP | 3dB: Flood  LBP  RBP\n','');
    for ia = 1:3
        row = nan(1,6);
        for ie = 1:2, for is = 1:3
            if isfield(Rs.(code).(algos{ia}),scheds{is})
                d = Rs.(code).(algos{ia}).(scheds{is}).I10;
                row((ie-1)*3+is) = interp1(d.snr,d.it,1+ie);   % 2 dB, 3 dB
            end
        end, end
        fprintf('%-5s | %9.2f %5.2f %5.2f | %9.2f %5.2f %5.2f\n',algos{ia},row);
    end
end

%% Figs. 3 / 4
mk = struct('Flooding','o','LBP','*','RBP','^'); lsty = {'-','--'};
for ci = 1:2
    code = codes{ci}; figure('Name',sprintf('Fig %d',3+ci-1),'Position',[50 50 1400 420]);
    for ia = 1:3
        subplot(1,3,ia); hold on; h = []; lg = {};
        for is = 1:3, for ii = 1:2
            if ~isfield(Rs.(code).(algos{ia}),scheds{is}), continue; end
            d = Rs.(code).(algos{ia}).(scheds{is}).(sprintf('I%d',Imaxs(ii)));
            hh = semilogy(d.snr,d.fer,[lsty{ii} mk.(scheds{is})],'Color','k','MarkerSize',5);
            h(end+1) = hh; lg{end+1} = sprintf('%s, I_{max}=%d',scheds{is},Imaxs(ii)); %#ok<SAGROW>
        end, end
        set(gca,'YScale','log'); grid on; ylim([1e-5 1]); xlabel('E_b/N_0 [dB]'); ylabel('FER');
        title(algos{ia}); legend(h,lg,'Location','southwest','FontSize',7);
    end
end
