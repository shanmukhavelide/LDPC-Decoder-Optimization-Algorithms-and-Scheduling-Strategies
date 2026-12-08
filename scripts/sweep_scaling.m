%% sweep_scaling.m -- Figs. 1 and 2: NMS alpha / OMS beta sweeps, GPS L1C code, Imax = 10
clear; clc; minFE = 150; maxFrames = 2e6; B = 2000;
[H,R,punct] = load_code('gps'); G = build_graph(H);
scheds = {'Flooding','LBP','RBP'};
cfgs = {'NMS',[0.70 0.75 0.80 0.85 0.90]; 'OMS',[0.3 0.4 0.5 0.6]};
mk = {'o','^','d','s','*'};
for f = 1:2
    algo = cfgs{f,1}; ps = cfgs{f,2}; figure('Name',sprintf('Fig %d',f),'Position',[50 50 1400 420]);
    for is = 1:3
        sched = scheds{is}; subplot(1,3,is); hold on; h = []; lg = {};
        if exist('ldpc_rbp_mex','file') ~= 3 && is == 3, title('RBP skipped (no MEX)'); continue; end
        grid = 1.5:0.25:(4 + 0.5*(f==2 && is==3));
        for ip = 1:numel(ps)
            fer = zeros(size(grid));
            parfor k = 1:numel(grid)
                r = simulate_point(G,algo,ps(ip),sched,10,grid(k),R,punct,minFE,maxFrames,B,7*k+ip);
                fer(k) = r.fer;
            end
            h(end+1) = semilogy(grid,fer,['-' mk{ip}],'MarkerSize',5); %#ok<SAGROW>
            lg{end+1} = sprintf('%s = %.2f',char(945+ (f==2)),ps(ip)); %#ok<SAGROW>
        end
        set(gca,'YScale','log'); grid on; ylim([1e-5 1]); xlabel('E_b/N_0 [dB]'); ylabel('FER');
        title(sprintf('%s with %s',algo,sched)); legend(h,lg,'Location','southwest');
    end
end
