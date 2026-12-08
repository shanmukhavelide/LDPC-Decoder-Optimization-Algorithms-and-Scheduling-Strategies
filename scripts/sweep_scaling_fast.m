%% sweep_scaling_fast.m -- quick Figs. 1 and 2 (NMS alpha, OMS beta): Flooding, LBP, RBP; GPS L1C, Imax=10
clear; clc; close all; minFE = 30; B = 250;
maxF = struct('Flooding',3e4,'LBP',3e4,'RBP',5e3);
[H,R,punct] = load_code('gps'); G = build_graph(H);
scheds = {'Flooding','LBP','RBP'};
cfgs = {'NMS',[0.70 0.75 0.80 0.85 0.90]; 'OMS',[0.3 0.4 0.5 0.6]};
mk = {'o','^','d','s','*'}; res = struct(); figs = gobjects(1,2);
for f = 1:2
    algo = cfgs{f,1}; ps = cfgs{f,2};
    figs(f) = figure('Name',sprintf('Fig %d',f),'Position',[50 50 1400 420]);
    for is = 1:3
        sched = scheds{is}; mf = maxF.(sched);
        ax = subplot(1,3,is); hold(ax,'on'); h = []; lg = {};
        gdb = 1.5:0.25:4;
        for ip = 1:numel(ps)
            fer = zeros(size(gdb));
            parfor k = 1:numel(gdb)
                r = simulate_point(G,algo,ps(ip),sched,10,gdb(k),R,punct,minFE,mf,B,7*k+ip);
                fer(k) = r.fer;
            end
            h(end+1) = semilogy(ax,gdb,fer,['-' mk{ip}],'MarkerSize',5); %#ok<SAGROW>
            if f == 1, lg{end+1} = sprintf('\\alpha = %.2f',ps(ip)); else, lg{end+1} = sprintf('\\beta = %.2f',ps(ip)); end %#ok<SAGROW>
            res.(algo).(sched)(ip,:) = fer; drawnow;
            fprintf('%s %s param %.2f done\n',algo,sched,ps(ip));
            save('fig12_partial.mat','res');
        end
        set(ax,'YScale','log'); grid(ax,'on'); ylim(ax,[1e-4 1]); xlabel(ax,'E_b/N_0 [dB]'); ylabel(ax,'FER');
        title(ax,sprintf('%s with %s',algo,sched)); legend(ax,h,lg,'Location','southwest');
    end
end
save('fig12_results.mat','res');
for f = 1:2
    try, theme(figs(f),'light'); catch, end          % needs MATLAB R2025a or newer
    savefig(figs(f), sprintf('fig%d.fig',f));
    exportgraphics(figs(f), sprintf('fig%d.png',f), 'Resolution',200);
end
fprintf('Saved fig1.png, fig2.png, fig1.fig, fig2.fig and fig12_results.mat in %s\n', pwd);