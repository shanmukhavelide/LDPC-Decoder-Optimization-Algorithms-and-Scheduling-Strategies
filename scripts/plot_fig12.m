function plot_fig12(file)
% Plots Figs. 1 and 2 (paper layout) from a results file and compares 1e-4 crossings with Table 3.
% Usage: plot_fig12            (uses fig12_full_results.mat, else the partial file)
if nargin < 1
    if exist('fig12_full_results.mat','file'), file = 'fig12_full_results.mat'; else, file = 'fig12_full_partial.mat'; end
end
S = load(file); res = S.res;
algos = {'NMS','OMS'}; scheds = {'Flooding','LBP','RBP'}; lab = {'\alpha','\beta'}; tag = {'(a)','(b)','(c)'};
P.NMS = [0.70 0.75 0.80 0.85 0.90]; P.OMS = [0.3 0.4 0.5 0.6]; mk = {'o','^','d','s','*'};
for f = 1:2
    A = algos{f};
    fig = figure('Name',sprintf('Fig %d',f),'Position',[40 40 1500 440],'Color','w');
    for is = 1:3
        s = scheds{is}; ax = subplot(1,3,is); hold(ax,'on'); Rr = res.(A).(s); h = []; lg = {};
        for ip = 1:numel(P.(A))
            fer = Rr.fer(ip,:); ok = Rr.nFE(ip,:) >= 10 & ~isnan(fer);   % show only points with >=10 errors
            if nnz(ok) < 2, continue; end
            h(end+1) = semilogy(ax,Rr.snr(ok),fer(ok),['-' mk{ip}],'Color','k','MarkerSize',5); %#ok<AGROW>
            lg{end+1} = sprintf('%s = %.2f',lab{f},P.(A)(ip)); %#ok<AGROW>
        end
        set(ax,'YScale','log'); grid(ax,'on'); box(ax,'on'); ylim(ax,[5e-5 1]); xlim(ax,[min(Rr.snr) max(Rr.snr)]);
        xlabel(ax,'E_b/N_0 [dB]'); ylabel(ax,'FER'); title(ax,sprintf('%s %s with %s',tag{is},A,s));
        if ~isempty(h), legend(ax,h,lg,'Location','northeast'); end
    end
    try, theme(fig,'light'); catch, end          % R2025a+ ; harmless otherwise
    drawnow; exportgraphics(fig,sprintf('fig%d_final.png',f),'Resolution',200); savefig(fig,sprintf('fig%d_final.fig',f));
end
% ---- comparison with the paper's Table 3 (GPS L1C, Imax = 10) ----
paper = struct('NMS',struct('Flooding',3.38,'LBP',2.57,'RBP',2.43),'OMS',struct('Flooding',3.33,'LBP',2.42,'RBP',4.64));
sel   = struct('NMS',struct('Flooding',4,'LBP',4,'RBP',3),'OMS',struct('Flooding',3,'LBP',3,'RBP',3));
fprintf('\nEb/N0 [dB] at FER = 1e-4, Imax = 10  (ours vs paper Table 3; NaN = not reached in simulated range)\n');
for f = 1:2
    for is = 1:3
        A = algos{f}; s = scheds{is}; ip = sel.(A).(s); Rr = res.(A).(s);
        ok = Rr.nFE(ip,:) >= 1 & ~isnan(Rr.fer(ip,:));
        x = ebn0_at_fer(Rr.snr(ok),Rr.fer(ip,ok),1e-4);
        fprintf('%s %-8s %s=%.2f : ours %5.2f | paper %4.2f\n',A,s,lab{f}(2:end),P.(A)(ip),x,paper.(A).(s));
    end
end
end
