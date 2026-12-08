function plot_fig34(pattern)
% Merges ALL result files fig34_*.mat in this folder (pooling counts), draws Fig. 3 (GPS) and Fig. 4 (NR),
% and prints the by-product Tables 5-6 (average iterations at 2 and 3 dB, Imax = 10).
if nargin < 1, pattern = 'fig34_*.mat'; end
RES = merge_results(pattern);
codes = {'gps','nr'}; figno = [3 4]; algos = {'SP','NMS','OMS'}; scheds = {'Flooding','LBP','RBP'};
mk = struct('Flooding','o','LBP','*','RBP','^'); lsty = {'-','--'}; Imaxs = [10 25]; ttl = {'Sum-Product','NMS','OMS'};
sym = {'','\alpha','\beta'};
for ci = 1:2
    code = codes{ci}; if ~isfield(RES,code), continue; end
    fig = figure('Name',sprintf('Fig %d',figno(ci)),'Position',[40 40 1500 440],'Color','w');
    for ia = 1:3
        ax = subplot(1,3,ia); hold(ax,'on'); h = []; lg = {};
        for is = 1:3
            for ii = 1:2
                itag = sprintf('I%d',Imaxs(ii));
                if ~is_done(RES,code,algos{ia},scheds{is},itag), continue; end
                d = RES.(code).(algos{ia}).(scheds{is}).(itag);
                fer = max(d.nFE,0.5)./d.nF; ok = d.nFE >= 5;           % draw only points with >= 10 errors
                if nnz(ok) < 2, continue; end
                h(end+1) = semilogy(ax,d.snr(ok),fer(ok),[lsty{ii} mk.(scheds{is})],'Color','k','MarkerSize',5); %#ok<AGROW>
                if ia == 1, lg{end+1} = sprintf('%s, I_{max} = %d',scheds{is},Imaxs(ii)); %#ok<AGROW>
                else,       lg{end+1} = sprintf('%s(%s=%.2f), %s, I_{max} = %d',algos{ia},sym{ia},d.par,scheds{is},Imaxs(ii)); end %#ok<AGROW>
            end
        end
        set(ax,'YScale','log'); grid(ax,'on'); box(ax,'on'); ylim(ax,[3e-5 1]);
        xlabel(ax,'E_b/N_0 [dB]'); ylabel(ax,'FER'); title(ax,ttl{ia});
        if ~isempty(h), legend(ax,h,lg,'Location','southwest','FontSize',7); end
    end
    try, theme(fig,'light'); catch, end
    drawnow; exportgraphics(fig,sprintf('fig%d_final.png',figno(ci)),'Resolution',200); savefig(fig,sprintf('fig%d_final.fig',figno(ci)));
    fprintf('Saved fig%d_final.png / .fig\n',figno(ci));
end
% ---- by-product: Tables 5-6 (average iterations, Imax = 10) ----
[~,~,t5,t6] = paper_tables(); T = {t5,t6};
for ci = 1:2
    code = codes{ci}; if ~isfield(RES,code), continue; end
    fprintf('\nTable %d (%s): average iterations, Imax = 10.   ours (paper)\n',4+ci,upper(code));
    fprintf('%-5s | 2 dB: Flooding      LBP          RBP         | 3 dB: Flooding      LBP          RBP\n','');
    for ia = 1:3
        row = cell(1,6);
        for e = 1:2
            for is = 1:3
                col = (e-1)*3+is; row{col} = '    n/a    ';
                if is_done(RES,code,algos{ia},scheds{is},'I10')
                    d = RES.(code).(algos{ia}).(scheds{is}).I10; k = find(abs(d.snr-(1+e)) < 1e-9,1);
                    if ~isempty(k) && d.nF(k) > 0, row{col} = sprintf('%5.2f (%4.2f)',d.sumIt(k)/d.nF(k),T{ci}(ia,col)); end
                end
            end
        end
        fprintf('%-5s | %s  %s  %s  | %s  %s  %s\n',algos{ia},row{:});
    end
end
fprintf('\nNOTE: the RBP iteration definition is not fully specified in the paper; our RBP counts are lower than its Table 5-6.\n');
end
