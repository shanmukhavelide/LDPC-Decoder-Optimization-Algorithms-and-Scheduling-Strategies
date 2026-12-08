function plot_fig12_pooled
% Pools fig12_full_results.mat (first run) with fig12_topup.mat (extra samples), draws Figs. 1 and 2 in the paper's layout,
% prints the 10^-4 crossings (with 1-sigma) against the paper's Table 3, and tests alpha = 0.90 against alpha = 0.85.
% Markers: black = at least 10 errors at that point; grey = 3 to 9 errors (shown so curves do not end early, but uncertain).
S0 = load('fig12_full_results.mat'); old = S0.res; extra = struct();
files = dir('fig12_topup*.mat');                                          % top-up 1, top-up 2, ... all pooled
for f = 1:numel(files)
    S1 = load(files(f).name); if ~isfield(S1,'top'), continue; end
    T = S1.top; fa = fieldnames(T);
    for i = 1:numel(fa)
        fs = fieldnames(T.(fa{i}));
        for j = 1:numel(fs)
            d = T.(fa{i}).(fs{j});
            if ~isfield(extra,fa{i}) || ~isfield(extra.(fa{i}),fs{j}), extra.(fa{i}).(fs{j}) = struct('nFE',zeros(size(d.nFE)),'nF',zeros(size(d.nF))); end
            extra.(fa{i}).(fs{j}).nFE = extra.(fa{i}).(fs{j}).nFE + d.nFE; extra.(fa{i}).(fs{j}).nF = extra.(fa{i}).(fs{j}).nF + d.nF;
        end
    end
    fprintf('pooled %s\n',files(f).name);
end
algos = {'NMS','OMS'}; scheds = {'Flooding','LBP','RBP'}; lab = {'\alpha','\beta'}; tag = {'(a)','(b)','(c)'};
P.NMS = [0.70 0.75 0.80 0.85 0.90]; P.OMS = [0.3 0.4 0.5 0.6]; mk = {'o','^','d','s','*'}; grey = [0.6 0.6 0.6];
pooled = struct();
for f = 1:2
    A = algos{f}; fig = figure('Name',sprintf('Fig %d',f),'Position',[40 40 1500 440],'Color','w');
    for is = 1:3
        s = scheds{is}; ax = subplot(1,3,is); hold(ax,'on'); O = old.(A).(s); nFE = O.nFE; nF = O.nF;
        if isfield(extra,A) && isfield(extra.(A),s), nFE = nFE + extra.(A).(s).nFE; nF = nF + extra.(A).(s).nF; end
        pooled.(A).(s) = struct('snr',O.snr,'nFE',nFE,'nF',nF);
        h = []; lg = {};
        for ip = 1:numel(P.(A))
            fer = max(nFE(ip,:),0.5)./nF(ip,:); ok = nFE(ip,:) >= 3; low = nFE(ip,:) >= 3 & nFE(ip,:) < 10;
            if nnz(nFE(ip,:) >= 10) < 2, continue; end
            h(end+1) = semilogy(ax,O.snr(ok),fer(ok),['-' mk{ip}],'Color','k','MarkerSize',5); %#ok<AGROW>
            if any(low), plot(ax,O.snr(low),fer(low),mk{ip},'Color',grey,'MarkerFaceColor','w','LineStyle','none','MarkerSize',5); end
            lg{end+1} = sprintf('%s = %.2f',lab{f},P.(A)(ip)); %#ok<AGROW>
        end
        h(end+1) = plot(ax,NaN,NaN,'o','Color',grey,'MarkerFaceColor','w','LineStyle','none'); lg{end+1} = '3-9 errors'; %#ok<AGROW>
        set(ax,'YScale','log'); grid(ax,'on'); box(ax,'on'); ylim(ax,[3e-5 1]); xlim(ax,[min(O.snr) max(O.snr)]);
        xlabel(ax,'E_b/N_0 [dB]'); ylabel(ax,'FER'); title(ax,sprintf('%s %s with %s',tag{is},A,s));
        legend(ax,h,lg,'Location','northeast');
    end
    try, theme(fig,'light'); catch, end
    drawnow; exportgraphics(fig,sprintf('fig%d_pooled.png',f),'Resolution',200); savefig(fig,sprintf('fig%d_pooled.fig',f));
end
save('fig12_pooled.mat','pooled');
paper = struct('NMS',struct('Flooding',3.38,'LBP',2.57,'RBP',2.43),'OMS',struct('Flooding',3.33,'LBP',2.42,'RBP',4.64));
sel   = struct('NMS',struct('Flooding',4,'LBP',4,'RBP',3),'OMS',struct('Flooding',3,'LBP',3,'RBP',3));
fprintf('\nEb/N0 [dB] at FER = 1e-4 (Imax = 10): ours +- 1 sigma, paper Table 3   (selected alpha/beta as in the paper)\n');
for f = 1:2
    for is = 1:3
        A = algos{f}; s = scheds{is}; ip = sel.(A).(s); d = pooled.(A).(s);
        [x,sg,stt] = crossing_info(d.snr,d.nFE(ip,:),d.nF(ip,:),1e-4);
        fprintf('%s %-8s %s=%.2f : ours %5.2f +- %.2f  [%s] | paper %.2f\n',A,s,lab{f}(2:end),P.(A)(ip),x,sg,stt,paper.(A).(s));
    end
end
fprintf('\nIs alpha = 0.90 really better than alpha = 0.85?  z-test on pooled errors (Eb/N0 >= 2.5 dB, points with >= 10 errors in total)\n');
fprintf('   z > 0: alpha=0.90 has MORE errors (worse);  z < 0: fewer (better);  |z| < 2: statistically a tie\n');
for is = 1:3
    d = pooled.NMS.(scheds{is}); a = d.nFE(4,:); b = d.nFE(5,:); fa = d.nF(4,:); fb = d.nF(5,:);
    m = (a + b >= 10) & (d.snr >= 2.5); if ~any(m), continue; end
    p0 = fb(m)./(fa(m)+fb(m)); tot = a(m)+b(m);
    z = (sum(b(m)) - sum(tot.*p0))/sqrt(sum(tot.*p0.*(1-p0)));
    fprintf('   NMS %-8s: errors alpha=0.85: %5d | alpha=0.90: %5d | z = %+5.2f\n',scheds{is},sum(a(m)),sum(b(m)),z);
end
end