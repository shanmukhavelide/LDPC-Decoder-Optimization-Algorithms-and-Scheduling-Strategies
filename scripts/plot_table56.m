function plot_table56(pattern)
% Merges ALL result files tbl56_*.mat in this folder (pooling counts) and prints Table 5 (GPS) and Table 6 (NR):
% average iterations at 2 dB and 3 dB (Imax = 10), ours vs paper, plus the ratio ours/paper.
% The ratio is a diagnostic: a roughly constant ratio for RBP points to a different iteration definition,
% a varying ratio points to something else. Also writes table5_ours.csv / table6_ours.csv.
if nargin < 1, pattern = 'tbl56_*.mat'; end
RES = merge_results(pattern);
codes = {'gps','nr'}; algos = {'SP','NMS','OMS'}; scheds = {'Flooding','LBP','RBP'};
[~,~,t5,t6] = paper_tables(); T = {t5,t6};
for ci = 1:2
    code = codes{ci}; if ~isfield(RES,code), continue; end
    fid = fopen(sprintf('table%d_ours.csv',4+ci),'w');
    fprintf(fid,'Algo,Sched,EbN0_dB,Ours_avgIter,Paper_avgIter,Ratio,Frames,FrameErrors\n');
    fprintf('\n=== Table %d (%s): average iterations, Imax = 10 ===   ours (paper) [ratio]\n',4+ci,upper(code));
    fprintf('%-5s | 2 dB: Flooding              LBP                   RBP                  | 3 dB: Flooding              LBP                   RBP\n','');
    for ia = 1:3
        cells = cell(1,6);
        for e = 1:2
            for is = 1:3
                col = (e-1)*3+is; cells{col} = '        n/a        ';
                if ~is_done(RES,code,algos{ia},scheds{is},'I10'), continue; end
                d = RES.(code).(algos{ia}).(scheds{is}).I10; k = find(abs(d.snr-(1+e)) < 1e-9,1);
                if isempty(k) || d.nF(k) == 0, continue; end
                ours = d.sumIt(k)/d.nF(k); pap = T{ci}(ia,col);
                cells{col} = sprintf('%5.2f (%4.2f) [%.2f]',ours,pap,ours/pap);
                fprintf(fid,'%s,%s,%d,%.3f,%.2f,%.3f,%d,%d\n',algos{ia},scheds{is},1+e,ours,pap,ours/pap,d.nF(k),d.nFE(k));
            end
        end
        fprintf('%-5s | %-21s %-21s %-21s | %-21s %-21s %-21s\n',algos{ia},cells{:});
    end
    fclose(fid);
    fprintf('Saved table%d_ours.csv\n',4+ci);
    % mean ratio per schedule (diagnostic for the RBP iteration definition)
    for is = 1:3
        rr = [];
        for ia = 1:3
            if ~is_done(RES,code,algos{ia},scheds{is},'I10'), continue; end
            d = RES.(code).(algos{ia}).(scheds{is}).I10;
            for e = 1:2
                k = find(abs(d.snr-(1+e)) < 1e-9,1);
                if ~isempty(k) && d.nF(k) > 0, rr(end+1) = d.sumIt(k)/d.nF(k)/T{ci}(ia,(e-1)*3+is); end %#ok<AGROW>
            end
        end
        if ~isempty(rr), fprintf('  %-8s mean ratio ours/paper = %.2f  (min %.2f, max %.2f, n=%d)\n',scheds{is},mean(rr),min(rr),max(rr),numel(rr)); end
    end
end
end
