function plot_table34(pattern)
% Merges ALL result files tbl34_*.mat in this folder (pooling counts) and prints Table 3 (GPS) and Table 4 (NR)
% next to the paper's values, with a 1-sigma uncertainty from the error counts. Also writes table3_ours.csv / table4_ours.csv.
if nargin < 1, pattern = 'tbl34_*.mat'; end
RES = merge_results(pattern);
codes = {'gps','nr'}; algos = {'SP','NMS','OMS'}; scheds = {'Flooding','LBP','RBP'}; Imaxs = [10 25];
for ci = 1:2
    code = codes{ci}; if ~isfield(RES,code), continue; end
    fid = fopen(sprintf('table%d_ours.csv',2+ci),'w');
    fprintf(fid,'Algo,Sched,Imax,Ours_dB,Sigma_dB,Paper_dB,Diff_dB,Status\n');
    fprintf('\n=== Table %d (%s): Eb/N0 [dB] needed for FER = 1e-4 ===   ours +- 1 sigma  (paper)\n',2+ci,upper(code));
    fprintf('%-5s | Imax=10:  Flooding            LBP                RBP              | Imax=25:  Flooding            LBP                RBP\n','');
    for ia = 1:3
        cells = cell(1,6);
        for ii = 1:2
            for is = 1:3
                col = (ii-1)*3+is; itag = sprintf('I%d',Imaxs(ii)); cells{col} = '        n/a        ';
                if ~is_done(RES,code,algos{ia},scheds{is},itag), continue; end
                d = RES.(code).(algos{ia}).(scheds{is}).(itag);
                [x,sg,stt] = crossing_info(d.snr,d.nFE,d.nF,1e-4); px = paper_cross(code,algos{ia},scheds{is},Imaxs(ii));
                if isnan(x), cells{col} = sprintf('%-18s',sprintf('%s (%.2f)',stt,px));
                else,        cells{col} = sprintf('%.2f+-%.2f (%.2f)%s',x,sg,px,ifelse_(strcmp(stt,'ok'),' ','*')); end
                fprintf(fid,'%s,%s,%d,%.3f,%.3f,%.2f,%.3f,%s\n',algos{ia},scheds{is},Imaxs(ii),x,sg,px,x-px,stt);
            end
        end
        fprintf('%-5s | %-20s %-20s %-20s | %-20s %-20s %-20s\n',algos{ia},cells{:});
    end
    fclose(fid);
    fprintf('(* = fewer than 10 errors at a bracketing point: treat as approximate;  "above range" = FER stays > 1e-4 inside the window)\n');
    fprintf('Saved table%d_ours.csv\n',2+ci);
end
end
function s = ifelse_(c,a,b), if c, s = a; else, s = b; end, end
