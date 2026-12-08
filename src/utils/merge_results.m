function RES = merge_results(pattern)
% Pools all result files matching pattern (e.g. 'fig34_*.mat'). Frame and error counts ADD UP,
% so runs from different teammates / different TAGs of the same curve combine into one larger sample.
files = dir(pattern); RES = struct();
for f = 1:numel(files)
    S = load(files(f).name);
    if ~isfield(S,'RES'), continue; end
    B = S.RES; codes = fieldnames(B);
    for i = 1:numel(codes)
        cd_ = codes{i}; algos = fieldnames(B.(cd_));
        for j = 1:numel(algos)
            al = algos{j}; scs = fieldnames(B.(cd_).(al));
            for k = 1:numel(scs)
                sc = scs{k}; its = fieldnames(B.(cd_).(al).(sc));
                for m = 1:numel(its)
                    it = its{m}; b = B.(cd_).(al).(sc).(it);
                    if ~is_done(RES,cd_,al,sc,it)
                        RES.(cd_).(al).(sc).(it) = b;
                    else
                        a = RES.(cd_).(al).(sc).(it);
                        if isequal(a.snr,b.snr)
                            a.nFE = a.nFE + b.nFE; a.nF = a.nF + b.nF; a.sumIt = a.sumIt + b.sumIt;
                        elseif sum(b.nF) > sum(a.nF)
                            a = b;                         % different grids: keep the larger sample
                        end
                        RES.(cd_).(al).(sc).(it) = a;
                    end
                end
            end
        end
    end
end
end
