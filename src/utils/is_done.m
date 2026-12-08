function tf = is_done(RES,code,algo,sched,itag)
tf = isfield(RES,code) && isfield(RES.(code),algo) && isfield(RES.(code).(algo),sched) && isfield(RES.(code).(algo).(sched),itag);
end
