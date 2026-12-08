%% smoke_test.m -- 2-3 minute check that every decoder runs on both codes. Run this FIRST on every machine.
% Expected pattern at 2.5 dB: avg iterations Flooding > LBP > RBP; FER smaller for LBP/RBP than Flooding.
clear; clc;
codes = {'gps','nr'}; algos = {'SP','NMS','OMS'}; scheds = {'Flooding','LBP','RBP'};
hasMex = exist('ldpc_rbp_mex','file') == 3;
if ~hasMex, fprintf('NOTE: ldpc_rbp_mex not compiled -> RBP uses slow MATLAB code (few frames in this test).\n'); end
allok = true;
for ci = 1:2
    [H,Rc,punct,name] = load_code(codes{ci}); G = build_graph(H);
    fprintf('\n== %s ==\n',name);
    for ia = 1:3
        for is = 1:3
            algo = algos{ia}; sched = scheds{is}; par = get_par(algo,sched,codes{ci});
            nf = 400; if strcmp(sched,'RBP') && ~hasMex, nf = 20; end
            t = tic; r = simulate_point(G,algo,par,sched,10,2.5,Rc,punct,1e9,nf,nf,1);
            ok = isfinite(r.fer) && r.fer > 0 && r.fer <= 1 && r.avgIter >= 1 && r.avgIter <= 10;
            allok = allok && ok;
            if ok, tag = 'OK'; else, tag = 'FAIL'; end
            fprintf('%-4s %-9s FER %.3f   avg iters %5.2f   (%.1f s)   %s\n',algo,sched,r.fer,r.avgIter,toc(t),tag);
        end
    end
end
if allok, fprintf('\nALL OK - you can start the long run.\n'); else, fprintf('\nSOMETHING FAILED - send the output to the project lead.\n'); end
