function [iters, fe] = rbp_decode_matlab(Lch, G, algo, par, Imax)
% Pure-MATLAB Residual BP (same algorithm as ldpc_rbp_mex.c, but SLOW: one frame at a time).
B = size(Lch,2); E = G.E; iters = Imax*ones(1,B); fe = true(1,B);
for b = 1:B
    Lp = Lch(:,b); m = zeros(E,1); q = Lp(G.eV); mp = zeros(E,1);
    for c = 1:G.M
        ed = G.cnStart(c):G.cnStart(c+1)-1; mp(ed) = cnupdate(q(ed),algo,par);
    end
    r = abs(mp - m);
    for it = 1:Imax
        for step = 1:E
            [~,e] = max(r);                          % largest residual
            delta = mp(e) - m(e); m(e) = mp(e); r(e) = 0;
            v = G.eV(e); Lp(v) = Lp(v) + delta;
            for e2 = G.vnEdge(G.vnStart(v):G.vnStart(v+1)-1)'
                if e2 == e, continue; end
                q(e2) = Lp(v) - m(e2); c2 = G.eC(e2);
                ed = G.cnStart(c2):G.cnStart(c2+1)-1;
                mp(ed) = cnupdate(q(ed),algo,par); r(ed) = abs(mp(ed) - m(ed));
            end
        end
        hd = Lp < 0;
        if ~any(mod(G.H*double(hd),2)), iters(b) = it; fe(b) = any(hd); break; end
    end
end
end
