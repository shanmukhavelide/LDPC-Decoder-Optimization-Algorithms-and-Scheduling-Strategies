function [iters, ferr] = decode_batch(Lch, G, algo, par, sched, Imax)
% Frame-parallel Flooding / LBP decoder (all-zero codeword). Stops a frame when syndrome = 0.
B = size(Lch,2); E = G.E; M = G.M; BIG = 1e10;
iters = Imax*ones(1,B); ferr = true(1,B);
ids = 1:B; Lc = Lch; Lp = Lch; Mm = zeros(E,B); idxT = G.cnIdxT(:);
for it = 1:Imax
    nb = numel(ids);
    switch sched
        case 'Flooding'
            Q  = Lp(G.eV,:) - Mm;                                   % VN->CN
            Qe = [Q; BIG*ones(1,nb)];
            Xg = reshape(Qe(idxT,:), G.dcmax, M*nb);
            Og = reshape(cnupdate(Xg,algo,par), G.dcmax*M, nb);     % CN->VN
            Mn = zeros(E+1,nb); Mn(idxT,:) = Og; Mm = Mn(1:E,:);
            Lp = Lc + G.Av*Mm;
        case 'LBP'
            for j = 1:M
                ed = G.cnStart(j):G.cnStart(j+1)-1; vv = G.eV(ed);
                Q  = Lp(vv,:) - Mm(ed,:);
                Mn = cnupdate(Q,algo,par);
                Lp(vv,:) = Q + Mn; Mm(ed,:) = Mn;
            end
    end
    hd   = Lp < 0;
    done = ~any(mod(G.H*double(hd),2),1);
    if any(done)
        iters(ids(done)) = it;
        ferr(ids(done))  = any(hd(:,done),1);     % converged to a wrong codeword = error
        keep = ~done; ids = ids(keep); Lp = Lp(:,keep); Mm = Mm(:,keep); Lc = Lc(:,keep);
        if isempty(ids), break; end
    end
end
end
