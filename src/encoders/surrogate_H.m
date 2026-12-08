function H = surrogate_H(N,M,E,seed)
% STAND-IN irregular code (dual-diagonal parity + random info part) with the
% same N, M, E as the paper's codes. Use ONLY when the real matrices are absent.
rng(seed); K = N-M; rows = []; cols = [];
for j = 1:M
    rows(end+1) = j; cols(end+1) = K+j;
    if j < M, rows(end+1) = j+1; cols(end+1) = K+j; end
end
infoE = E - numel(rows);
dv = floor(infoE/K)*ones(1,K); extra = infoE - sum(dv);
idx = randperm(K,extra); dv(idx) = dv(idx)+1;
rdeg = accumarray(rows(:),1,[M 1]);
for k = 1:K
    [~,ord] = sort(rdeg + rand(M,1)); sel = ord(1:dv(k));
    rdeg(sel) = rdeg(sel)+1;
    rows = [rows sel(:)']; cols = [cols k*ones(1,dv(k))];
end
H = sparse(rows,cols,1,M,N);
end
