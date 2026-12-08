function G = build_graph(H)
% Edge-list representation of the Tanner graph. Edges sorted by check node.
H = sparse(H ~= 0); [M,N] = size(H);
[r,c] = find(H); [~,o] = sortrows([r c]); r = r(o); c = c(o);
E = numel(r);
G.M = M; G.N = N; G.E = E;
G.eC = r; G.eV = c; G.H = double(H);
degC = accumarray(r,1,[M 1]);
G.cnStart = [1; 1+cumsum(degC)];                 % edges of check j: cnStart(j):cnStart(j+1)-1
G.Av = sparse(c,(1:E)',1,N,E);                   % N x E incidence (sums messages per VN)
[~,o2] = sort(c); degV = accumarray(c,1,[N 1]);
G.vnEdge = o2; G.vnStart = [1; 1+cumsum(degV)];
G.dcmax = max(degC);
G.cnIdxT = (E+1)*ones(G.dcmax,M);                % padded edge index matrix (pad = E+1)
for j = 1:M
    G.cnIdxT(1:degC(j),j) = (G.cnStart(j):G.cnStart(j+1)-1)';
end
% 0-based int32 copies for the RBP MEX
G.cn0  = int32(G.cnStart-1); G.eV0 = int32(G.eV-1); G.eC0 = int32(G.eC-1);
G.vn0  = int32(G.vnStart-1); G.vnE0 = int32(G.vnEdge-1);
fprintf('Graph: N=%d M=%d E=%d  avg dv=%.2f avg dc=%.2f\n',N,M,E,E/N,E/M);
end
