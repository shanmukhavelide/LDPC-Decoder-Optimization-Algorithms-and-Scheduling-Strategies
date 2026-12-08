function Ainv = gf2_inv(A)
%GF2_INV  Inverse of a square binary matrix over GF(2) (Gauss-Jordan).
n = size(A,1);
M = [logical(A), logical(eye(n))];
for c = 1:n
    piv = find(M(c:end, c), 1);
    if isempty(piv), error('gf2_inv:singular', 'Matrix is singular over GF(2).'); end
    piv = piv + c - 1;
    if piv ~= c, M([c piv], :) = M([piv c], :); end
    rows = find(M(:, c));  rows(rows == c) = [];
    if ~isempty(rows)
        M(rows, :) = xor(M(rows, :), repmat(M(c, :), numel(rows), 1));
    end
end
Ainv = double(M(:, n+1:end));
end
