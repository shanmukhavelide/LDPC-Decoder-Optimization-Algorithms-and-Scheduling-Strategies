function X = gf2_lower_solve(T, Y)
%GF2_LOWER_SOLVE  Solve T*X = Y over GF(2) for lower-triangular T with unit
%   diagonal, by forward substitution. This is "T^-1 * Y" in the IS-GPS-800
%   encoding equations (the standard says T is lower triangular).
n = size(T,1);
T = double(T);  Y = double(Y);
if any(diag(T) ~= 1), error('gf2_lower_solve:diag', 'T must have a unit diagonal.'); end
if nnz(triu(T,1)) ~= 0, error('gf2_lower_solve:tri', 'T must be lower triangular.'); end
X = zeros(size(Y));
for i = 1:n
    X(i,:) = mod(Y(i,:) + T(i,1:i-1) * X(1:i-1,:), 2);
end
end
