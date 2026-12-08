function out = cnupdate(X, algo, par)
% CN update. X: d x n (rows = incoming VN->CN msgs of a check, cols = independent checks/frames).
% Returns extrinsic CN->VN messages (same size). algo: 'SP' | 'NMS' (par=alpha) | 'OMS' (par=beta)
[d,n] = size(X);
if strcmp(algo,'SP')
    T  = tanh(X/2);
    Pf = cumprod(T,1); Pb = flipud(cumprod(flipud(T),1));
    P  = [ones(1,n); Pf(1:d-1,:)] .* [Pb(2:d,:); ones(1,n)];
    P  = max(min(P,1-1e-12),-(1-1e-12));
    out = 2*atanh(P);
else
    A = abs(X); S = 1 - 2*double(X < 0);
    [m1,i1] = min(A,[],1);
    mask = false(d,n); mask(sub2ind([d n],i1,1:n)) = true;
    A2 = A; A2(mask) = inf; m2 = min(A2,[],1);
    mag = m1.*(~mask) + m2.*mask;                 % min excluding self
    if strcmp(algo,'NMS'), mag = par*mag; else, mag = max(mag-par,0); end
    out = prod(S,1).*S .* mag;                    % sign product excluding self
end
end
