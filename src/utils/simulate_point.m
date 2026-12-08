function res = simulate_point(G,algo,par,sched,Imax,EbN0,R,punct,minFE,maxFrames,B,seed,tmax)
% Monte-Carlo point. Stops at minFE frame errors, maxFrames frames, or tmax seconds (optional).
% Returns fer, avgIter, nF (frames), nFE (frame errors), sumIt (total iterations, used for pooling runs).
if nargin < 13, tmax = inf; end
rng(seed,'twister');
s2 = 1/(2*R*10^(EbN0/10)); s = sqrt(s2);               % noise variance from Eb/N0 and code rate
code = find(strcmp(algo,{'SP','NMS','OMS'}))-1;
nF = 0; nFE = 0; sumIt = 0; t0 = tic;
while nFE < minFE && nF < maxFrames && (nF == 0 || toc(t0) < tmax)
    y = 1 + s*randn(G.N,B); Lch = 2*y/s2;              % BPSK all-zero codeword (x=+1), LLR = 2y/sigma^2
    if ~isempty(punct), Lch(punct,:) = 0; end          % punctured bits carry no information
    if strcmp(sched,'RBP')
        if exist('ldpc_rbp_mex','file') == 3
            [it,fe] = ldpc_rbp_mex(Lch,G.cn0,G.eV0,G.eC0,G.vn0,G.vnE0,code,par,Imax);
        else
            [it,fe] = rbp_decode_matlab(Lch,G,algo,par,Imax);   % slow fallback
        end
    else
        [it,fe] = decode_batch(Lch,G,algo,par,sched,Imax);
    end
    nF = nF+B; nFE = nFE+sum(fe); sumIt = sumIt+sum(it);
end
res.fer = max(nFE,0.5)/nF; res.avgIter = sumIt/nF; res.nF = nF; res.nFE = nFE; res.sumIt = sumIt;
end
