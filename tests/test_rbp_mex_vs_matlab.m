
%% EXPERIMENT 1: MATLAB RBP vs C MEX RBP
% Purpose: Compare both implementations using identical channel LLRs.
% First test: GPS L1C, 2 frames, 3 iterations.
% No parfor: deterministic sequential comparison.

clearvars;
clc;

fprintf('\n===== RBP IMPLEMENTATION COMPARISON =====\n');

%% 1. Check MEX
if exist('ldpc_rbp_mex','file') ~= 3
    error(['Compiled MEX not found. Run: ', ...
           'mex -O ldpc_rbp_mex.c']);
end

fprintf('MEX location: %s\n',which('ldpc_rbp_mex'));

%% 2. Load GPS L1C parity-check matrix
[H,Rc,punct,name] = load_code('gps');
G = build_graph(H);

fprintf('\nCode: %s\n',name);
fprintf('N = %d, M = %d, E = %d\n',G.N,G.M,G.E);

%% 3. Generate fixed channel input
rng(20261104,'twister');

EbN0 = 2.5;
B = 2;
Imax = 3;

s2 = 1/(2*Rc*10^(EbN0/10));
noise = sqrt(s2)*randn(G.N,B);

% BPSK all-zero codeword: transmitted symbol = +1
Lch = 2*(1 + noise)/s2;

if ~isempty(punct)
    Lch(punct,:) = 0;
end

fprintf('\nFixed input generated.\n');
fprintf('Eb/N0 = %.2f dB, Frames = %d\n',EbN0,B);
fprintf('Imax = %d, updates per iteration = %d\n', ...
        Imax,G.E);

%% 4. Test all three CN algorithms
algos = {'SP','NMS','OMS'};
algoCodes = [0 1 2];

results = struct();

for k = 1:numel(algos)

    algo = algos{k};
    algoCode = algoCodes(k);
    par = get_par(algo,'RBP','gps');

    fprintf('\n----------------------------------\n');
    fprintf('Testing %s-RBP, parameter = %.4f\n', ...
            algo,par);

    %% MATLAB reference
    tic;
    [matIter,matFE] = rbp_decode_matlab( ...
        Lch,G,algo,par,Imax);
    tMat = toc;

    %% C MEX implementation
    tic;
    [mexIter,mexFE,mexUpdates] = ldpc_rbp_mex( ...
        Lch,G.cn0,G.eV0,G.eC0, ...
        G.vn0,G.vnE0,algoCode,par,Imax);
    tMex = toc;

    %% Compare
    iterMatch = isequal(matIter,mexIter);
    feMatch = isequal(matFE,mexFE);

    expectedUpdates = mexIter*G.E;
    updateMatch = isequal(mexUpdates,expectedUpdates);

    results.(algo).matIter = matIter;
    results.(algo).mexIter = mexIter;
    results.(algo).matFE = matFE;
    results.(algo).mexFE = mexFE;
    results.(algo).mexUpdates = mexUpdates;

    fprintf('\nMATLAB iterations: %s\n',mat2str(matIter));
    fprintf('MEX iterations:    %s\n',mat2str(mexIter));

    fprintf('MATLAB frame errors: %s\n',mat2str(matFE));
    fprintf('MEX frame errors:    %s\n',mat2str(mexFE));

    fprintf('MEX message updates: %s\n',mat2str(mexUpdates));

    fprintf('\nIteration match: %d\n',iterMatch);
    fprintf('Frame-error match: %d\n',feMatch);
    fprintf('Update-count match: %d\n',updateMatch);

    fprintf('MATLAB time: %.3f seconds\n',tMat);
    fprintf('MEX time:    %.3f seconds\n',tMex);

end

%% 5. Final verdict
fprintf('\n========== FINAL VERDICT ==========\n');

for k = 1:numel(algos)

    algo = algos{k};
    R = results.(algo);

    pass = isequal(R.matIter,R.mexIter) && ...
           isequal(R.matFE,R.mexFE) && ...
           isequal(R.mexUpdates,R.mexIter*G.E);

    if pass
        fprintf('%s-RBP: OUTPUTS MATCH\n',algo);
    else
        fprintf('%s-RBP: DISCREPANCY FOUND\n',algo);
    end

end

save('rbp_mex_comparison.mat','results','Lch','G','EbN0');

fprintf('\nResults saved to rbp_mex_comparison.mat\n');
