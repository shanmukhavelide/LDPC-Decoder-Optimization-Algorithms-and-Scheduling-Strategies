
%% EXPERIMENT 3: RBP ROBUSTNESS VALIDATION
clearvars;
clc;

[H,Rc,punct,name] = load_code('gps');
G = build_graph(H);

algos = {'SP','NMS','OMS'};
algoCodes = [0 1 2];
snrs = [1.5 2.5 3.5];

B = 10;
Imax = 10;

fprintf('\n===== RBP ROBUSTNESS TEST =====\n');
fprintf('Code: %s | Frames/SNR: %d | Imax: %d\n', ...
    name,B,Imax);

results = struct();
totalTests = 0;
totalMismatches = 0;

for si = 1:numel(snrs)

    EbN0 = snrs(si);

    rng(20261104 + si,'twister');

    s2 = 1/(2*Rc*10^(EbN0/10));
    noise = sqrt(s2)*randn(G.N,B);

    Lch = 2*(1 + noise)/s2;

    if ~isempty(punct)
        Lch(punct,:) = 0;
    end

    fprintf('\n========== Eb/N0 = %.1f dB ==========\n',EbN0);

    for k = 1:numel(algos)

        algo = algos{k};
        par = get_par(algo,'RBP','gps');

        [matIter,matFE] = rbp_decode_matlab( ...
            Lch,G,algo,par,Imax);

        [mexIter,mexFE,mexUpdates] = ldpc_rbp_mex( ...
            Lch,G.cn0,G.eV0,G.eC0, ...
            G.vn0,G.vnE0,algoCodes(k),par,Imax);

        iterMismatch = sum(matIter ~= mexIter);
        feMismatch = sum(double(matFE) ~= double(mexFE));

        expectedUpdates = mexIter * G.E;
        updateMismatch = sum(mexUpdates ~= expectedUpdates);

        mismatch = iterMismatch + feMismatch + updateMismatch;

        totalTests = totalTests + B;
        totalMismatches = totalMismatches + mismatch;

        results(si).(algo).matIter = matIter;
        results(si).(algo).mexIter = mexIter;
        results(si).(algo).matFE = matFE;
        results(si).(algo).mexFE = mexFE;

        fprintf('\n%s-RBP\n',algo);
        fprintf('Iteration mismatches: %d/%d\n',iterMismatch,B);
        fprintf('Frame-error mismatches: %d/%d\n',feMismatch,B);
        fprintf('Update-count mismatches: %d/%d\n', ...
            updateMismatch,B);

        if mismatch == 0
            fprintf('RESULT: PASS\n');
        else
            fprintf('RESULT: MISMATCH\n');
        end
    end
end

fprintf('\n========== OVERALL RESULT ==========\n');
fprintf('Total comparisons: %d\n',totalTests);
fprintf('Total mismatches: %d\n',totalMismatches);

if totalMismatches == 0
    fprintf('ALL TESTS PASSED\n');
else
    fprintf('DISCREPANCIES FOUND\n');
end

save('rbp_robustness_results.mat','results');
