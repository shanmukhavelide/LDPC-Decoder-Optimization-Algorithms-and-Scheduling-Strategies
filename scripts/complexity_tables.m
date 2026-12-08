%% complexity_tables.m  -  Reproduces Table 1 and Table 2 of Choi et al. (ICT Express 2026)
%  Table 1: operations per iteration for the CN update rules (SP, NMS, OMS)
%  Table 2: operations per iteration for the scheduling strategies (Flooding, LBP, RBP)
%  E, M, N, dv, dc are read from the real parity-check matrices of the project
%  (needs nr_cropped_H.m and gps_l1c_H.mat in the current folder).
clear;

codes = {'GPS L1C (1200,600)', 'NR-cropped BG1 (1128,528)'};
for c = 1:2
    if c == 1
        G = load('gps_l1c_H.mat');  H = sparse(double(G.H));
    else
        H = nr_cropped_H();
    end
    [M, N] = size(H);  E = nnz(H);
    dv = E / N;  dc = E / M;                      % average degrees (paper, Sec. 2)

    fprintf('\n====================================================================\n');
    fprintf(' %s :  M = %d, N = %d, E = %d, dc = %.2f, dv = %.3f\n', codes{c}, M, N, E, dc, dv);
    fprintf('====================================================================\n');

    %% ---------------- Table 1 : CN update rules (per iteration) ----------------
    % columns: XOR | Addition | Comparison | Multiplication | Bit-shift | tanh
    %              SP : mult = 2E-M, bit-shift = 2E, tanh = 2E
    %              NMS: XOR = 2E-M, comp = 2E-3M, mult = 2M
    %              OMS: XOR = 2E-M, add = 2M, comp = 2E-3M
    T1 = [ 0      0    0        2*E-M  2*E  2*E ;     % SP
           2*E-M  0    2*E-3*M  2*M    0    0   ;     % NMS
           2*E-M  2*M  2*E-3*M  0      0    0   ];    % OMS
    rows1 = {'SP'; 'NMS'; 'OMS'};
    cols1 = {'XOR', 'Addition', 'Comparison', 'Multiplication', 'Bitshift', 'tanh'};
    fprintf('\nTable 1 - Complexity per iteration for different CN update rules\n');
    fprintf('%-6s', 'Alg.'); fprintf('%16s', cols1{:}); fprintf('\n');
    for r = 1:3
        fprintf('%-6s', rows1{r});
        for k = 1:6
            if T1(r,k) == 0, fprintf('%16s', '-'); else, fprintf('%16d', T1(r,k)); end
        end
        fprintf('\n');
    end
    % symbolic form exactly as printed in the paper
    fprintf('\nSymbolic: SP  -> mult 2E-M, bit-shift 2E, tanh 2E\n');
    fprintf('          NMS -> XOR 2E-M, comparison 2E-3M, mult 2M\n');
    fprintf('          OMS -> XOR 2E-M, addition 2M, comparison 2E-3M\n');
    writetable(array2table(T1, 'RowNames', rows1, 'VariableNames', cols1), ...
        sprintf('table1_code%d.csv', c), 'WriteRowNames', true);

    %% ---------------- Table 2 : scheduling strategies (per iteration) ----------
    % columns: V2C update | C2V update | Residual computation | Comparison
    %   Flooding: E, E, -, -        LBP: E, E, -, -
    %   RBP     : E(dv-1), E, E(dc-1)(dv-1), E(E-1)
    T2 = [ E          E  0                    0       ;   % Flooding
           E          E  0                    0       ;   % LBP
           E*(dv-1)   E  E*(dc-1)*(dv-1)      E*(E-1) ];  % RBP
    rows2 = {'Flooding'; 'LBP'; 'RBP'};
    cols2 = {'V2C_update', 'C2V_update', 'Residual_comp', 'Comparison'};
    fprintf('\nTable 2 - Complexity per iteration for scheduling algorithms\n');
    fprintf('%-10s', 'Schedule'); fprintf('%16s', cols2{:}); fprintf('\n');
    for r = 1:3
        fprintf('%-10s', rows2{r});
        for k = 1:4
            if T2(r,k) == 0, fprintf('%16s', '-'); else, fprintf('%16.0f', T2(r,k)); end
        end
        fprintf('\n');
    end
    fprintf('\nSymbolic: RBP -> V2C E(dv-1), C2V E, residual E(dc-1)(dv-1), comparison E(E-1)\n');
    fprintf('RBP / LBP per-iteration V2C+C2V ratio = %.2f\n', ...
            (T2(3,1)+T2(3,2)) / (T2(2,1)+T2(2,2)));
    writetable(array2table(T2, 'RowNames', rows2, 'VariableNames', cols2), ...
        sprintf('table2_code%d.csv', c), 'WriteRowNames', true);
end