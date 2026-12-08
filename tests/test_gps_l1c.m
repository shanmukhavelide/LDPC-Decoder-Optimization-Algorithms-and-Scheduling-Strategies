%% test_gps_l1c.m  -  GPS L1C subframe-2 LDPC code (1200,600): load, encode, verify
%  Needs gps_l1c_H.mat (variables H, A, B, C, D, E, T) in this folder.
%  Layout of H (IS-GPS-800 Fig. 3.2-5):   H = [ A B T ; C D E ]
%  Codeword order broadcast: [ s (600) ; p1 (1) ; p2 (599) ]
clear; clc; rng(2);
S = load('gps_l1c_H.mat');
H = double(S.H);  A = double(S.A);  B = double(S.B);
C = double(S.C);  D = double(S.D);  E = double(S.E);  T = double(S.T);
[M, N] = size(H);  K = N - M;
Ne = nnz(H);

fprintf('--- GPS L1C subframe-2 code ---------------------------\n');
fprintf('H size           : %d x %d  (K = %d, N = %d, rate = %.3f)\n', M, N, K, N, K/N);
fprintf('Edges E          : %d   (paper: 4818)\n', Ne);
fprintf('Avg CN degree dc : %.2f (paper: 8.03)\n', Ne/M);
fprintf('Avg VN degree dv : %.3f (paper: 4.01)\n', Ne/N);
fprintf('H equals [A B T; C D E]        : %d\n', isequal(H, [A B T; C D E]));
fprintf('T lower triangular, unit diag  : %d\n', nnz(triu(T,1))==0 && all(diag(T)==1));

% IS-GPS-800 Sec. 3.2.3.4 encoder:  p1 = phi^-1 (E T^-1 A + C) s,  p2 = T^-1 (A s + B p1)
[P1, P2] = ru_parity_setup(A, B, C, D, E, T);
Sbits = randi([0 1], 3000, K);
Cw    = [Sbits, mod(Sbits*P1.',2), mod(Sbits*P2.',2)];
nbad  = nnz(mod(H * Cw.', 2));
fprintf('Frames encoded   : %d,  nonzero syndromes : %d (must be 0)\n', size(Sbits,1), nbad);
assert(nbad == 0, 'Syndrome check failed.');

% independent check with a generic GF(2) systematic encoder built from H
Pg = mod(gf2_inv(H(:,K+1:end)) * H(:,1:K), 2);
Cg = [Sbits, mod(Sbits*Pg.', 2)];
fprintf('IS-GPS-800 encoder == generic GF(2) encoder : %d\n', isequal(Cw, Cg));
assert(isequal(Cw, Cg));
fprintf('GPS L1C encoder PASSED.\n');
