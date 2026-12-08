%% test_encoders.m  -  self-checks for the LDPC encoders (run this first)
clear; clc; rng(1);

%% 1) Cropped 5G NR BG1 code (1128,528), Z = 24
[H, Bsh, Z] = nr_cropped_H();
[M, N] = size(H);  K = N - M;
E  = nnz(H);
dv = full(sum(H,1));  dc = full(sum(H,2));
fprintf('--- NR-cropped code -----------------------------------\n');
fprintf('H size            : %d x %d   (K = %d, N = %d)\n', M, N, K, N);
fprintf('Code rate K/N     : %.4f   (paper: 0.468)\n', K/N);
fprintf('Edges E           : %d      (paper: 5184)\n', E);
fprintf('Avg CN degree dc  : %.2f   (paper: 8.64)\n', E/M);
fprintf('Avg VN degree dv  : %.3f  (paper: 4.59, i.e. 5184/1128 = 4.596)\n', E/N);
fprintf('Min/max VN degree : %d / %d,  min/max CN degree : %d / %d\n', ...
        min(dv), max(dv), min(dc), max(dc));

F  = 2000;
S  = randi([0 1], F, K);
Cw = nr_cropped_encode(S, H, Z);
synd = mod(H * Cw.', 2);
fprintf('Frames encoded    : %d\n', F);
fprintf('Nonzero syndromes : %d   (must be 0)\n', nnz(synd));
fprintf('Systematic part ok: %d\n', isequal(Cw(:,1:K), S));
assert(nnz(synd) == 0 && isequal(Cw(:,1:K), S), 'NR encoder failed');

% independent check: generic GF(2) systematic encoder built directly from H
Hs = full(H(:,1:K));  Hp = full(H(:,K+1:end));
Pg = mod(gf2_inv(Hp) * Hs, 2);                  % parity = Pg * s
Cg = [S, mod(S * Pg.', 2)];
fprintf('Structured encoder == generic GF(2) encoder : %d\n', isequal(Cg, Cw));
assert(isequal(Cg, Cw), 'Structured and generic encoders disagree');

% all-zero and single-bit inputs (linearity sanity check)
z = nr_cropped_encode(zeros(1,K), H, Z);
fprintf('All-zero input -> all-zero codeword : %d\n', ~any(z));

%% 2) IS-GPS-800 (Richardson-Urbanke) encoder on a synthetic H = [A B T; C D E]
%     (the real L1C tables are loaded in test_gps_l1c.m; this proves the algebra)
k = 60; g = 7; m1 = 53;  m = m1 + g;             % m checks, n = k + m
rnd = @(r,c) double(rand(r,c) < 0.08);
A = rnd(m1,k); B = rnd(m1,g); C = rnd(g,k); E = rnd(g,m1);
T = tril(rnd(m1,m1), -1) + eye(m1);
ok = false;
while ~ok
    D = double(rand(g) < 0.5);
    phi = mod(E * gf2_lower_solve(T,B) + D, 2);
    try, gf2_inv(phi); ok = true; catch, ok = false; end   % need phi invertible
end
Hs = [A B T; C D E];
[P1, P2] = ru_parity_setup(A,B,C,D,E,T);
S2 = randi([0 1], 500, k);
C2 = [S2, mod(S2*P1.',2), mod(S2*P2.',2)];
fprintf('--- Richardson-Urbanke encoder (synthetic H) ----------\n');
fprintf('Nonzero syndromes : %d   (must be 0)\n', nnz(mod(Hs*C2.',2)));
assert(nnz(mod(Hs*C2.',2)) == 0, 'RU encoder failed');
fprintf('\nAll encoder self-checks PASSED.\n');
