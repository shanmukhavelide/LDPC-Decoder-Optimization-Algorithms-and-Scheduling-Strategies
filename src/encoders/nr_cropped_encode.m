function C = nr_cropped_encode(S, H, Z)
%NR_CROPPED_ENCODE  Systematic encoder for the cropped 5G NR BG1 code.
%   C = nr_cropped_encode(S, H, Z)
%     S : F x 528 matrix of information bits (one frame per row, 0/1)
%     H : sparse 600 x 1128 parity-check matrix from nr_cropped_H
%     Z : lifting size (24)
%     C : F x 1128 codewords, columns [ s(528) | p_core(96) | p_ext(504) ]
%
%   Method (same structure as the 5G NR encoder, Sec. 5.3.2 of TS 38.212):
%   1) The first 4 block-rows (96 rows) hold the "core" parity part
%      [A | B] with a dual-diagonal B. With lambda_i = A_i * s (mod 2):
%          p1 = lambda_1 + lambda_2 + lambda_3 + lambda_4
%          p2 = lambda_1 + P^1 * p1
%          p3 = lambda_2 + p1 + p2
%          p4 = lambda_3 + p3          (row 4 is then satisfied automatically)
%      (the three blocks of column 23 are P^1, P^0, P^1, so the P^1 terms cancel
%      when the four rows are added, leaving p1 = sum of the lambdas)
%   2) Each extension row (rows 5..25) contains one identity block in its own
%      parity column, so its parity block is a plain XOR of the info and
%      core-parity blocks it touches: p_ext = H(97:end, 1:624) * [s; p_core].
kb  = 22;                                   % info block-columns
K   = kb*Z;                                 % 528
F   = size(S,1);
St  = double(S.');                          % K x F

blk = @(i,j) H((i-1)*Z+1:i*Z, (j-1)*Z+1:j*Z);   % Z x Z block (i,j), 1-based

% --- core parity -------------------------------------------------------
lam = mod(H(1:4*Z, 1:K) * St, 2);           % 96 x F  (A*s for the 4 core rows)
l1 = lam(0*Z+1:1*Z,:);  l2 = lam(1*Z+1:2*Z,:);
l3 = lam(2*Z+1:3*Z,:);  l4 = lam(3*Z+1:4*Z,:);
c1 = kb+1;                                  % first core parity block-column (23)

p1 = mod(l1 + l2 + l3 + l4, 2);
p2 = mod(l1 + blk(1,c1)   * p1, 2);
p3 = mod(l2 + blk(2,c1)   * p1 + blk(2,c1+1) * p2, 2);
p4 = mod(l3 + blk(3,c1+2) * p3, 2);         % block(3,c1+3) is the identity

Pcore = [p1; p2; p3; p4];                   % 96 x F

% --- extension parity --------------------------------------------------
Pext = mod(H(4*Z+1:end, 1:K+4*Z) * [St; Pcore], 2);   % 504 x F

C = [St; Pcore; Pext].';                    % F x 1128
end
