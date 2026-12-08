function [P1, P2] = ru_parity_setup(A, B, C, D, E, T)
%RU_PARITY_SETUP  Parity generators for the IS-GPS-800 L1C LDPC encoder.
%   H = [ A B T ; C D E ]   (Figure 3.2-5 of IS-GPS-800, after Richardson-Urbanke)
%   Sizes for a code with m checks, k info bits, gap g:
%       A: (m-g) x k   B: (m-g) x g   T: (m-g) x (m-g), lower triangular
%       C:   g   x k   D:   g   x g   E:   g   x (m-g)
%   IS-GPS-800 Sec. 3.2.3.4 (all arithmetic mod 2):
%       phi = E*T^-1*B + D
%       p1  = phi^-1 * (E*T^-1*A + C) * s
%       p2  = T^-1 * (A*s + B*p1)
%       codeword = [ s ; p1 ; p2 ]
%   This function precomputes  P1 (g x k)  and  P2 ((m-g) x k)  so that
%       p1 = P1*s,  p2 = P2*s   ->   C = [S, mod(S*P1',2), mod(S*P2',2)]
A = double(full(A)); B = double(full(B)); C = double(full(C));
D = double(full(D)); E = double(full(E)); T = double(full(T));

TinvA = gf2_lower_solve(T, A);
TinvB = gf2_lower_solve(T, B);
phi   = mod(E*TinvB + D, 2);
P1    = mod(gf2_inv(phi) * mod(E*TinvA + C, 2), 2);
P2    = gf2_lower_solve(T, mod(A + B*P1, 2));
end
