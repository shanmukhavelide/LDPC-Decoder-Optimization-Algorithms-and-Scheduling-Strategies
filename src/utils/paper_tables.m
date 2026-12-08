function [t3,t4,t5,t6] = paper_tables()
% Values printed in the paper. Rows: SP, NMS, OMS.
% t3/t4: Eb/N0 [dB] at FER=1e-4, columns = Imax10 (Flooding,LBP,RBP), Imax25 (Flooding,LBP,RBP).  t3 = GPS L1C, t4 = NR.
t3 = [3.30 2.40 2.90 2.30 2.10 2.90; 3.38 2.57 2.43 2.45 2.34 2.43; 3.33 2.42 4.64 2.30 2.15 4.64];
t4 = [3.37 2.74 3.48 2.65 2.41 3.48; 3.54 3.24 3.37 2.96 2.87 3.37; 3.42 2.79 5.75 2.71 2.48 5.75];
% t5/t6: average iterations (Imax=10), columns = 2 dB (Flooding,LBP,RBP), 3 dB (Flooding,LBP,RBP)
t5 = [8.47 4.83 3.57 5.43 3.14 2.35; 8.47 5.30 3.77 5.43 3.24 2.37; 8.92 5.20 4.01 5.66 3.25 2.43];
t6 = [9.18 5.46 3.97 6.48 3.67 2.46; 9.63 7.12 4.88 6.94 4.32 2.97; 9.52 6.16 4.24 6.81 3.91 2.62];
end
