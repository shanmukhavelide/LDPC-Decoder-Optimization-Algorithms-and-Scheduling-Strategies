%% tables_1_2.m -- Tables 1 and 2 (analytic complexity per iteration). Runs instantly.
codes = {'GPS L1C (1200,600)',4818,600,4818/1200,4818/600; 'NR-BG1 (1128,528)',5184,600,5184/1128,5184/600};
for c = 1:2
    nm = codes{c,1}; E = codes{c,2}; M = codes{c,3}; dv = codes{c,4}; dc = codes{c,5};
    fprintf('\n##### %s : E=%d, M=%d, dv=%.2f, dc=%.2f #####\n',nm,E,M,dv,dc);
    fprintf('\nTable 1: CN update rules, operations per iteration\n');
    fprintf('%-5s %8s %9s %11s %15s %10s %10s\n','Alg','XOR','Addition','Comparison','Multiplication','Bit-shift','tanh');
    fprintf('%-5s %8s %9s %11s %15d %10d %10d\n','SP','-','-','-',2*E-M,2*E,2*E);
    fprintf('%-5s %8d %9s %11d %15d %10s %10s\n','NMS',2*E-M,'-',2*E-3*M,2*M,'-','-');
    fprintf('%-5s %8d %9d %11d %15s %10s %10s\n','OMS',2*E-M,2*M,2*E-3*M,'-','-','-');
    fprintf('\nTable 2: scheduling, operations per iteration\n');
    fprintf('%-9s %12s %10s %18s %14s\n','Schedule','V2C update','C2V update','Residual comp.','Comparison');
    fprintf('%-9s %12d %10d %18s %14s\n','Flooding',E,E,'-','-');
    fprintf('%-9s %12d %10d %18s %14s\n','LBP',E,E,'-','-');
    fprintf('%-9s %12.0f %10d %18.0f %14.3g\n','RBP',E*(dv-1),E,E*(dc-1)*(dv-1),E*(E-1));
end
