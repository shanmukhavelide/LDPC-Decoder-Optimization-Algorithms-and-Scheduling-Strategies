A = load('gps_l1c_H.txt'); B = load('sprbp_gps_UPIHALF.mat');
for I = {'I10','I25'}
    a = A.RES.gps.SP.RBP.(I{1}); b = B.RES.gps.SP.RBP.(I{1});
    fprintf('\n%s  snr | base err/frames FER | E/2 err/frames FER\n',I{1});
    for s = b.snr
        ia = find(abs(a.snr-s)<1e-6); ib = find(abs(b.snr-s)<1e-6);
        if isempty(ia), continue; end
        fprintf('%5.2f | %3d/%7d %.1e | %3d/%7d %.1e\n',s,a.nFE(ia),a.nF(ia),a.nFE(ia)/a.nF(ia),b.nFE(ib),b.nF(ib),b.nFE(ib)/b.nF(ib));
    end
end