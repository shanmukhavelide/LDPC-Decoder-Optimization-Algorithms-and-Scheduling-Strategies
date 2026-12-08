function [H,R,punct,name] = load_code(code)
% 'gps': reads gps_l1c_H.txt (lines "row col", 1-based; 600x1200; built from IS-GPS-800).
% 'nr' : reads bg1_V_set1.csv (46x68 V values of TS 38.212 Table 5.3.2-2, set containing Z=24; -1 = empty),
%        crops 25 rows x 47 columns, lifts with Z=24. First 2 columns (48 bits) are punctured.
switch code
    case 'gps'
        R = 0.5; punct = [];
        if ~exist('gps_l1c_H.txt','file'), error('gps_l1c_H.txt not found: run from the package folder.'); end
        L = load('gps_l1c_H.txt'); H = double(sparse(L(:,1),L(:,2),1,600,1200) ~= 0);
        name = 'GPS L1C (1200,600)';
        if nnz(H) ~= 4818, warning('nnz(H)=%d, paper has E=4818',nnz(H)); end
    case 'nr'
        Z = 24; Mb = 25; Nb = 47; R = 528/1128; punct = 1:2*Z;      % R as quoted in the paper
        if ~exist('bg1_V_set1.csv','file'), error('bg1_V_set1.csv not found: run from the package folder.'); end
        try, V = readmatrix('bg1_V_set1.csv'); catch, V = csvread('bg1_V_set1.csv'); end
        V = V(1:Mb,1:Nb); V(isnan(V)) = -1;
        H = sparse(Mb*Z,Nb*Z); I = speye(Z);
        for i = 1:Mb
            for j = 1:Nb
                if V(i,j) >= 0
                    H((i-1)*Z+(1:Z),(j-1)*Z+(1:Z)) = circshift(I,[0 mod(V(i,j),Z)]);
                end
            end
        end
        name = 'cropped 5G NR BG1 (1128,528)';
        if nnz(H) ~= 5184, warning('nnz(H)=%d, paper has E=5184',nnz(H)); end
    otherwise
        error('code must be ''gps'' or ''nr''');
end
H = double(H ~= 0);
end
