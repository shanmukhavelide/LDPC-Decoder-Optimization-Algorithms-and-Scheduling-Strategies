function [x, sig, status] = crossing_info(snr,nFE,nF,target)
% Eb/N0 where FER first falls from above to <= target, by linear interpolation of log10(FER).
% sig = 1-sigma uncertainty (dB) from the error counts (delta method: std of log10 FER = 0.4343/sqrt(nFE)).
x = NaN; sig = NaN; status = 'ok';
ok = nF > 0; snr = snr(ok); nFE = nFE(ok); nF = nF(ok);
if isempty(snr), status = 'no data'; return; end
fer = max(nFE,0.5)./nF;
if fer(1) <= target, status = 'below range'; return; end
k = find(fer(2:end) <= target & fer(1:end-1) > target, 1);
if isempty(k), status = 'above range'; return; end
l1 = log10(fer(k)); l2 = log10(fer(k+1)); t = log10(target); dx = snr(k+1)-snr(k);
x = snr(k) + (t-l1)/(l2-l1)*dx;
s1 = 0.4343/sqrt(max(nFE(k),1)); s2 = 0.4343/sqrt(max(nFE(k+1),1));
d1 = dx*(t-l2)/(l2-l1)^2; d2 = -dx*(t-l1)/(l2-l1)^2;
sig = sqrt((d1*s1)^2 + (d2*s2)^2);
if min(nFE(k),nFE(k+1)) < 10, status = 'low error count'; end
end
