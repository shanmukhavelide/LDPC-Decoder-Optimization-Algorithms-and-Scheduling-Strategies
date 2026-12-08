function x = ebn0_at_fer(snr,fer,target)
x = NaN; lf = log10(fer);
for k = 2:numel(snr)
    if fer(k) <= target && fer(k-1) > target
        x = snr(k-1) + (log10(target)-lf(k-1))/(lf(k)-lf(k-1))*(snr(k)-snr(k-1)); return;
    end
end
end
