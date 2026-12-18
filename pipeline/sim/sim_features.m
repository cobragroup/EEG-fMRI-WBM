function [abmat, FC, aPow, spec, ok] = sim_features(cfg)
% sim_features — one 600-s simulation (C MEX model) and the quantities stored per run in the
% sensitivity sweeps: alpha envelope / BOLD coupling (41 x 41), BOLD FC, relative alpha power and
% EEG spectra. Identical to the per-run block of the sweep task scripts that produced the paper's runs
% (crop 10000:end-5000, alpha 8-12 Hz Hilbert envelope -> hrf convolution -> 10 Hz -> band-pass
% 0.008-0.09 Hz; BOLD likewise; C = corr(envelope, BOLD)). ok = false for an unstable run (NaN outputs).
abmat = nan(41,41); FC = nan(41,41); aPow = nan(1,41); spec = nan(77,41); ok = false;
[~,~,EEG,BOLDReady] = WBM_WC_8pop(cfg);
if isempty(BOLDReady) || size(BOLDReady,2) < cfg.duration*1000 || any(isnan(BOLDReady(:))) || any(isnan(EEG(:)))
    return
end
E = double(EEG); B = double(BOLDReady);
% --- alpha-BOLD (vectorized over regions; identical to the per-region loop to ~1e-12) ---
X = bandpass(E',[8 12],1000); X = X(10000:end-5000,:);
X = normalize(abs(hilbert(X)));
X = normalize(conv2(X, cfg.hrf1000(:), 'valid'));
X = bandpass(resample(X,1,100),[0.008 .09],10);
Y = B(:,10000:end-5000)';
Y = normalize(conv2(Y, cfg.hrf1000(:), 'valid'));
Y = bandpass(resample(Y,1,100),[0.008 .09],10);
abmat = corr(X,Y);
% --- FC and relative alpha as in the group analysis, vectorized ---
BOLD = normalize(conv2(normalize(B(:,10000:end-5000)'), cfg.hrf1000(:), 'valid'));
C = corr(BOLD); C(logical(eye(41))) = 0; FC = C;
[power,f,~] = stft(E(:,10000:end)',1000,'Window',hann(2000,"periodic"));
power = squeeze(median(abs(power).^2,2));
aPow = 100*sum(power(f>8 & f<12,:))./sum(power(f>1 & f<40,:));
spec = power(f>1 & f<40,:);              % EEG spectra, 1<f<40 (77 bins x 41 regions)
ok = true;
end
