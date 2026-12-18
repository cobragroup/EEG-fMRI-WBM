% r50_knockout.m — reduced knockout outputs for Fig 5 and the knockout results in the text.
% Reads the raw knockout simulations (10 runs per knockout, Knock_out_2025/*/FitRes_*.mat) and the
% 200 runs of the optimized model (groupAnalysis/GroupAllVals.mat) and writes
% data/derived/knockout/knockout.mat with
%   fit.*      the three fit values (EEG spectrum, BOLD FC, relative alpha) of every run of every
%              knockout: local connections 8x8x10, thalamic/feedforward/feedback inputs 8x10,
%              and the six structural knockouts 10x3 (NaN = run diverged)
%   panel(c)   for the six knockouts shown in Fig 5B and 5D: posterior EEG spectrum (77 x 10 runs)
%              and BOLD FC (41 x 41 x 10 runs) of every run
%   BOLDfc_baseline       median BOLD FC over the 200 runs of the optimized model (diagonal 0)
%   refSpectrumOcc_norm   posterior EEG spectrum of the optimized model (mean over the 200 runs,
%                         1-40 Hz, averaged over the five posterior areas, normalized to max 1)
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
if isempty(RAW_DIR), error('Set WBM_RAW_ROOT to the original project folder.'); end
RES = fullfile(RAW_DIR, 'results', 'WBM_20250424_2306_1hem_nGen_400_popSize_200_wfit_1MAD_28params_fitBOLD_EEG_relAlpha');
KO  = fullfile(RES, 'Knock_out_2025');
outDir = fullfile(DERIVED_DIR, 'knockout');
if ~exist(outDir, 'dir'), mkdir(outDir); end
load(fullfile(MODEL_DIR, 'modelCfg.mat'), 'modelCfg');
nSims = 10;
popNames = {'E_sup', 'PV_sup', 'SST_sup', 'VIP_sup', 'E_inf', 'PV_inf', 'SST_inf', 'VIP_inf'};

%% Fit values of every knockout run
fit = struct();
for i = 1:nSims
    S = load(fullfile(KO, 'LocC_1_by_1', sprintf('FitRes_%d.mat', i)));
    fit.local_EEG(:,:,i) = S.y_EEGAll; fit.local_BOLD(:,:,i) = S.y_BOLDAll; fit.local_relAlpha(:,:,i) = S.y_relAlphaAll;
end
inter = {'thalamus', 'Thalamus_1_by_1'; 'feedforward', 'Feedforward_1_by_1'; 'feedback', 'Feedback_1_by_1'};
for c = 1:size(inter, 1)
    for i = 1:nSims
        S = load(fullfile(KO, inter{c,2}, sprintf('FitRes_%d.mat', i)));
        fit.([inter{c,1} '_EEG'])(:,i) = S.y_EEGAll;
        fit.([inter{c,1} '_BOLD'])(:,i) = S.y_BOLDAll;
        fit.([inter{c,1} '_relAlpha'])(:,i) = S.y_relAlphaAll;
    end
end
other = {'SC', 'SC_down'; 'delays', 'Delays_down'; 'grad_PYR', 'CH_E_down'; 'grad_PV', 'CH_PV_down'; ...
         'grad_SST', 'CH_SST_down'; 'grad_TH', 'CH_TH_down'};
for c = 1:size(other, 1)
    y = nan(nSims, 3);
    for i = 1:nSims
        S = load(fullfile(KO, other{c,2}, sprintf('FitRes_%d.mat', i)));
        y(i,:) = [S.y_EEGAll S.y_BOLDAll S.y_relAlphaAll];
    end
    fit.(other{c,1}) = y;     % columns: EEG, BOLD, relative alpha
end

%% Per-run spectra and BOLD FC of the six knockouts in Fig 5B/D
%  name, folder, file pattern, column in the multi-output files (0 = single output)
pc = {'SC',            'SC_down',              'FitRes_%d.mat',     0;
      'delays',        'Delays_down',          'FitRes_%d.mat',     0;
      'grad_PYR',      'CH_E_down',            'FitRes_%d.mat',     0;
      'local_PVsup_PVsup', 'LocC_1_by_1_selected', 'FitRes_2_2_%d.mat', 0;
      'FF_Esup',       'Feedforward_1_by_1',   'FitRes_%d.mat',     1;
      'TH_Esup',       'Thalamus_1_by_1',      'FitRes_%d.mat',     1};
panel = struct('name', {}, 'source', {}, 'powerOcc', {}, 'SimBOLDFC', {});
for c = 1:size(pc, 1)
    P = nan(77, nSims); F = nan(41, 41, nSims);
    for i = 1:nSims
        S = load(fullfile(KO, pc{c,2}, sprintf(pc{c,3}, i)), 'powerOccAll', 'SimBOLDFCAll');
        if pc{c,4} > 0
            P(:,i) = S.powerOccAll(:, pc{c,4}); F(:,:,i) = S.SimBOLDFCAll(:,:,pc{c,4});
        else
            P(:,i) = S.powerOccAll; F(:,:,i) = S.SimBOLDFCAll;
        end
    end
    panel(c).name = pc{c,1}; panel(c).source = sprintf('%s/%s', pc{c,2}, pc{c,3});
    panel(c).powerOcc = P; panel(c).SimBOLDFC = F;
end

%% Optimized model (200 runs): baseline BOLD FC and posterior EEG spectrum
G = load(fullfile(RES, 'groupAnalysis', 'GroupAllVals.mat'), 'SimBOLDFC_group', 'EEGpowerAll');
BOLDfc_baseline = median(G.SimBOLDFC_group, 3);
BOLDfc_baseline(logical(eye(size(BOLDfc_baseline)))) = 0;
% frequency mask of evalFitness (1-40 Hz of the 2000-point STFT), as in the knockout script
[~, f] = stft(zeros(600001, 1), 1000, 'Window', hann(2000, "periodic"));
f_mask = f > 1 & f < 40;
refSpectrum = mean(G.EEGpowerAll, 3);
refSpectrum_filtered = refSpectrum(f_mask, :);
refSpectrumOcc = mean(refSpectrum_filtered(:, modelCfg.alphaMax_I), 2);
refSpectrumOcc_norm = refSpectrumOcc / max(refSpectrumOcc);

info = ['Knockout simulations, 10 runs each (fit values, and spectra/BOLD FC of the six knockouts in Fig 5), ' ...
        'baseline = 200 runs of the optimized model. popNames gives the population order.'];
save(fullfile(outDir, 'knockout.mat'), 'fit', 'panel', 'BOLDfc_baseline', 'refSpectrumOcc_norm', ...
     'popNames', 'nSims', 'info', '-v7');
fprintf('wrote data/derived/knockout/knockout.mat\n');
