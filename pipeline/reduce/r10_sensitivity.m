% r10_sensitivity.m — one-at-a-time sensitivity sweep, reduced for Fig 2, Fig 3 and Fig S1.
%
% Input (not distributed, 1.3 GB): SensitivityAnalysis/steps30_nSim200/AllSimsData_sensAnal_vis.mat
% and AllParameterSetups.mat. 28 stored positions x 30 steps x 200 runs = 168,000 simulations; per run the
% fit to the empirical BOLD FC, EEG spectrum and relative alpha map, the simulated FC (41 x 41),
% spectrum at the alpha-peak areas (77 bins) and relative alpha (41 areas).
%
% Output: data/derived/sensitivity/sweep_summary.mat with, for each of the 840 settings, the mean over
% its 200 runs (NaN runs skipped), the 5th and 95th percentiles of the three fits and the number of
% failed runs. This is the averaging block of the original figure script, unchanged, so every value
% the figures read is identical.
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
if isempty(RAW_DIR), error('Set WBM_RAW_ROOT to the original project folder.'); end
resultsFolder = fullfile(RAW_DIR, 'results', ...
    'WBM_20250424_2306_1hem_nGen_400_popSize_200_wfit_1MAD_28params_fitBOLD_EEG_relAlpha', ...
    'SensitivityAnalysis', 'steps30_nSim200');
nSimsSame = 200;
nStepsParam = 30;
load(fullfile(resultsFolder, 'AllParameterSetups.mat'))
load(fullfile(resultsFolder, 'AllSimsData_sensAnal_vis.mat'))

%% Average over same parameter sets (as in the original figure script)
UniqueSetups = AllParameterSetups(1:nSimsSame:end,:);
TotalFitUn = [];
BOLDFitUn = [];
EEGFitUn = [];
EEG_BOLDFitUn = [];
EEG_BOLD2SimFitUn = [];
relAlphaFitUn = [];
powerAllUn = [];
BOLDFCAllUn = [];
for i = 1:size(UniqueSetups,1)
tmp = all(AllParameterSetups==UniqueSetups(i,:),2);

TotalFitUn(i,1) = nanmean(TotalFit(tmp));
BOLDFitUn(i,1) = nanmean(BOLDFit(tmp));
EEGFitUn(i,1) = nanmean(EEGFit(tmp));
EEG_BOLDFitUn(i,1) = nanmean(EEG_BOLDFit(tmp));
EEG_BOLD2SimFitUn(i,1) = nanmean(EEG_BOLD2SimFit(tmp));
relAlphaFitUn(i,1) = nanmean(relAlphaFit(tmp));

% 5th and 95th percentiles
BOLDFitUn(i,3) = prctile(BOLDFit(tmp), 5);
BOLDFitUn(i,4) = prctile(BOLDFit(tmp), 95);
EEGFitUn(i,3) = prctile(EEGFit(tmp), 5);
EEGFitUn(i,4) = prctile(EEGFit(tmp), 95);
relAlphaFitUn(i,3) = prctile(relAlphaFit(tmp), 5);
relAlphaFitUn(i,4) = prctile(relAlphaFit(tmp), 95);

powerAllUn(:,i,1) = nanmean(powerAll(:,tmp),2);
BOLDFCAllUn(:,i,1) = nanmean(BOLDFCAll(:,tmp),2);
relAlphaPowUn(:,i,1) = nanmean(relAlphaPow(:,tmp),2);

% number of failed runs
TotalFitUn(i,2) = sum(isnan(TotalFit(tmp)));
BOLDFitUn(i,2) = sum(isnan(BOLDFit(tmp)));
EEGFitUn(i,2) = sum(isnan(EEGFit(tmp)));
relAlphaFitUn(i,2) = sum(isnan(relAlphaFit(tmp)));
powerAllUn(:,i,2) = sum(any(isnan(powerAll(:,tmp)),1));
BOLDFCAllUn(:,i,2) = sum(any(isnan(BOLDFCAll(:,tmp)),1));
relAlphaPowUn(:,i,2) = sum(any(isnan(relAlphaPow(:,tmp)),1));
end

% The sweep also varied one extra value, position 16 of the original 28-entry vectors (a weight on the PV
% populations in the EEG readout, which the EEG does not contain, so it had no effect). Its 30 settings
% are runs at the fitted values of all 27 model parameters: their mean fits are kept as fit_at_optimum,
% and the settings and the column are left out.
rx = (16-1)*nStepsParam + (1:nStepsParam);
fit_at_optimum = [EEGFitUn(rx(1),1) BOLDFitUn(rx(1),1) relAlphaFitUn(rx(1),1)];   % R_EEG, R_BOLD, R_RelAlpha
for fx = {'BOLDFitUn','EEGFitUn','relAlphaFitUn','TotalFitUn','EEG_BOLDFitUn','EEG_BOLD2SimFitUn'}, eval([fx{1} '(rx,:) = [];']); end
for fx = {'powerAllUn','BOLDFCAllUn','relAlphaPowUn'}, eval([fx{1} '(:,rx,:) = [];']); end
UniqueSetups(rx,:) = []; UniqueSetups(:,16) = [];
info = ['One-at-a-time sweep: 27 parameters x 30 steps (rows ordered parameter-major), 200 runs each. ' ...
    'Column 1 = mean over runs (NaN skipped), 2 = failed runs, 3/4 = 5th/95th percentile (fits only). ' ...
    'BOLDFCAllUn: 41*41 FC entries; powerAllUn: 77 frequency bins (mean over the alpha-peak areas); ' ...
    'relAlphaPowUn: 41 areas.'];
outDir = fullfile(DERIVED_DIR, 'sensitivity');
if ~exist(outDir, 'dir'), mkdir(outDir); end
save(fullfile(outDir, 'sweep_summary.mat'), 'UniqueSetups', 'nStepsParam', 'nSimsSame', ...
    'BOLDFitUn', 'EEGFitUn', 'relAlphaFitUn', 'TotalFitUn', 'EEG_BOLDFitUn', 'EEG_BOLD2SimFitUn', ...
    'powerAllUn', 'BOLDFCAllUn', 'relAlphaPowUn', 'fit_at_optimum', 'info', '-v7');
fprintf('wrote data/derived/sensitivity/sweep_summary.mat\n');
