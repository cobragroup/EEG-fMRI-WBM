% r12_model_knockout_reference.m — reference spectrum for the knockout simulations (data/derived/model/).
% refSpectrum = mean over the 200 runs at the fitted parameters of EEGpowerAll in GroupAllVals.mat
% (2000 frequency bins x 41 areas), exactly as computed at the start of the knockout script.
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
if isempty(RAW_DIR), error('Set WBM_RAW_ROOT to the original project folder.'); end
RES = fullfile(RAW_DIR, 'results', 'WBM_20250424_2306_1hem_nGen_400_popSize_200_wfit_1MAD_28params_fitBOLD_EEG_relAlpha');
load(fullfile(RES, 'groupAnalysis', 'GroupAllVals.mat'), 'EEGpowerAll');
refSpectrum = mean(EEGpowerAll, 3);
info = 'mean EEG spectrum (stft, hann 2000, median over windows) of the 200 runs at the fitted parameters, 2000 bins x 41 areas';
save(fullfile(DERIVED_DIR, 'model', 'knockout_reference.mat'), 'refSpectrum', 'info', '-v7');
fprintf('wrote data/derived/model/knockout_reference.mat\n');
