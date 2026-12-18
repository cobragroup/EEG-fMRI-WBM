% r03_methods.m — simulated fit at the optimized parameters for Fig 1D.
% The 200 seeded simulations with the measured T1w/T2w map (the 'real' condition of the surrogate test,
% pipelines/t1t2_surrogates_v2/out/real_s000_*.mat in WBM_RAW_ROOT, 8 files of 25 simulations) are the
% runs behind R_BOLD, R_EEG and R_RelAlpha in the text, in Fig 1D and in Table 1.
% Writes data/derived/methods/fig1_fit.mat:
%   sim_fc               FC averaged over the 200 simulations (41 x 41)
%   sim_spec_mean_runs   EEG spectrum averaged over the 200 simulations (77 bins x 41 areas)
%   alpha_area_spectra   EEG spectrum averaged over the five posterior areas (modelCfg.alphaMax_I),
%                        one column per simulation (77 x 200)
%   aPow_mean            relative alpha power in %, averaged over the 200 simulations (1 x 41)
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
if isempty(RAW_DIR), error('Set WBM_RAW_ROOT to the original project folder.'); end
load(fullfile(MODEL_DIR, 'modelCfg.mat'), 'modelCfg');
rf = dir(fullfile(RAW_DIR, 'pipelines', 't1t2_surrogates_v2', 'out', 'real_s000_*.mat'));
assert(numel(rf) == 8, 'expected 8 files of 25 seeded runs');
SimBOLDFC_group = []; aPow_group = []; EEGpowerAll = []; okAll = logical([]);
for k = 1:numel(rf)
    R = load(fullfile(rf(k).folder, rf(k).name), 'FC', 'aPow', 'spec', 'ok');
    SimBOLDFC_group = cat(3, SimBOLDFC_group, R.FC);
    aPow_group      = [aPow_group; R.aPow];
    EEGpowerAll     = cat(3, EEGpowerAll, R.spec);      % 77 freq bins (1.5-39.5 Hz) x area x run
    okAll           = [okAll; logical(R.ok(:))];
end
assert(all(okAll) && size(SimBOLDFC_group,3) == 200, 'seeded runs incomplete or unstable');
f_idx = 1:size(EEGpowerAll,1);
sim_fc = mean(SimBOLDFC_group,3);
sim_spec_mean_runs = mean(EEGpowerAll(f_idx,:,:),3);
alpha_area_spectra = squeeze(mean(EEGpowerAll(f_idx,modelCfg.alphaMax_I,:),2));
aPow_mean = mean(aPow_group,1);
outDir = fullfile(DERIVED_DIR, 'methods'); if ~exist(outDir, 'dir'), mkdir(outDir); end
save(fullfile(outDir, 'fig1_fit.mat'), 'sim_fc', 'sim_spec_mean_runs', 'alpha_area_spectra', 'aPow_mean', '-v7');
fprintf('wrote data/derived/methods/fig1_fit.mat\n');
