% r60_insights.m — reduced data for Supplementary Figures S3-S5 (model insights).
%
% Source: model_insigths_data.mat (3.3 GB): firing rates, local microcircuit FC and EEG spectra of the
% 200 simulations at the optimized parameters. The figures use only the average over the 200 runs, so
% this script stores exactly those averages (computed once here, double precision):
%   RatesMeanAll   41 x 8    mean firing rate per area and population, averaged over runs
%   RatesSTDAll    41 x 8    firing-rate STD per area and population, averaged over runs
%   RatesAllCorr   328 x 328 local/inter-population firing-rate correlation, averaged over runs
%   EEGpower_mean  77 x 41   simulated EEG spectrum on the fitted frequency bins (rows 1003:1079 of the
%                            2000-bin spectrum, i.e. modelCfg.f), averaged over runs
% The variable names are kept so that pipeline/fig/Figure_insights.m reads like the original script; the
% run dimension is already averaged out (mean over a singleton third dimension returns the same values).
%
% It also copies the BrainSMASH statistics (Spearman r, surrogate p, FDR flags) that the figures display,
% and the exported brain maps they were computed from (group level, 41 areas).
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
if isempty(RAW_DIR), error('Set WBM_RAW_ROOT to the original project folder.'); end
RES = fullfile(RAW_DIR, 'results', 'WBM_20250424_2306_1hem_nGen_400_popSize_200_wfit_1MAD_28params_fitBOLD_EEG_relAlpha');
outDir = fullfile(DERIVED_DIR, 'insights');
if ~exist(outDir, 'dir'), mkdir(outDir); end

S = load(fullfile(RES, 'model_insigths_data.mat'), 'RatesMeanAll', 'RatesSTDAll', 'RatesAllCorr', 'EEGpowerAll');
f = 1003:1079;   % frequency bins of modelCfg.f within the 2000-bin spectrum

RatesMeanAll  = mean(S.RatesMeanAll, 3);
RatesSTDAll   = mean(S.RatesSTDAll, 3);
RatesAllCorr  = mean(S.RatesAllCorr, 3);
EEGpower_mean = squeeze(mean(S.EEGpowerAll(f,:,:), 3));

% The figure script averages subsets of the populations (e.g. mean(RatesMeanAll(:,2,:),3)); check that
% averaging first and selecting afterwards gives bit-identical values.
assert(isequal(mean(S.RatesMeanAll(:,2,:),3), RatesMeanAll(:,2)));
assert(isequal(mean(S.RatesMeanAll(:,3,:),3), RatesMeanAll(:,3)));
assert(isequal(mean(S.RatesMeanAll(:,[2 6],:),3), RatesMeanAll(:,[2 6])));
assert(isequal(mean(S.RatesMeanAll(:,1:4,:),3), RatesMeanAll(:,1:4)));
assert(isequal(mean(S.RatesMeanAll(:,[2:4 6:8],:),3), RatesMeanAll(:,[2:4 6:8])));
nRuns = size(S.RatesMeanAll, 3);

info = sprintf(['Averages over the %d simulations at the optimized parameters (model_insigths_data.mat). ' ...
    'EEGpower_mean = mean spectrum on modelCfg.f (rows 1003:1079 of the 2000-bin spectrum).'], nRuns);
save(fullfile(outDir, 'insights_means.mat'), 'RatesMeanAll', 'RatesSTDAll', 'RatesAllCorr', 'EEGpower_mean', 'nRuns', 'info', '-v7');
fprintf('wrote data/derived/insights/insights_means.mat (%d runs)\n', nRuns);

% BrainSMASH statistics shown in the figures
bs = fullfile(RES, 'brainSmash_stat');
sDir = fullfile(outDir, 'brainsmash_statistics'); if ~exist(sDir, 'dir'), mkdir(sDir); end
for c = {'bandpower_9features_statistics.csv', 'firingrates_9features_statistics.csv', ...
         'connectivity_blocks_2features_statistics.csv', 'population_ratios_9features_statistics.csv'}
    copyfile(fullfile(bs, 'surrogate_results', c{1}), fullfile(sDir, c{1}));
    fprintf('copied data/derived/insights/brainsmash_statistics/%s\n', c{1});
end
% brain maps the statistics were computed from (all group level, 41 areas)
mDir = fullfile(outDir, 'brainsmash_maps'); if ~exist(mDir, 'dir'), mkdir(mDir); end
for c = {'band_power_maps.mat', 'connectivity_blocks.mat', 'firing_rate_mean_maps.mat', ...
         'firing_rate_std_maps.mat', 'metadata.mat', 'population_ratio_maps.mat'}
    copyfile(fullfile(bs, 'exported_data', c{1}), fullfile(mDir, c{1}));
    fprintf('copied data/derived/insights/brainsmash_maps/%s\n', c{1});
end
