% fig5_knockout_panels.m — data panels of Fig 5B and 5D (knockouts).
% For each of the six knockouts shown in the figure it writes, to results/knockout_panels/,
%   <name>_spectrum.svg  posterior EEG spectrum: optimized model (grey), knockout mean (brown) and
%                        min-max range over the 10 runs (shaded), each normalized as in the paper
%   <name>_fc.svg        BOLD FC: lower triangle = knockout, upper triangle = knockout - optimized
% These are the panels placed in figures_src/knockout/knockout_figure_final.svg (layout, panel
% titles and circuit diagrams drawn in Inkscape). tests/test_knockout_panels.py checks that the
% panels in that composition are the ones produced here.
% Plotting code as in Knock_out_2025/WBM_WC_8pop_AAL_ga_16param_fitEEGspectrum_BOLD_turn_off_custom.m
% (spectra) and Knock_out_2025/run_boldfc_split.m (BOLD FC) of the original analysis.
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
load(fullfile(MODEL_DIR, 'modelCfg.mat'), 'modelCfg');
D = load(fullfile(DERIVED_DIR, 'knockout', 'knockout.mat'));
C = load(fullfile(BASE_DIR, 'tools', 'colormaps', 'slanCM_102_64.mat'));   % = slanCM(102, 64), coolwarm
cmap = C.cmap;
outDir = fullfile(RESULT_DIR, 'knockout_panels');
if ~exist(outDir, 'dir'), mkdir(outDir); end
refSpectrumOcc_norm = D.refSpectrumOcc_norm;
BOLDfc_baseline = D.BOLDfc_baseline;
n = size(BOLDfc_baseline, 1);

for c = 1:numel(D.panel)
    P = D.panel(c);
    %% EEG spectrum
    powTmp = P.powerOcc;
    mean_spectra = mean(powTmp,2);
    min_spectra = min(powTmp,[],2);
    max_spectra = max(powTmp,[],2);
    norm_factor = max(mean_spectra);
    mean_spectra = mean_spectra / norm_factor;
    min_spectra = min_spectra / norm_factor;
    max_spectra = max_spectra / norm_factor;
    figure('Visible', 'off');
    subplot(2,1,1)
    plot(modelCfg.f, refSpectrumOcc_norm, 'LineWidth', 2, 'Color', [0.6 0.6 0.6], 'LineStyle', '-'); hold on;
    fill([modelCfg.f; flipud(modelCfg.f)], [min_spectra; flipud(max_spectra)], [0.8 0.5 0.3], ...
        'EdgeColor', 'none', 'FaceAlpha', 0.5); hold on;
    plot(modelCfg.f, mean_spectra, 'LineWidth', 3, 'Color', [0.6 0.3 0.1]);
    ylabel('Normalized Power (-)', 'FontSize', 11);
    xlabel('Frequency (Hz)', 'FontSize', 11);
    title('Simulated posterior EEG spectrum', 'FontSize', 12, 'FontUnits', 'points');
    xlim([.5 40]);
    set(gcf,'Position', [100 100 400 1000])
    print(fullfile(outDir, [P.name '_spectrum']), '-vector', '-dsvg');
    close all

    %% BOLD FC, split triangle
    % mean BOLD FC over the 10 knockout runs
    BOLDfc_ko = mean(P.SimBOLDFC, 3);
    save_split_svg(BOLDfc_ko, BOLDfc_baseline, cmap, n, fullfile(outDir, [P.name '_fc']));
    fprintf('%-18s colour limit +-%.4f\n', P.name, clim_of(BOLDfc_ko, BOLDfc_baseline, n));
end

function save_split_svg(BOLDfc_knockout, BOLDfc_baseline, cmap, n, outpath)
    BOLDfc_knockout(logical(eye(n))) = 0;
    BOLDfc_diff = BOLDfc_knockout - BOLDfc_baseline;
    VisMat = tril(BOLDfc_knockout, -1) + triu(BOLDfc_diff, 1);
    clim_val = max(abs(VisMat(:)));
    fig = figure('Position', [100 100 560 520], 'Visible', 'off');
    ax = axes();
    imagesc(VisMat, [-clim_val, clim_val]);
    colormap(ax, cmap);
    set(ax, 'XTick', [], 'YTick', []);
    xlabel('AAL regions', 'FontSize', 22);
    ylabel('AAL regions', 'FontSize', 22);
    cb = colorbar(ax, 'eastoutside');
    ylabel(cb, 'Pearson''s R  /  \DeltaPearson''s R (-)', 'FontSize', 18);
    axis square;
    print(fig, outpath, '-vector', '-dsvg');
    close(fig);
end

function v = clim_of(BOLDfc_knockout, BOLDfc_baseline, n)
    BOLDfc_knockout(logical(eye(n))) = 0;
    VisMat = tril(BOLDfc_knockout, -1) + triu(BOLDfc_knockout - BOLDfc_baseline, 1);
    v = max(abs(VisMat(:)));
end
