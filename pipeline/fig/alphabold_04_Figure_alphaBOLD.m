% Figure_alphaBOLD.m — Figure 4 of the paper (alpha-BOLD coupling).
%   (A) local alpha-BOLD coupling of the superior occipital gyrus (SOG) across the g^PV_ch and w^SI_FF sweeps:
%       median across runs + interquartile band, filled markers q < 0.05 (FDR), black vertical line = optimized
%       value, dashed = median across the 72 subjects, dotted = zero.
%   (B) histograms of single-run / single-subject coupling: empirical (72 subjects), optimized parameters (200
%       fresh-seed runs) and the most anticorrelated setting of each sweep.
% Input:  data/derived/alphabold/{grid,sweep}.mat, data/empirical/alphaBOLD_bp.mat,
%         results/numbers/sens_results_fresh.txt (run pipeline/fig/alphabold_01_sweep_stats.py first)
% Output: results/figures/Figure_alphaBOLD.png
clc; clear; close all;

%% Paths
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
abDir  = fullfile(DERIVED_DIR, 'alphabold');
SW = load(fullfile(abDir, 'sweep.mat'), 'run_k', 'run_sog');
if exist(fullfile(abDir, 'fig_runs.mat'), 'file'), FR = load(fullfile(abDir, 'fig_runs.mat')); else, FR = []; end

%% Constants
Q_THR   = 0.05;
SOG_IDX = 25;
selParams = {'gCHLocPV', 'FFSI'};
selLabels = {'g^{PV}_{ch}', 'w^{SI}_{FF}'};
% panel B settings: the most anticorrelated step (lowest median) of each sweep, chosen below

%% Sweep table and grid
T = readtable(fullfile(NUMBERS_DIR, 'sens_results_fresh.txt'), 'FileType', 'text', ...
    'Delimiter', ' ', 'MultipleDelimsAsOne', true, 'ReadVariableNames', true, ...
    'VariableNamingRule', 'preserve');
T.Properties.VariableNames = matlab.lang.makeValidName(T.Properties.VariableNames);
T.param = string(T.param);
G = load(fullfile(abDir, 'grid.mat'));
names  = cellfun(@char, G.names, 'UniformOutput', false);
winner = G.winner(:)';
pidx = G.param_idx(:);


%% Per-run SOG values for every step of the two selected parameters (IQR band)
sweep = struct();
for i = 1:numel(selParams)
    pI = find(strcmp(names, selParams{i}));
    ks = find(pidx == pI); ks = ks(:)';
    nS = numel(ks);
    x = nan(nS,1); med = nan(nS,1); q25 = nan(nS,1); q75 = nan(nS,1); isF = false(nS,1); kk = ks(:) - 1;
    for s = 1:nS
        k = ks(s) - 1;                           % grid rows are 1-based, files 0-based
        v = local_sog(SW, FR, k);
        if isempty(v), continue; end
        x(s) = G.value(ks(s)); med(s) = median(v); q25(s) = prctile(v,25); q75(s) = prctile(v,75);
        row = T(T.param == selParams{i} & abs(T.value - x(s)) <= 6e-4, :);
        if isempty(row), med(s) = NaN; continue; end       % step not in the table (too few stable runs)
        assert(height(row) == 1, 'no unique table row for %s = %g', selParams{i}, x(s));
        isF(s) = row.q_FDR(1) < Q_THR;
    end
    keep = ~isnan(med); x = x(keep); med = med(keep); q25 = q25(keep); q75 = q75(keep); isF = isF(keep); kk = kk(keep);
    [x, o] = sort(x); med = med(o); q25 = q25(o); q75 = q75(o); isF = isF(o);
    sweep(i).x = x; sweep(i).med = med; sweep(i).q25 = q25; sweep(i).q75 = q75; sweep(i).isF = isF;
    sweep(i).win = winner(pI);
    [~, iMin] = min(med); sweep(i).kMin = kk(iMin); sweep(i).xMin = x(iMin);
end

K85 = sweep(1).kMin; K607 = sweep(2).kMin;
lbl85 = sprintf('g^{PV}_{ch} = %.2f', sweep(1).xMin); lbl607 = sprintf('w^{SI}_{FF} = %.3f', sweep(2).xMin);
fprintf('panel B settings: k=%d (%s), k=%d (%s)\n', K85, lbl85, K607, lbl607);

%% Distributions (panel B)
S = load(fullfile(EMPIRICAL_DIR, 'alphaBOLD_bp.mat'), 'SOG_bp_subjects');
empSOG = S.SOG_bp_subjects;
EMP_MED = median(empSOG);
% optimized parameter set: the 200 fresh-seed runs of setup 0
sog0 = local_sog(SW, FR, 0);
sog85 = local_sog(SW, FR, K85);
sog607 = local_sog(SW, FR, K607);
fprintf('medians: emp %.4f (mean %.4f, n=%d) | optimum %.4f (n=%d) | s85 %.4f (n=%d) | s607 %.4f (n=%d)\n', ...
    EMP_MED, mean(empSOG), numel(empSOG), median(sog0), numel(sog0), median(sog85), numel(sog85), median(sog607), numel(sog607));

%% Figure
set(0, 'DefaultAxesFontName', 'Arial'); set(0, 'DefaultTextFontName', 'Arial');
FS = 8; FS_T = 10; FS_L = 12;
figW = 180/25.4; figH = 70/25.4;
fig = figure('Units', 'inches', 'Position', [0 0 figW figH], 'Color', 'w');
set(fig, 'PaperUnits', 'inches', 'PaperSize', [figW figH], 'PaperPosition', [0 0 figW figH]);

colCurve = [0 0.4470 0.7410];
colEmp   = [0.35 0.35 0.35];
colOpt   = [0.1 0.1 0.1];
col85    = [0.2 0.4 0.8];
col607   = [0.8500 0.3250 0.0980];

% panel A: two axes
yb = 0.17; hb = 0.66;
posA1 = [0.085 yb 0.215 hb]; posA2 = [0.335 yb 0.215 hb];
% panel B: four stacked axes
xB = 0.69; wB = 0.29; topB = yb + hb; botB = yb; gapB = 0.02;
hRow = (topB - botB - 3*gapB) / 4;

allLo = min([sweep(1).q25; sweep(2).q25; EMP_MED]); allHi = max([sweep(1).q75; sweep(2).q75; 0]);
yl = [allLo - 0.02, allHi + 0.02];

for i = 1:2
    if i == 1, ax = axes('Position', posA1); else, ax = axes('Position', posA2); end
    hold on
    sw = sweep(i);
    patch([sw.x; flipud(sw.x)], [sw.q25; flipud(sw.q75)], colCurve, 'FaceColor', colCurve, 'FaceAlpha', 0.18, 'EdgeColor', 'none');
    plot(sw.x, sw.med, 'Color', colCurve, 'LineWidth', 1.3);
    plot([sw.win sw.win], yl, 'k', 'LineWidth', 1.8);
    yline(0, ':k', 'LineWidth', 0.75, 'Alpha', 0.6);
    yline(EMP_MED, '--k', 'LineWidth', 1);
    hOpen = plot(sw.x(~sw.isF), sw.med(~sw.isF), 'o', 'MarkerSize', 3.8, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', colCurve, 'LineWidth', 0.9);
    hFill = plot(sw.x(sw.isF), sw.med(sw.isF), 'o', 'MarkerSize', 3.8, 'MarkerFaceColor', colCurve, ...
        'MarkerEdgeColor', colCurve);
    % optimum: median of the 200 fresh runs of setup 0, black, filled only if p < 0.05 (not in the FDR family)
    optFace = 'w'; if signrank(sog0, 0, 'tail', 'left') < Q_THR, optFace = 'k'; end
    plot(sw.win, median(sog0), 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', optFace, 'MarkerEdgeColor', 'k', 'LineWidth', 1.1);
    ylim(yl); xlim([min(sw.x) max(sw.x)]);
    set(ax, 'FontSize', FS); box off
    xlabel('Parameter value (-)', 'FontSize', FS);
    if i == 1
        ylabel({'Sup. occipital', 'alpha-BOLD correlation (-)'}, 'FontSize', FS);
    else
        set(ax, 'YTickLabel', []);
    end
    title(selLabels{i}, 'FontSize', FS_T, 'FontWeight', 'bold', 'Interpreter', 'tex');
end

%% Panel B: stacked histograms
groups = {empSOG, sog0, sog85, sog607};
cols   = {colEmp, colOpt, col85, col607};
labs   = {'Empirical', 'Optimized', lbl85, lbl607};
xlB = [-0.55 0.55];
edges = linspace(xlB(1), xlB(2), 45);
nG = numel(groups);
axB = gobjects(nG,1);
ymax = 0;
for g = 1:nG
    axB(g) = axes('Position', [xB, topB - g*hRow - (g-1)*gapB, wB, hRow]); hold on
    histogram(groups{g}, edges, 'Normalization', 'probability', 'FaceColor', cols{g}, ...
        'EdgeColor', 'none', 'FaceAlpha', 0.6);
    ymax = max(ymax, max(ylim));
end
for g = 1:nG
    axes(axB(g));
    ylim([0 ymax]); xlim(xlB);
    xline(0, ':k', 'LineWidth', 0.75, 'Alpha', 0.6);
    xline(EMP_MED, '--k', 'LineWidth', 1.3);
    if g > 1, xline(median(groups{g}), '-', 'Color', cols{g}*0.7, 'LineWidth', 1.3); end   % own median, darker histogram colour
    set(axB(g), 'FontSize', FS, 'YTick', [], 'YColor', 'none'); box off
    if g < nG, set(axB(g), 'XTickLabel', []); end
    if g == nG, xlabel('Sup. occipital alpha-BOLD correlation (-)', 'FontSize', FS); end
    text(0.98, 0.92, labs{g}, 'Units', 'normalized', 'FontSize', FS, 'Color', 'k', ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Interpreter', 'tex');
end

%% Panel letters
annotation('textbox', [0.002 0.90 0.04 0.09], 'String', 'A', 'FontSize', FS_L, 'FontWeight', 'bold', 'EdgeColor', 'none');
annotation('textbox', [xB-0.05 0.90 0.04 0.09], 'String', 'B', 'FontSize', FS_L, 'FontWeight', 'bold', 'EdgeColor', 'none');

%% Save
outFile = fullfile(FIGURES_DIR, 'Figure_alphaBOLD');
print(fig, outFile, '-r300', '-dpng');
fprintf('Saved %s.png\n', outFile);
close all

function v = local_sog(SW, FR, k)
% Local SOG coupling of the stable runs of setting k, in the order the runs were saved.
    if ~isempty(FR) && any(FR.k == k)
        v = FR.sog{FR.k == k}; v = v(:);
    else
        v = SW.run_sog(SW.run_k == k);
    end
end
