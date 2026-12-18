% Figure_supp_alphaBOLD_all.m — Supplementary Figure S2: alpha-BOLD coupling (superior occipital gyrus, SOG)
% across the one-at-a-time sweep for all 27 parameters, one panel each (4 x 7 grid).
%   x = parameter value, y = median across simulations, band = 5th-95th percentile across simulations,
%   filled markers q_FDR < 0.05, vertical black line = optimized value, dashed = empirical median across the
%   72 subjects (band-passed), dotted = zero. Settings at which the model diverged in every run are not drawn.
% Input:  results/numbers/sens_results_fresh.txt (pipeline/fig/alphabold_01_sweep_stats.py),
%         data/derived/alphabold/grid.mat, data/empirical/alphaBOLD_bp.mat
% Output: results/figures/Figure_supp_alphaBOLD_all.png
clc; clear; close all;

%% Paths
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
tabFile = fullfile(NUMBERS_DIR, 'sens_results_fresh.txt');

%% Constants
Q_THR    = 0.05;      % BH-FDR threshold for filled markers
Eb = load(fullfile(EMPIRICAL_DIR, 'alphaBOLD_bp.mat'), 'SOG_bp_subjects');
EMP_SOG  = median(Eb.SOG_bp_subjects);   % superior occipital (AAL 49), median across the 72 subjects, band-passed
fprintf('table %s, empirical SOG median %.4f\n', tabFile, EMP_SOG);
N_TOTAL  = 30;        % total number of sweep steps per parameter (grid.mat step_idx)
colCurve = [0 0.4470 0.7410]; % default MATLAB blue, same as Figure_alphaBOLD.m panel a

% Display-name map (math symbols, TeX notation) -- identical to
% Figure_sobol_manuscript.m / Figure_alphaBOLD.m
paramNameMap = containers.Map(...
    {'gLoc','gCHLocE','gCHLocPV','gCHLocSST','gNet','IntASlope','IntAOffset','DMat',...
     'tauE','tauPV','tauSST','tauVIP','sigma','gTh','gTh_CH',...
     'FFE','FFPV','FFSST','FFVIP','FFSI','FBE','FBPV','FBSST','FBVIP','FBSI',...
     'transSlope','transThresh'},...
    {'g_{loc}','g^{PYR}_{ch}','g^{PV}_{ch}','g^{SST}_{ch}','g_{net}','f_{sig}','o_{sig}','d',...
     '\tau_{PYR}','\tau_{PV}','\tau_{SST}','\tau_{VIP}','\sigma','g_{th}','g^{ch}_{th}',...
     'w^{PYR}_{FF}','w^{PV}_{FF}','w^{SST}_{FF}','w^{VIP}_{FF}','w^{SI}_{FF}',...
     'w^{PYR}_{FB}','w^{PV}_{FB}','w^{SST}_{FB}','w^{VIP}_{FB}','w^{SI}_{FB}',...
     'k','l'});

%% Load sensitivity table and optimized values
T = readtable(tabFile, 'FileType', 'text', ...
    'Delimiter', ' ', 'MultipleDelimsAsOne', true, 'ReadVariableNames', true, ...
    'VariableNamingRule', 'preserve');
T.Properties.VariableNames = matlab.lang.makeValidName(T.Properties.VariableNames);
T.param = string(T.param);

G = load(fullfile(DERIVED_DIR, 'alphabold', 'grid.mat'));
names  = cellfun(@char, G.names, 'UniformOutput', false);
winner = G.winner(:)';
paramOrder = names;   % panel order = grid.mat parameter order (27 parameters)
nParams = numel(paramOrder);

%% ===================== Figure setup (180 mm wide, Arial, >= 7 pt) =====================
set(0, 'DefaultAxesFontName', 'Arial'); set(0, 'DefaultTextFontName', 'Arial');
set(0, 'DefaultAxesFontSize', 7);       set(0, 'DefaultTextFontSize', 7);
FS = 7; FS_T = 8;

nRows = 4; nCols = 7;
figW_mm = 180; figH_mm = 130;   % flatter panels (2026-09-15)
figW = figW_mm/25.4; figH = figH_mm/25.4;
fig = figure('Units', 'inches', 'Position', [0 0 figW figH], 'Color', 'w');
set(fig, 'PaperUnits', 'inches', 'PaperSize', [figW figH], 'PaperPosition', [0 0 figW figH]);

t = tiledlayout(fig, nRows, nCols, 'TileSpacing', 'compact', 'Padding', 'compact');

for p = 1:nParams
    pName = paramOrder{p};
    rows = T(T.param == pName, :);
    rows = sortrows(rows, 'value');
    nAnalysed = height(rows);
    if nAnalysed == 0
        nexttile(t); axis off; %#ok<*NASGU>
        continue
    end

    x  = rows.value; y = rows.SOG_median; lo = rows.p5; hi = rows.p95;
    isF = rows.q_FDR < Q_THR;
    pI = find(strcmp(names, pName), 1);

    ax = nexttile(t);
    hold(ax, 'on');

    % shaded 5th-95th percentile band across simulations
    fill(ax, [x; flipud(x)], [lo; flipud(hi)], colCurve, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    % median curve
    plot(ax, x, y, 'Color', colCurve, 'LineWidth', 1.25);

    yl = [min([lo; EMP_SOG; 0]) - 0.015, max([hi; 0]) + 0.015];

    % vertical line at the optimized (fitted) value
    if ~isempty(pI)
        plot(ax, [winner(pI) winner(pI)], yl, 'k', 'LineWidth', 1.5);
    end

    % zero line (dotted)
    yline(ax, 0, ':k', 'LineWidth', 0.6, 'Alpha', 0.6);
    % empirical SOG value (dashed)
    yline(ax, EMP_SOG, '--k', 'LineWidth', 0.85);

    % markers: filled where q_FDR < Q_THR, open otherwise
    hOpen = plot(ax, x(~isF), y(~isF), 'o', 'MarkerSize', 3, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', colCurve, 'LineWidth', 0.75);
    hFill = plot(ax, x(isF), y(isF), 'o', 'MarkerSize', 3, 'MarkerFaceColor', colCurve, ...
        'MarkerEdgeColor', colCurve);

    % x-range spans the analysed settings; extended to include the
    % optimized value when it falls just outside the analysed range
    % (a few parameters diverge before reaching the optimum), so the
    % vertical line is always visible.
    if ~isempty(pI)
        xr = [min([x; winner(pI)]), max([x; winner(pI)])];
    else
        xr = [min(x) max(x)];
    end
    ylim(ax, yl); xlim(ax, xr);

    title(ax, paramNameMap(pName), 'FontSize', FS_T, 'FontWeight', 'bold', 'Interpreter', 'tex');
    box(ax, 'off');
    ax.FontSize = FS;

    % axis labels only on the bottom-left panel of the grid, to save space
    [rIdx, cIdx] = ind2sub([nCols, nRows], p); %#ok<ASGLU>
    if p == (nRows-1)*nCols + 1
        xlabel(ax, 'Parameter value (-)', 'FontSize', FS);
        ylabel(ax, {'Sup. occipital', 'alpha-BOLD R (-)'}, 'FontSize', FS);
    end
end

%% Save
outFile = fullfile(FIGURES_DIR, 'Figure_supp_alphaBOLD_all');
print(fig, outFile, '-r300', '-dpng');
fprintf('Saved %s.png\n', outFile);
close all
