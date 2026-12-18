% Figure_insights.m — Supplementary Figures S3-S5 (model insights).
%   Figure_insights_EEGBands_stat.png simulated EEG band topographies and their correlations (S3)
%   Figure_insights_FR_stat.png       firing-rate STD maps and their correlations (S4)
%   Figure_insights_other_stat.png    local microcircuit FC and PV/SST ratio map (S5)
% Inputs: data/derived/insights/insights_means.mat (averages over the 200 simulations at the optimized
% parameters, from pipeline/reduce/r60_insights.m), the BrainSMASH statistics in
% data/derived/insights/brainsmash_statistics/ and data/model/modelCfg.mat. Needs BrainNet Viewer.
% The plotting code is the code that produced the paper figures; only paths and data loading differ.
clc;clear;close;
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))

%%
load(fullfile(MODEL_DIR,'modelCfg.mat'),'modelCfg')

AALPicks = [1:70 79:90];
AALPicks = AALPicks(1:2:end);
load(fullfile(ATLAS_DIR,'aalCentroids.mat'))
aalCentroids = aalCentroids(1:90,:);
aalCentroidsPicks = aalCentroids(AALPicks,:);

load(fullfile(ATLAS_DIR,'AAL2Yeo7_mapping.mat'), 'aal2yeo_mapping');
yeo7_indices_picked = aal2yeo_mapping.yeo7_index(AALPicks);
yeo7_labels_picked = aal2yeo_mapping.yeo7_label(AALPicks);

% slanCM colormaps stored as RGB arrays (tools/colormaps)
slanCM = @(k,n) getfield(load(fullfile(BASE_DIR,'tools','colormaps',sprintf('slanCM_%d_%d.mat',k,n))),'cmap');
tmpDir = tempname; mkdir(tmpDir);   % BrainNet Viewer node and option files are written here
bnOpt = fullfile(BASE_DIR,'tools','brainnet','negposOpt_orig.mat');

bnPath = BRAINNET_DIR;
addpath(bnPath);

% Load BrainSmash statistics
brainsmashPath = fullfile(DERIVED_DIR,'insights','brainsmash_statistics');
bandpowerStats = readtable([brainsmashPath filesep 'bandpower_9features_statistics.csv']);
firingrateStats = readtable([brainsmashPath filesep 'firingrates_9features_statistics.csv']);
connectivityStats = readtable([brainsmashPath filesep 'connectivity_blocks_2features_statistics.csv']);
ratioStats = readtable([brainsmashPath filesep 'population_ratios_9features_statistics.csv']);

% Convert boolean columns from cell/string to logical
convertToLogical = @(x) (islogical(x) && x) || (isnumeric(x) && x ~= 0) || (ischar(x) && (strcmpi(x, 'true') || strcmp(x, '1'))) || (isstring(x) && (strcmpi(x, 'true') || strcmp(x, '1')));
if iscell(bandpowerStats.sig_FDR)
    bandpowerStats.sig_FDR = cellfun(convertToLogical, bandpowerStats.sig_FDR);
    bandpowerStats.sig_uncorr = cellfun(convertToLogical, bandpowerStats.sig_uncorr);
end
if iscell(firingrateStats.sig_FDR)
    firingrateStats.sig_FDR = cellfun(convertToLogical, firingrateStats.sig_FDR);
    firingrateStats.sig_uncorr = cellfun(convertToLogical, firingrateStats.sig_uncorr);
end
if iscell(connectivityStats.sig_FDR)
    connectivityStats.sig_FDR = cellfun(convertToLogical, connectivityStats.sig_FDR);
    connectivityStats.sig_uncorr = cellfun(convertToLogical, connectivityStats.sig_uncorr);
end
if iscell(ratioStats.sig_FDR)
    ratioStats.sig_FDR = cellfun(convertToLogical, ratioStats.sig_FDR);
    ratioStats.sig_uncorr = cellfun(convertToLogical, ratioStats.sig_uncorr);
end

% Load model insight variables, averaged over the 200 runs (RatesMeanAll, RatesSTDAll 41 x 8, RatesAllCorr
% 328 x 328, EEGpower_mean 77 x 41 on modelCfg.f), see pipeline/reduce/r60_insights.m
load(fullfile(DERIVED_DIR,'insights','insights_means.mat'));

%% Compute per-area averages used below (41 x 8 expected)
if exist('RatesMeanAll','var')
    RatesMean_avg = mean(RatesMeanAll, 3);
end
if exist('RatesSTDAll','var')
    RatesSTD_avg = mean(RatesSTDAll, 3);
end

% T1/T2 proxy and Node strength
if isfield(modelCfg,'CHProxy')
    T1T2 = modelCfg.CHProxy(:);
else
    T1T2 = [];
end
node_degree = mean(modelCfg.SC,2);

% Population labels and plotting margins
popLabels = {'PYR sup','PV sup','SST sup','VIP sup','PYR inf','PV inf','SST inf','VIP inf'};
margins = [0.01, 0.01];  % Very tight margins for compact layout

% Define tight subplot and span helpers (same semantics as in methods_figure.m)
subplot_tight = @(m,n,p,margins) subplot('Position', ...
    [(mod(p-1,n))/n + margins(1)/n, ...
     (m-1-floor((p-1)/n))/m + margins(2)/m, ...
     (1-2*margins(1))/n, ...
     (1-2*margins(2))/m]);

subplot_span = @(m,n,pos_array,margins) subplot('Position', ...
    [(min(mod(pos_array-1,n)))/n + margins(1)/n, ...
     (m-1-max(floor((pos_array-1)/n)))/m + margins(2)/m, ...
     ((max(mod(pos_array-1,n)) - min(mod(pos_array-1,n)) + 1) * (1-2*margins(1)))/n, ...
     ((max(floor((pos_array-1)/n)) - min(floor((pos_array-1)/n)) + 1) * (1-2*margins(2)))/m]);

% Initialize color limit trackers
clim_min = inf; clim_max = -inf; ax_first = [];


%% Close all figures
close all
figure('Position', [0, 0, 1400, 1600]);

% Positions in 3x3 grid - 8 brain plots + merged imagesc
% Row 1 (positions 1-3): Sup PYR, PV, SST
% Row 2 (positions 4-6): Sup VIP, Inf PYR, PV
% Row 3 (positions 7-9): Inf SST, VIP, imagesc

% Build data list for 8 population STDs only
cmap_STD = slanCM(20,64);
dataList = cell(8,1);
titleList = cell(8,1);

% All 8 populations STD
for p = 1:8
    dataList{p} = RatesSTD_avg(:,p);
    titleList{p} = popLabels{p};
end

% Plot 8 brains in a 3x3 grid (position 9 will be the imagesc)
fig7_margins = [0.07, 0.11];  % visible column gap, tighter row gap
for j = 1:8
    ax = subplot_tight(3,3,j,fig7_margins);

    if j == 1
        pA = get(ax, 'Position');
        % move left and slightly up, clamp to figure bounds
        xA = max(0, pA(1) - 0.01);
        yA = min(1 - 0.04, pA(2) + pA(4) - 0.01);
        annotation('textbox', [xA, yA, 0.04, 0.04], 'String', 'A', 'Units', 'normalized', ...
            'LineStyle', 'none', 'FontWeight', 'bold', 'FontSize', 28, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
    end
    data = dataList{j};
    node_all = readtable([bnPath filesep 'Data/ExampleFiles/AAL90/Node_AAL90.node'],'FileType','text');
    dataVis = node_all{[1:70 79:90],1:end-1};
    dataVis = dataVis(1:2:end,:);
    dataVis(:,4) = data;
    mn_d = min(abs(data(:))); mx_d = max(abs(data(:)));
    if mx_d > mn_d
        dataVis(:,5) = 200 + (abs(data) - mn_d) ./ (mx_d - mn_d) * 200;
    else
        dataVis(:,5) = ones(size(data)) * 300;
    end
    nodeFile = fullfile(tmpDir,sprintf('dataVis_STD_%d.node',j));
    writematrix(dataVis,nodeFile,'Delimiter','tab','FileType','text');
    EC = load(bnOpt); EC = EC.EC;
    EC.lot.view = 1; EC.lot.view_direction = 1; EC.lot.view_az = -90; EC.lot.view_el = 0;
    EC.nod.size = 1; EC.nod.size_size = 4; EC.nod.size_ratio = 2;
    EC.nod.CM = cmap_STD; EC.nod.CMt = cmap_STD;
    save(fullfile(tmpDir,'temp_STD_config.mat'),'EC');
    brain_fig = plot_brain_to_subplot(ax, [bnPath filesep 'Data/SurfTemplate/BrainMesh_ICBM152Left.nv'], nodeFile, fullfile(tmpDir,'temp_STD_config.mat'), '');
    if ishandle(brain_fig), close(brain_fig); end
    title(ax, titleList{j}, 'FontSize', 22);
    colormap(ax, cmap_STD);
    clim_min = min(clim_min, min(data(:)));
    clim_max = max(clim_max, max(data(:)));
    if isempty(ax_first)
        ax_first = ax;
    end
    % Shrink axes slightly — 10% smaller to leave room for colorbar
    ax_pos = get(ax, 'Position');
    set(ax, 'Position', [ax_pos(1), ax_pos(2)+0.02, ax_pos(3)*0.92, ax_pos(4)*0.80]);
    drawnow;
    % per-axis colorbar - moved down so it doesn't overlap with brain
    caxis(ax, [min(data(:)), max(data(:))]);
    cb = colorbar(ax, 'Location', 'southoutside');
    cb_pos = get(cb, 'Position');
    set(cb, 'Position', [cb_pos(1)+0.050, cb_pos(2)-0.04, cb_pos(3)*0.65, cb_pos(4)*1.0]);
    cb.FontSize = 14;

    % Add colorbar label for the last brain
    if j == 8
        cb.Label.String = 'STD (-)';
        cb.Label.FontSize = 14;
        cb.Label.FontWeight = 'bold';
    end

end

% --- Build correlation matrix from brainsmash firingrate statistics (9 rows × 16 cols - transposed for wide layout)
% Create 9×16 matrix: 9 features (T1/T2, Degree, 7 networks) vs 8 populations × 2 measures (STD, Mean)

% Feature names in order they appear in the CSV
featureNames = {'T1/T2', 'Degree', 'Vis', 'SomMot', 'DorsAttn', 'SalVentAttn', 'Limbic', 'Control', 'Default'};
featureNamesDisplay = featureNames; featureNamesDisplay{1} = 'T1w/T2w'; featureNamesDisplay{2} = 'Node strength';
nFeatures = length(featureNames);

% Build column labels: 8 pops × 2 measures
colLabels = cell(16,1);
for p = 1:8
    colLabels{p} = [popLabels{p} ' STD'];
    colLabels{p+8} = [popLabels{p} ' Mean'];
end

% Initialize matrices (transposed: rows=features, cols=measures)
corrMatrixFR = nan(nFeatures, 16);
sigFDR_FR = false(nFeatures, 16);
sigUncorr_FR = false(nFeatures, 16);

% Fill correlation matrix from firingrateStats (transposed: rows=features, cols=measures)
for p = 1:8
    popName = strrep(popLabels{p}, ' ', '_');
    for f = 1:nFeatures
        % STD column (p)
        mask = strcmp(firingrateStats.population, popName) & ...
               strcmp(firingrateStats.measure, 'STD') & ...
               strcmp(firingrateStats.feature, featureNames{f});
        if any(mask)
            corrMatrixFR(f, p) = firingrateStats.r(mask);
            sigFDR_FR(f, p) = firingrateStats.sig_FDR(mask);
            sigUncorr_FR(f, p) = firingrateStats.sig_uncorr(mask);
        end
        
        % Mean column (p+8)
        mask = strcmp(firingrateStats.population, popName) & ...
               strcmp(firingrateStats.measure, 'Mean') & ...
               strcmp(firingrateStats.feature, featureNames{f});
        if any(mask)
            corrMatrixFR(f, p+8) = firingrateStats.r(mask);
            sigFDR_FR(f, p+8) = firingrateStats.sig_FDR(mask);
            sigUncorr_FR(f, p+8) = firingrateStats.sig_uncorr(mask);
        end
    end
end

% Create imagesc in position 9 (row 3, col 3 in a 3x3 grid)
axMerged = subplot_tight(3,3,9,fig7_margins);
imagesc(corrMatrixFR);
colormap(axMerged, slanCM(102,64));

% Add significance markers: filled square = FDR, empty square = uncorr p<0.05
hold(axMerged, 'on');
for ii = 1:nFeatures  % rows = features
    for jj = 1:16  % cols = measures
        if sigFDR_FR(ii,jj)
            % Filled square for FDR significant
            plot(axMerged, jj, ii, 's', 'MarkerSize', 9, ...
                'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'k', 'LineWidth', 1.5);
        elseif sigUncorr_FR(ii,jj)
            % Empty square for uncorrected p<0.05
            plot(axMerged, jj, ii, 's', 'MarkerSize', 9, ...
                'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'none', 'LineWidth', 1.5);
        end
    end
end
hold(axMerged, 'off');

% Axes labels
xticks(1:16);
xticklabels(colLabels);
xtickangle(45);

yticks(1:nFeatures);
yticklabels(featureNamesDisplay);

caxis([-1,1]);

% Colorbar
cbMerged = colorbar(axMerged, 'Location', 'eastoutside');
cbMerged.Label.String = "Spearman's R (-)";
cbMerged.Label.FontSize = 18;
cbMerged.FontSize = 16;

% Make pixels square
axis(axMerged, 'image');

% Move imagesc up and set font for ticks
set(axMerged, 'FontSize', 15);
pos_merged = get(axMerged, 'Position');
new_merged_pos = [pos_merged(1)+0.05, pos_merged(2)+0.03, pos_merged(3)*0.72, pos_merged(4)*0.82];
set(axMerged, 'Position', new_merged_pos);

% (xlabel removed — x-tick labels are self-explanatory)

% Add panel letter B
try
    if exist('axMerged','var') && ishandle(axMerged)
        pB = get(axMerged, 'Position');
        xB = max(0, pB(1) - 0.03);
        yB = pB(2) + pB(4) - 0.02;
        annotation('textbox', [xB, yB, 0.04, 0.04], 'String', 'B', 'Units', 'normalized', ...
            'LineStyle', 'none', 'FontWeight', 'bold', 'FontSize', 28, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
    end
catch
end

print(gcf, fullfile(FIGURES_DIR, 'Figure_insights_FR_stat.png'), '-dpng', '-r300');


%% Figure 2 - EEG power dependence on T1/T2 and Node strength and networks

close all
bandPower = EEGpower_mean; % relevant freqs (rows 1003:1079 of the 2000-bin spectrum), averaged over runs
% Now compute power in delta, theta, alpha, beta, gamma bands - in modelCfg.f you have actual frequencies from first dimension of bandPower

freqs = modelCfg.f; % frequency vector
bands = struct( ...
    'delta', [1 4], ...
    'theta', [4 8], ...
    'alpha', [8 12], ...
    'beta',  [12 30], ...
    'gamma', [30 40] ...
);

bandNames = fieldnames(bands);
nBands = numel(bandNames);
nAreas = size(bandPower,2);

bandPowerMat = zeros(nAreas, nBands);

for b = 1:nBands
    bandRange = bands.(bandNames{b});
    idx = find(freqs >= bandRange(1) & freqs <= bandRange(2));
    bandPowerMat(:,b) = sum(bandPower(idx,:),1)./sum(bandPower(:,:),1);
end

% Visualize band powers as brain maps and compute correlations with T1/T2, degree and Yeo7 networks
% Use a 2x3 layout: Row 1 = Delta, Theta, Alpha (positions 1,2,3), Row 2 = Beta, Gamma, imagesc (positions 4,5,6)
nPlots = size(bandPowerMat,2); % should be 5
band_brain_positions = [1, 2, 3, 4, 5]; % Delta(1), Theta(2), Alpha(3), Beta(4), Gamma(5)

figure('Position', [0, 0, 1600, 900]);
cmap_band = slanCM(20,64);
fig6_margins = [0.01, 0.12];  % minimal column gap, bigger bottom margin
for j = 1:nPlots
    % Map each band to its position: delta(1), theta(2), alpha(3), beta(4), gamma(5)
    ax = subplot_tight(2,3,band_brain_positions(j),fig6_margins);
    if j == 1
        ax_first_band = ax; % store first band axis for annotation A
    end
    data = bandPowerMat(:, j);
    node_all = readtable([bnPath filesep 'Data/ExampleFiles/AAL90/Node_AAL90.node'],'FileType','text');
    dataVis = node_all{[1:70 79:90],1:end-1};
    dataVis = dataVis(1:2:end,:);
    dataVis(:,4) = data;
    % normalize sizes to ~200-400 for visibility
    mn = min(data(:)); mx = max(data(:));
    if mx > mn
        sizes = 200 + (abs(data) - mn) ./ (mx - mn) * 200;
    else
        sizes = ones(size(data)) * 300;
    end
    dataVis(:,5) = sizes;
    nodeFile = fullfile(tmpDir,sprintf('dataVis_band_%d.node', j));
    writematrix(dataVis,nodeFile,'Delimiter','tab','FileType','text');
    EC = load(bnOpt); EC = EC.EC;
    EC.lot.view = 1; EC.lot.view_direction = 1; EC.lot.view_az = -90; EC.lot.view_el = 0;
    EC.nod.size = 1; EC.nod.size_size = 4; EC.nod.size_ratio = 2;
    EC.nod.CM = cmap_band; EC.nod.CMt = cmap_band;
    save(fullfile(tmpDir,'temp_band_config.mat'),'EC');
    brain_fig = plot_brain_to_subplot(ax, [bnPath filesep 'Data/SurfTemplate/BrainMesh_ICBM152Left.nv'], nodeFile, fullfile(tmpDir,'temp_band_config.mat'), '');
    if ishandle(brain_fig), close(brain_fig); end
    title(ax, bandNames{j}, 'FontSize', 24);
    colormap(ax, cmap_band);
    % Make brains fill subplot cell — further reduced size
    ax_pos = get(ax, 'Position');
    set(ax, 'Position', [ax_pos(1), ax_pos(2)+0.02, ax_pos(3)*0.90, ax_pos(4)*0.90]);
    drawnow;
    % per-axis colorbar - southoutside
    caxis(ax, [min(data(:)), max(data(:))]);
    cb = colorbar(ax, 'Location', 'southoutside');
    cb_pos = get(cb, 'Position');
    set(cb, 'Position', [cb_pos(1)+0.040, cb_pos(2)-0.05, cb_pos(3)*0.7, cb_pos(4)*0.9]);
    cb.FontSize = 11;  % bigger tick labels

    if j == 5
        % Colorbar title as label property to keep it within figure bounds
        cb.Label.String = 'Relative power (-)';
        cb.Label.FontSize = 13;
        cb.Label.FontWeight = 'bold';
    end
end

% --- Build correlation matrix from brainsmash bandpower statistics (5 rows × 9 cols - transposed for wide layout)
% Map band names to standard order
bandNamesMap = containers.Map({'delta', 'theta', 'alpha', 'beta', 'gamma'}, 1:5);

% Initialize matrices (5 rows: bands; 9 cols: T1/T2, Degree, + 7 networks)
corrMatrixBands = nan(5, 9);
sigFDR_Bands = false(5, 9);
sigUncorr_Bands = false(5, 9);

% Feature labels matching brainsmash output
bandFeatureNames = {'T1/T2', 'Degree', 'Vis', 'SomMot', 'DorsAttn', 'SalVentAttn', 'Limbic', 'Control', 'Default'};
bandFeatureNamesDisplay = bandFeatureNames; bandFeatureNamesDisplay{1} = 'T1w/T2w'; bandFeatureNamesDisplay{2} = 'Node strength';

% Fill from bandpowerStats (transposed: rows=bands, cols=features)
for b = 1:5
    bandName = bandNames{b};
    for f = 1:9
        mask = strcmp(bandpowerStats.band, bandName) & ...
               strcmp(bandpowerStats.feature, bandFeatureNames{f});
        if any(mask)
            corrMatrixBands(b, f) = bandpowerStats.r(mask);
            sigFDR_Bands(b, f) = bandpowerStats.sig_FDR(mask);
            sigUncorr_Bands(b, f) = bandpowerStats.sig_uncorr(mask);
        end
    end
end

% Create merged imagesc in position 6 (bottom right) of 2x3 layout
axMerged = subplot_tight(2,3,6,fig6_margins);
imagesc(corrMatrixBands);
colormap(axMerged, slanCM(102,64));

% Add significance markers: filled square = FDR, empty square = uncorr p<0.05
hold(axMerged, 'on');
for ii = 1:5  % rows = bands
    for jj = 1:9  % cols = features
        if sigFDR_Bands(ii, jj)
            % Filled square for FDR significant
            plot(axMerged, jj, ii, 's', 'MarkerSize', 10, ...
                'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'k', 'LineWidth', 1.5);
        elseif sigUncorr_Bands(ii, jj)
            % Empty square for uncorrected p<0.05
            plot(axMerged, jj, ii, 's', 'MarkerSize', 10, ...
                'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'none', 'LineWidth', 1.5);
        end
    end
end
hold(axMerged, 'off');

% Set x-axis (9 features: T1/T2, Node strength, + 7 networks)
xticks(1:9);
xticklabels(bandFeatureNamesDisplay);
xtickangle(45);

% Set y-axis (bands)
yticks(1:5);
yticklabels(bandNames);

caxis([-1,1]);
cbMerged = colorbar(axMerged, 'Location', 'eastoutside');
cbMerged.Label.String = "Spearman's R (-)";
cbMerged.Label.FontSize = 16;
cbMerged.FontSize = 16;
set(axMerged, 'FontSize', 16);
axis(axMerged, 'image');

% Adjust position for better layout — expand B to fill more of its subplot
try
    pos_merged = get(axMerged, 'Position');
    new_merged_pos = [pos_merged(1)+0.02, pos_merged(2)+pos_merged(4)*0.02, pos_merged(3)*0.68, pos_merged(4)*0.92];
    set(axMerged, 'Position', new_merged_pos);
catch
    % ignore if positions unavailable
end

% Add panel letters A/B for band figure
try
    if exist('ax_first_band','var') && ishandle(ax_first_band)
        pA = get(ax_first_band, 'Position');
        xA = max(0, pA(1) - 0.01); yA = min(1 - 0.02, pA(2) + pA(4) + 0.05);
        annotation('textbox', [xA, yA, 0.03, 0.03], 'String', 'A', 'Units', 'normalized', ...
            'LineStyle', 'none', 'FontWeight', 'bold', 'FontSize', 28, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
    end
    if exist('axMerged','var') && ishandle(axMerged)
        pB = get(axMerged, 'Position');
        xB = max(0, pB(1) - 0.01);
        yB = pB(2) + pB(4) - 0.01;
        annotation('textbox', [xB, yB, 0.035, 0.035], 'String', 'B', 'Units', 'normalized', ...
            'LineStyle', 'none', 'FontWeight', 'bold', 'FontSize', 28, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
    end
catch
    % ignore annotation errors in non-interactive environments
end

%% Save band figure
print(gcf, fullfile(FIGURES_DIR, 'Figure_insights_EEGBands_stat.png'), '-dpng', '-r300');
close all



%% Figure 3 - 8x8 local connectivity correlation with T1/T2 and Node strength, PV/SOM and SUP/INF corr with T1/T2 and Node strength
% Spectral peak T1/T2 and Node strength correlations and Yeo7 networks
% Figure 3: compute correlations of 8x8 local connectivity blocks with T1/T2 (lower triangle)
% and with Node strength (upper triangle) and visualise them in a single matrix.
close all
% Parameters
corrType = 'Spearman'; % 'Spearman' or 'Pearson'
thr = 0.0; % threshold for visibility (abs <= thr -> transparent)

if ~exist('RatesAllCorr','var')
    warning('RatesAllCorr not found in workspace — skipping Figure 3.');
else
    % Step 1: average over 3rd dimension
    RatesAvg = mean(RatesAllCorr, 3);  % expected 328 x 328

    % Step 2 & 3: extract 8x8 diagonal blocks across 41 parcels
    blockSize = 8;
    nBlocks = size(RatesAvg,1) / blockSize;
    Blocks = zeros(blockSize, blockSize, nBlocks);
    for k = 1:nBlocks
        rowIdx = (k-1)*blockSize + (1:blockSize);
        Blocks(:,:,k) = RatesAvg(rowIdx, rowIdx);
    end

    % Ensure proxies exist
    if ~exist('T1T2','var') || isempty(T1T2)
        if isfield(modelCfg,'CHProxy')
            T1T2 = modelCfg.CHProxy(:);
        else
            error('T1T2 proxy not found');
        end
    end
    if ~exist('node_degree','var') || isempty(node_degree)
        if isfield(modelCfg,'SC')
            node_degree = mean(modelCfg.SC,2);
        else
            error('node_degree not found');
        end
    end

    % Compute correlation matrices (8x8)
    corrT1 = nan(blockSize, blockSize);
    corrDeg = nan(blockSize, blockSize);
    for i = 1:blockSize
        for j = 1:blockSize
            vec = squeeze(Blocks(i,j,:));
            % correlation with T1/T2
            if std(vec,'omitnan')==0
                corrT1(i,j) = NaN;
            else
                corrT1(i,j) = corr(vec, T1T2, 'Type', corrType, 'Rows', 'complete');
            end
            % correlation with degree
            if std(vec,'omitnan')==0
                corrDeg(i,j) = NaN;
            else
                corrDeg(i,j) = corr(vec, node_degree, 'Type', corrType, 'Rows', 'complete');
            end
        end
    end

    % Build visualization matrix: lower triangle = corr with T1/T2, upper = corr with Node strength
    VisMat = nan(blockSize);
    ltMask = tril(true(blockSize),-1);
    utMask = triu(true(blockSize),1);
    VisMat(ltMask) = corrT1(ltMask);
    VisMat(utMask) = corrDeg(utMask);
    % diagonal remains NaN

    % Compute tertile averages (bottom 33%, middle 33%, top 33%)
    proxy = T1T2;
    [sortedProxy, sortIdx] = sort(proxy);
    nRegions = length(proxy);
    tertileSize = floor(nRegions / 3);
    
    % Bottom tertile (low hierarchy - first 33%)
    idxLowTertile = sortIdx(1:tertileSize);
    BlockLowTertile = mean(Blocks(:,:,idxLowTertile), 3);
    BlockLowTertile(eye(blockSize)==1) = 0;
    
    % Middle tertile (mid hierarchy - middle 33%)
    idxMidTertile = sortIdx(tertileSize+1:2*tertileSize);
    BlockMidTertile = mean(Blocks(:,:,idxMidTertile), 3);
    BlockMidTertile(eye(blockSize)==1) = 0;
    
    % Top tertile (high hierarchy - top 33%)
    idxHighTertile = sortIdx(2*tertileSize+1:end);
    BlockHighTertile = mean(Blocks(:,:,idxHighTertile), 3);
    BlockHighTertile(eye(blockSize)==1) = 0;

    % Determine global color limits across all panels (tertile averages only)
    allVals = [BlockLowTertile(:); BlockMidTertile(:); BlockHighTertile(:); VisMat(:)];
    maxabs = max(abs(allVals), [], 'omitnan');
    if isempty(maxabs) || isnan(maxabs) || maxabs==0
        maxabs = 1;
    end
    clim = [-maxabs maxabs];

    % Create 3x4 subplot layout: 
    % Row A = 8x8 matrices (3 tertile averages + composite)
    % Row B = PV/SOM analysis (both, superficial, deep + scatter plot)
    % Row C = Other metrics (peak freq, sup/inf, exc/inh + expanded correlation matrix)
    fig = figure('Position',[80 80 1800 950]);
    cmap = slanCM(102,64);

    % ========== ROW A: Connectivity matrices (positions 1-4) ==========
    ax1 = subplot_tight(2,3,1,[0.01,0.13]);
    h1 = imagesc(BlockLowTertile);
    set(h1, 'AlphaData', ~eye(blockSize));
    colormap(ax1, cmap); caxis(clim); colorbar;
    title('Low third average', 'FontSize', 12);
    set(ax1,'XTick',1:blockSize,'YTick',1:blockSize,'XTickLabel',popLabels,'YTickLabel',popLabels,'FontSize',12);
    xtickangle(45);
    axis(ax1, 'square');

    ax2 = subplot_tight(2,3,2,[0.01,0.13]);
    h2 = imagesc(BlockMidTertile);
    set(h2, 'AlphaData', ~eye(blockSize));
    colormap(ax2, cmap); caxis(clim); colorbar;
    title('Mid third average', 'FontSize', 12);
    set(ax2,'XTick',1:blockSize,'YTick',1:blockSize,'XTickLabel',popLabels,'YTickLabel',popLabels,'FontSize',12);
    xtickangle(45);
    axis(ax2, 'square');

    ax3 = subplot_tight(2,3,3,[0.01,0.13]);
    h3 = imagesc(BlockHighTertile);
    set(h3, 'AlphaData', ~eye(blockSize));
    colormap(ax3, cmap); caxis(clim); cb3 = colorbar;
    cb3.Label.String = "Spearman's R (-)"; cb3.Label.FontSize = 20;
    title('High third average', 'FontSize', 12);
    set(ax3,'XTick',1:blockSize,'YTick',1:blockSize,'XTickLabel',popLabels,'YTickLabel',popLabels,'FontSize',12);
    xtickangle(45);
    axis(ax3, 'square');

    ax4 = subplot_tight(2,3,6,[0.01,0.13]);
    h4 = imagesc(VisMat);
    set(h4, 'AlphaData', double(~eye(blockSize)));
    colormap(ax4, cmap); caxis(clim); colorbar;
    hold(ax4, 'on');  % Enable hold IMMEDIATELY after imagesc
    
    % Add significance markers from brainsmash connectivity statistics
    % Build a lookup for sig markers (8x8 matrix for each feature)
    sigFDR_T1T2 = false(8,8);
    sigFDR_Degree = false(8,8);
    sigUncorr_T1T2 = false(8,8);
    sigUncorr_Degree = false(8,8);
    
    % Population name mapping
    popNamesMap = strrep(popLabels, ' ', '_');
    
    % Debug: check what features are in connectivityStats
    fprintf('Available features in connectivityStats: %s\n', strjoin(unique(connectivityStats.feature), ', '));
    fprintf('Sample connection names: %s\n', strjoin(connectivityStats.connection(1:min(5,height(connectivityStats))), ', '));
    
    % Debug: show actual T1/T2 entries
    t1t2_entries = connectivityStats(contains(connectivityStats.feature, 'T1', 'IgnoreCase', true), :);
    fprintf('Found %d entries with T1 in feature name\n', height(t1t2_entries));
    if height(t1t2_entries) > 0
        fprintf('First few T1/T2 feature values: %s\n', strjoin(unique(t1t2_entries.feature(1:min(5,height(t1t2_entries)))), ', '));
    end
    
    for ii = 1:8
        for jj = 1:8
            if ii ~= jj
                % Find corresponding entry in connectivityStats
                connName = [popNamesMap{ii} '_' popNamesMap{jj}];
                
                % Check T1/T2
                maskT1 = strcmp(connectivityStats.connection, connName) & ...
                        strcmp(connectivityStats.feature, 'T1/T2');
                if any(maskT1)
                    sigFDR_T1T2(ii,jj) = connectivityStats.sig_FDR(maskT1);
                    sigUncorr_T1T2(ii,jj) = connectivityStats.sig_uncorr(maskT1);
                end
                
                % Check Node Degree (feature label in CSV)
                maskDeg = strcmp(connectivityStats.connection, connName) & ...
                         strcmp(connectivityStats.feature, 'Node Degree');
                if any(maskDeg)
                    sigFDR_Degree(ii,jj) = connectivityStats.sig_FDR(maskDeg);
                    sigUncorr_Degree(ii,jj) = connectivityStats.sig_uncorr(maskDeg);
                end
            end
        end
    end
    
    fprintf('Panel A: Found %d FDR-sig T1/T2, %d uncorr T1/T2, %d FDR-sig Degree, %d uncorr Degree\n', ...
        sum(sigFDR_T1T2(:)), sum(sigUncorr_T1T2(:)), sum(sigFDR_Degree(:)), sum(sigUncorr_Degree(:)));
    
    % Debug: show which cells have T1/T2 significance
    [rowFDR, colFDR] = find(sigFDR_T1T2);
    [rowUnc, colUnc] = find(sigUncorr_T1T2);
    fprintf('FDR T1/T2 at: '); 
    for k=1:length(rowFDR), fprintf('(%d,%d) ', rowFDR(k), colFDR(k)); end
    fprintf('\n');
    fprintf('Uncorr T1/T2 at: '); 
    for k=1:length(rowUnc), fprintf('(%d,%d) ', rowUnc(k), colUnc(k)); end
    fprintf('\n');
    
    % Add significance markers: filled square = FDR, empty square = uncorr p<0.05
    for ii = 1:blockSize
        for jj = 1:blockSize
            if ~isnan(VisMat(ii,jj)) && ii ~= jj
                % Lower triangle = T1/T2 (check both (ii,jj) and (jj,ii) to handle CSV direction)
                if jj < ii
                    if sigFDR_T1T2(ii,jj) || sigFDR_T1T2(jj,ii)
                        % Filled square for FDR significant
                        plot(ax4, jj, ii, 's', 'MarkerSize', 14, ...
                            'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'k', 'LineWidth', 1.5);
                        fprintf('Plotting FDR T1/T2 marker at (%d,%d)\n', jj, ii);
                    elseif sigUncorr_T1T2(ii,jj) || sigUncorr_T1T2(jj,ii)
                        % Empty square for uncorrected p<0.05
                        plot(ax4, jj, ii, 's', 'MarkerSize', 14, ...
                            'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'none', 'LineWidth', 1.5);
                        fprintf('Plotting uncorr T1/T2 marker at (%d,%d)\n', jj, ii);
                    end
                % Upper triangle = Node Degree
                elseif jj > ii
                    if sigFDR_Degree(ii,jj)
                        % Filled square for FDR significant
                        plot(ax4, jj, ii, 's', 'MarkerSize', 14, ...
                            'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'k', 'LineWidth', 1.5);
                    elseif sigUncorr_Degree(ii,jj)
                        % Empty square for uncorrected p<0.05
                        plot(ax4, jj, ii, 's', 'MarkerSize', 14, ...
                            'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'none', 'LineWidth', 1.5);
                    end
                end
            end
        end
    end
    hold(ax4, 'off');
    
    % Set labels and formatting after plotting markers
    title('LT: T1w/T2w corr, UT: node strength corr', 'FontSize', 14);
    set(ax4,'XTick',1:blockSize,'YTick',1:blockSize,'XTickLabel',popLabels,'YTickLabel',popLabels,'FontSize',12);
    xtickangle(45);
    axis(ax4, 'image');

    % ========== ROW B+C: Compute all metrics and filter by significance ==========
    % Compute all PV/SOM metrics
    PV_rates = mean(mean(RatesMeanAll(:,[2 6],:),3),2);
    SST_rates = mean(mean(RatesMeanAll(:,[3 7],:),3),2);
    pv_som = PV_rates ./ SST_rates; pv_som(~isfinite(pv_som)) = NaN;
    
    PV_sup = mean(RatesMeanAll(:,2,:),3);
    SST_sup = mean(RatesMeanAll(:,3,:),3);
    pv_som_sup = PV_sup ./ SST_sup; pv_som_sup(~isfinite(pv_som_sup)) = NaN;
    
    PV_inf = mean(RatesMeanAll(:,6,:),3);
    SST_inf = mean(RatesMeanAll(:,7,:),3);
    pv_som_deep = PV_inf ./ SST_inf; pv_som_deep(~isfinite(pv_som_deep)) = NaN;
    
    % Compute other metrics
    sup_rates = mean(mean(RatesMeanAll(:,1:4,:),3),2);
    inf_rates = mean(mean(RatesMeanAll(:,5:8,:),3),2);
    sup_inf = sup_rates ./ inf_rates; sup_inf(~isfinite(sup_inf)) = NaN;
    
    exc_rates = mean(mean(RatesMeanAll(:,[1 5],:),3),2); % PYR sup + PYR inf
    inh_rates = mean(mean(RatesMeanAll(:,[2:4 6:8],:),3),2); % all interneurons
    exc_inh = exc_rates ./ inh_rates; exc_inh(~isfinite(exc_inh)) = NaN;
    
    % Peak frequency
    freqs = modelCfg.f(:);
    EEGmean = EEGpower_mean;
    [nFreq, nCols] = size(EEGmean);
    peakIdx = zeros(nCols,1);
    for c = 1:nCols
        y = EEGmean(:,c);
        X = [1./freqs, ones(nFreq,1)];
        b = X \ y;
        fit1overf = X * b;
        residual = y - fit1overf;
        [pks, locs] = findpeaks(residual(2:end-1)); locs = locs + 1;
        if ~isempty(pks)
            [~, id] = max(pks);
            peakIdx(c) = locs(id);
        else
            [~, id] = max(residual(2:end-1)); peakIdx(c) = id + 1;
        end
    end
    peakFreqMap = nan(nCols,1);
    peakFreqMap(~isnan(peakIdx)) = freqs(peakIdx(~isnan(peakIdx)));
    peakFreqMap(peakFreqMap<=5) = NaN;
    
    % Check which metrics have ANY significant correlation in ratioStats
    all_metrics_full = {pv_som, pv_som_sup, pv_som_deep, peakFreqMap, sup_inf, exc_inh};
    metric_titles_full = {'PV/SST', 'PV/SST (Sup)', 'PV/SST (Deep)', 'Peak frequency (Hz)', 'Sup/Inf', 'Exc/Inh'};
    ratio_names_csv = {'PV/SOM', 'PV/SOM (sup)', 'PV/SOM (inf)', 'Peak Freq', 'Sup/Inf', 'E/I'};
    
    hasAnySig = false(6,1);
    for m = 1:6
        mask = strcmp(ratioStats.ratio_name, ratio_names_csv{m});
        if any(mask)
            hasAnySig(m) = any(ratioStats.sig_FDR(mask)) || any(ratioStats.sig_uncorr(mask));
        end
    end
    
    % Filter to keep only significant metrics
    keep_idx = find(hasAnySig);
    metrics_filtered = all_metrics_full(keep_idx);
    titles_filtered = metric_titles_full(keep_idx);
    nMetricsFiltered = length(keep_idx);
    
    
    % Plot PV/SST mean ratio brain at position 5
    node_all = readtable([bnPath filesep 'Data/ExampleFiles/AAL90/Node_AAL90.node'],'FileType','text');
    pickIdx = [1:70 79:90]; pickIdx = pickIdx(1:2:end);
    cmap_brain = slanCM(20,64);

    PV_Mean_sup = mean(RatesMeanAll(:,2,:),3);
    SST_Mean_sup = mean(RatesMeanAll(:,3,:),3);
    pv_sst_std = PV_Mean_sup ./ SST_Mean_sup;
    pv_sst_std(~isfinite(pv_sst_std)) = NaN;

    % Plot PV/SST mean ratio at position 5
    ax_pv_som_sup = subplot_span(2,3,[4,5],[0.01,0.13]);
    data = pv_sst_std;
    dataVis = node_all{[1:70 79:90],1:end-1};
    dataVis = dataVis(1:2:end,:);
    dataVis(:,4) = data;
    mn = nanmin(data); mx = nanmax(data);
    if isnan(mn) || isnan(mx) || mx==mn
        sizes = ones(size(data)) * 300;
    else
        sizes = 200 + (abs(data) - mn) ./ (mx - mn) * 200;
    end
    dataVis(:,5) = sizes;
    nodeFile = fullfile(tmpDir,'dataVis_pv_som_sup.node');
    writematrix(dataVis,nodeFile,'Delimiter','tab','FileType','text');
    EC = load(bnOpt); EC = EC.EC;
    EC.lot.view = 1; EC.lot.view_direction = 1; EC.lot.view_az = -90; EC.lot.view_el = 0;
    EC.nod.size = 1; EC.nod.size_size = 4; EC.nod.size_ratio = 2;
    EC.nod.CM = cmap_brain; EC.nod.CMt = cmap_brain;
    save(fullfile(tmpDir,'temp_pv_som_sup_config.mat'),'EC');
    brain_fig = plot_brain_to_subplot(ax_pv_som_sup, [bnPath filesep 'Data/SurfTemplate/BrainMesh_ICBM152Left.nv'], nodeFile, fullfile(tmpDir,'temp_pv_som_sup_config.mat'), '');
    if ishandle(brain_fig), close(brain_fig); end
    camzoom(ax_pv_som_sup, 2.1);
    title(ax_pv_som_sup, 'PV/SST', 'FontSize', 12);
    colormap(ax_pv_som_sup, cmap_brain);
    axm_pos = get(ax_pv_som_sup, 'Position');
    brain_orig_pos = axm_pos;
    set(ax_pv_som_sup, 'Position', [axm_pos(1)+axm_pos(3)*0.17, axm_pos(2)+axm_pos(4)*0.14, axm_pos(3)*0.64, axm_pos(4)*0.58]);
    p_lo = prctile(data(isfinite(data)), 2);
    p_hi = prctile(data(isfinite(data)), 98);
    caxis(ax_pv_som_sup, [p_lo, p_hi]);
    cb = colorbar(ax_pv_som_sup, 'Location', 'eastoutside');
    cb.Label.String = 'PV/SST mean ratio (-)';
    cb.Label.FontSize = 26;
    cb.Label.FontWeight = 'normal';
    cb.FontSize = 18;

    % Add panel letters A, B, C  (B=brain, C=matrix)
    try
        if exist('ax1','var') && ishandle(ax1)
            pA = get(ax1, 'Position');
            xA = max(0, pA(1) - 0.01);
            yA = min(0.99, pA(2) + pA(4) + 0.02);
            annotation('textbox', [xA, yA, 0.04, 0.04], 'String', 'A', 'Units', 'normalized', ...
                'LineStyle', 'none', 'FontWeight', 'bold', 'FontSize', 26, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
        end
        if exist('ax_pv_som_sup','var') && ishandle(ax_pv_som_sup)
            pB = brain_orig_pos;
            xB = max(0, pB(1) - 0.01);
            yB = min(0.99, pB(2) + pB(4) + 0.02);
            annotation('textbox', [xB, yB, 0.04, 0.04], 'String', 'B', 'Units', 'normalized', ...
                'LineStyle', 'none', 'FontWeight', 'bold', 'FontSize', 26, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
        end
        if exist('ax4','var') && ishandle(ax4)
            pC = get(ax4, 'Position');
            xC = max(0, pC(1) - 0.01);
            yC = min(0.99, pC(2) + pC(4) + 0.02);
            annotation('textbox', [xC, yC, 0.04, 0.04], 'String', 'C', 'Units', 'normalized', ...
                'LineStyle', 'none', 'FontWeight', 'bold', 'FontSize', 26, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
        end
    catch
        % ignore annotation errors in non-interactive environments
    end
    % close the RatesAllCorr branch
end

%% Save merged figure
print(fig, fullfile(FIGURES_DIR,'Figure_insights_other_stat.png'), '-dpng','-r300');
close(fig);
rmdir(tmpDir, 's');
