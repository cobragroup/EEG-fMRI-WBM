% methods_figure_v3.m — Figure 1: model architecture (A, B), optimization targets (C) and
% the fit obtained at the optimized parameters (D).
%
% Data: data/model/modelCfg.mat (model configuration, empirical targets), data/derived/methods/fig1_fit.mat
% (200 seeded simulations at the optimized parameters, pipeline/reduce/r03_methods.m),
% data/empirical/EEG_AlphaPowRelBroad_mean.mat.
% Tools: BrainNet Viewer 1.7 (20191031, patched with tools/brainnet/patch_brainnet.sh), ImageMagick (convert).
%
% The MATLAB raster (results/figures/methods_figure_v3_raster.png) is composited with the hand-drawn
% microcircuit schematic of panel B (figures_src/methods/microcircuit_overlay.png, rendered from
% figures_src/methods/microcircuit_overlay.svg by figures_src/methods/render_overlay.sh) into
% results/figures/methods_figure_v3.png.
%
% Journal readiness (PLOS Comp Biol): all in-figure text >= 7 pt at 180 mm
% print width. The figure is 1920 px (= 20 in at 96 dpi) wide, so printed at
% 180 mm it is scaled by ~0.354 -> 7 pt printed = 19.8 pt in the figure.
%
%   matlab -batch "run('pipeline/fig/methods_figure_v3.m')"

clc; clear; close all;
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
% slanCM colormaps stored as RGB arrays (tools/colormaps)
slanCM = @(k,n) getfield(load(fullfile(BASE_DIR,'tools','colormaps',sprintf('slanCM_%d_%d.mat',k,n))),'cmap');
% BrainNet Viewer reads and writes its node, edge and option files in the current folder
tmpDir = fullfile(RESULT_DIR, 'tmp', 'methods_figure_v3'); if ~exist(tmpDir, 'dir'), mkdir(tmpDir); end
cd(tmpDir);

%% ---------------------------------------------------------------- fonts
FS_TICK  = 20;   % axis / colorbar tick labels  (-> 7.1 pt printed)
FS_LABEL = 22;   % axis labels, colorbar labels (-> 7.8 pt)
FS_TITLE = 24;   % subplot titles               (-> 8.5 pt)
FS_PANEL = 44;   % panel letters                (-> 15.6 pt)
set(groot, 'DefaultAxesFontSize', FS_TICK);
set(groot, 'DefaultTextFontSize', FS_TICK);
set(groot, 'DefaultAxesTitleFontSizeMultiplier', 1);
set(groot, 'DefaultAxesLabelFontSizeMultiplier', 1);

%% ---------------------------------------------------------------- data
bnPath = BRAINNET_DIR;
addpath(bnPath);
load(fullfile(MODEL_DIR, 'modelCfg.mat'), 'modelCfg')
% Panel D data: the 200 seeded runs at the optimized parameters (the measured-map condition of the
% surrogate test), the same runs behind the fits reported in the text and in Table 1
% (R_BOLD 0.63, R_EEG 0.92, R_RelAlpha 0.72), reduced by pipeline/reduce/r03_methods.m.
F = load(fullfile(DERIVED_DIR, 'methods', 'fig1_fit.mat'));

% Empirical relative alpha power used as optimisation target (same file as
% evalFitness.m) -> R_RelAlpha
load(fullfile(EMPIRICAL_DIR, 'EEG_AlphaPowRelBroad_mean.mat'), 'EEG_AlphaPowRelBroad');   % mean over the 72 subjects
AALPicks = [1:70 79:90];
AALPicks = AALPicks(1:2:end); % 1 hemi
EEG_AlphaPowRelBroad = mean(EEG_AlphaPowRelBroad(AALPicks,:),2);

%% ------------------------------------------------- obtained-fit metrics
% R_BOLD: run-averaged simulated FC vs empirical FC, off-diagonal elements
% (Methods, group-level statistics; gives the 0.63 reported in the text)
sim_fc = F.sim_fc;                                  % mean over the 200 runs
emp_fc = modelCfg.BOLD_FC_mean;
offd   = ~eye(size(emp_fc));
R_BOLD = corr(sim_fc(offd), emp_fc(offd));

% R_EEG: correlation of the run-averaged simulated spectrum, averaged over the
% posterior (alphaMax_I) areas, with the empirical spectrum averaged over the same
% areas (Methods, group-level statistics; gives the 0.92 reported in the text).
% The GA cost function used the mean of per-area correlations instead (0.91).
sim_spec_mean_runs = F.sim_spec_mean_runs;          % freq x area, mean over the 200 runs (77 bins 1.5 - 39.5 Hz)
R_EEG  = corr(mean(sim_spec_mean_runs(:,modelCfg.alphaMax_I),2), mean(modelCfg.EEGspectra(:,modelCfg.alphaMax_I),2));

% R_RelAlpha: run-averaged simulated relative alpha vs empirical target
simRelAlphaPow = F.aPow_mean/100;                  % fraction
R_RelAlpha = corr(simRelAlphaPow', EEG_AlphaPowRelBroad);

fprintf('R_BOLD = %.2f, R_EEG = %.2f, R_RelAlpha = %.2f\n', R_BOLD, R_EEG, R_RelAlpha);

%% ---------------------------------------------------------------- figure
main_fig = figure('Position', [0, 0, 1920, 1350], 'Color', 'w');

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

margins = [0.11, 0.22]; % [horizontal, vertical]

% Shared colour range for the two FC matrices (empirical vs simulated)
fc_clim = [0, max([emp_fc(offd); sim_fc(offd)])];
% Shared colour range for the two relative-alpha brain maps
ARelPowEmp = sum(modelCfg.EEGspectra(modelCfg.f > 8 & modelCfg.f < 12,:),1)./sum(modelCfg.EEGspectra(modelCfg.f > 1 & modelCfg.f < 40,:),1);

%% ================================================= column a: structure
% (1,1) Local connectivity
ax11 = subplot_tight(3,5,1,margins);
imagesc(modelCfg.CLoc);
title({'Local','connectivity'}, 'FontSize', FS_TITLE, 'FontUnits', 'points');
tick_labels = {'PYR sup', 'PV sup', 'SST sup', 'VIP sup', 'PYR inf', 'PV inf', 'SST inf', 'VIP inf'};
set(ax11, 'XTick', 1:8, 'XTickLabel', tick_labels, 'YTick', 1:8, 'YTickLabel', tick_labels, 'FontSize', FS_TICK);
xtickangle(ax11, 45);
xlabel('From', 'FontSize', FS_LABEL);
ylabel('To', 'FontSize', FS_LABEL);
max_abs_val = max(abs(modelCfg.CLoc(:)));
caxis(ax11, [-max_abs_val, max_abs_val]);
colormap(ax11, slanCM(95,64)); % PuOr
cb = colorbar(ax11);
style_cb(cb, 'Local connectivity (-)', FS_TICK, FS_LABEL);
axis square;
ax_pos = get(ax11, 'Position');
set(ax11, 'Position', [ax_pos(1)+0.05, ax_pos(2), ax_pos(3), ax_pos(4)]);

% (2,1) Structural connectivity
ax21 = subplot_tight(3,5,6,margins);
imagesc(modelCfg.SC);
set(ax21, 'XTick', [], 'YTick', []);
xlabel('AAL regions', 'FontSize', FS_LABEL);
ylabel('AAL regions', 'FontSize', FS_LABEL);
title({'Structural','connectivity'}, 'FontSize', FS_TITLE, 'FontUnits', 'points');
cb21 = colorbar(ax21);
style_cb(cb21, 'Structural connectivity (-)', FS_TICK, FS_LABEL);
colormap(ax21, slanCM(8,64)); % Purples
axis square;
% local-connectivity matrix: shrink to the size of the SC matrix below it (measured ~11 %% larger in the render)
drawnow;
p11 = get(ax11, 'Position'); k = 0.68;
set(ax11, 'Position', [p11(1) - 0.012, p11(2) + p11(4)*(1-k), p11(3)*k, p11(4)*k]);   % keep the top-left corner, shrink towards it
drawnow;

% (3,1) T1w/T2w brain
ax31 = subplot_tight(3,5,11,margins);
data = modelCfg.CHProxy;

EC = load(fullfile(BASE_DIR, 'tools', 'brainnet', 'negposOpt_orig.mat'));
EC = EC.EC;
EC.lot.view = 1;
EC.lot.view_direction = 1;
EC.lot.view_az = -90;
EC.lot.view_el = 0;
EC.nod.size = 1;
EC.nod.size_size = 4;
EC.nod.size_ratio = 2;

EC_original = EC;
EC_T1T2 = EC;
cmap_T1T2 = slanCM(60,64);
EC_T1T2.nod.CM = cmap_T1T2;
EC_T1T2.nod.CMt = cmap_T1T2;
EC = EC_T1T2;
save('temp_T1T2_config.mat', 'EC');
EC = EC_original;

node_all = readtable([bnPath filesep 'Data/ExampleFiles/AAL90/Node_AAL90.node'],'FileType','text');
dataVis = node_all{[1:70 79:90],1:end-1};
dataVis = dataVis(1:2:end,:);
dataVis(:,4) = data;
dataVis(:,5) = 400*abs(data);
writematrix(dataVis,'dataVis_T1T2.node','Delimiter','tab','FileType','text')

brain_fig1 = plot_brain_to_subplot(ax31, [bnPath filesep 'Data/SurfTemplate/BrainMesh_ICBM152Left.nv'], ...
                                   'dataVis_T1T2.node', 'temp_T1T2_config.mat', '');
if ishandle(brain_fig1), close(brain_fig1); end
title(ax31, 'T1w/T2w', 'FontSize', FS_TITLE, 'FontUnits', 'points');
colormap(ax31, slanCM(60,64));
cb31 = colorbar(ax31, 'Location', 'southoutside');
style_cb(cb31, 'Z-scored T1w/T2w (-)', FS_TICK, FS_LABEL);
caxis(ax31, [min(data(:)), max(data(:))]);
ax_pos = get(ax31, 'Position');
set(ax31, 'Position', [ax_pos(1)-0.03, ax_pos(2)-0.04, ax_pos(3)*1.2, ax_pos(4)*1.15]);
cb_pos = get(cb31, 'Position');
set(cb31, 'Position', [cb_pos(1)+0.03, cb_pos(2)+0.03, cb_pos(3)*0.6, cb_pos(4)*0.7]);

%% ====================================== column c: optimisation targets
% (1,4) Empirical functional connectivity
ax14 = subplot_tight(3,5,4,margins);
imagesc(emp_fc);
title({'Empirical functional','connectivity'}, 'FontSize', FS_TITLE, 'FontUnits', 'points');
set(ax14, 'XTick', [], 'YTick', []);
xlabel('AAL regions', 'FontSize', FS_LABEL);
ylabel('AAL regions', 'FontSize', FS_LABEL);
caxis(ax14, fc_clim);
cb14 = colorbar(ax14);
style_cb(cb14, 'Pearson''s R (-)', FS_TICK, FS_LABEL);
colormap(ax14, slanCM(12,64)); % Reds
axis square;

% (2,4) Empirical posterior EEG spectrum
ax24 = subplot_tight(3,5,9,margins);
axes(ax24);
spectra = modelCfg.EEGspectra(:,modelCfg.alphaMax_I);
mean_spectra = mean(spectra,2);
p5 = prctile(spectra, 5, 2);
p95 = prctile(spectra, 95, 2);
norm_factor = max(mean_spectra);
emp_spec_norm = mean_spectra / norm_factor;
p5 = p5 / norm_factor;
p95 = p95 / norm_factor;
fill([modelCfg.f; flipud(modelCfg.f)], [p5; flipud(p95)], [0.7 0.7 0.7], ...
    'EdgeColor', 'none', 'FaceAlpha', 0.5); hold on;
plot(modelCfg.f, emp_spec_norm, 'LineWidth', 3, 'Color', [0.6 0.3 0.1]);
ylabel('Normalized power (-)', 'FontSize', FS_LABEL);
xlabel('Frequency (Hz)', 'FontSize', FS_LABEL);
title({'Empirical posterior','EEG spectrum'}, 'FontSize', FS_TITLE, 'FontUnits', 'points');
xlim([.5 40]);
set(ax24, 'FontSize', FS_TICK);
axis square;

% (3,4) Empirical relative alpha power brain
ax34 = subplot_tight(3,5,14,margins);
node_all = readtable([bnPath filesep 'Data/ExampleFiles/AAL90/Node_AAL90.node'],'FileType','text');
dataVis = node_all{[1:70 79:90],1:end-1};
dataVis = dataVis(1:2:end,:);
dataVis(:,4) = ARelPowEmp';
dataVis(:,5) = 400*abs(ARelPowEmp');
writematrix(dataVis,'dataVis_RelAlpha.node','Delimiter','tab','FileType','text')

EC_Alpha = EC;
cmap_Alpha = slanCM(13,64); % YlOrBr
EC_Alpha.nod.CM = cmap_Alpha;
EC_Alpha.nod.CMt = cmap_Alpha;
EC_temp = EC;
EC = EC_Alpha;
save('temp_Alpha_config.mat', 'EC');
EC = EC_temp;

brain_fig3 = plot_brain_to_subplot(ax34, [bnPath filesep 'Data/SurfTemplate/BrainMesh_ICBM152Left.nv'], ...
                                   'dataVis_RelAlpha.node', 'temp_Alpha_config.mat', '');
if ishandle(brain_fig3), close(brain_fig3); end
title(ax34, {'Empirical relative','alpha power'}, 'FontSize', FS_TITLE, 'FontUnits', 'points');
colormap(ax34, slanCM(13,64));
cb34 = colorbar(ax34, 'Location', 'southoutside');
style_cb(cb34, 'Relative alpha power (-)', FS_TICK, FS_LABEL);
caxis(ax34, [min(ARelPowEmp(:)), max(ARelPowEmp(:))]);
ax_pos = get(ax34, 'Position');
set(ax34, 'Position', [ax_pos(1)-.015, ax_pos(2)-0.04, ax_pos(3)*1.2, ax_pos(4)*1.15]);
cb_pos = get(cb34, 'Position');
set(cb34, 'Position', [cb_pos(1)+0.03, cb_pos(2)+0.03, cb_pos(3)*0.6, cb_pos(4)*0.7]);

%% ============================================ column d: obtained fit
% (1,5) Simulated functional connectivity (median over 200 runs)
ax15 = subplot_tight(3,5,5,margins);
imagesc(sim_fc);
title({'Simulated functional', sprintf('connectivity (R_{BOLD} = %.2f)', R_BOLD)}, ...
    'FontSize', FS_TITLE, 'FontUnits', 'points');
set(ax15, 'XTick', [], 'YTick', []);
xlabel('AAL regions', 'FontSize', FS_LABEL);
ylabel('AAL regions', 'FontSize', FS_LABEL);
caxis(ax15, fc_clim);
cb15 = colorbar(ax15);
style_cb(cb15, 'Pearson''s R (-)', FS_TICK, FS_LABEL);
colormap(ax15, slanCM(12,64)); % Reds
axis square;

% (2,5) Simulated posterior EEG spectrum (mean +/- 5-95 % across runs),
% empirical mean overlaid for comparison
ax25 = subplot_tight(3,5,10,margins);
axes(ax25);
tmpEEGspectra = F.alpha_area_spectra; % freq x run
tmpEEGspectra_mean = mean(tmpEEGspectra,2);
tmpEEGspectra_p5 = prctile(tmpEEGspectra',5)';
tmpEEGspectra_p95 = prctile(tmpEEGspectra',95)';
norm_factor = max(tmpEEGspectra_mean);
sim_spec_norm = tmpEEGspectra_mean / norm_factor;
sim_p5 = tmpEEGspectra_p5 / norm_factor;
sim_p95 = tmpEEGspectra_p95 / norm_factor;
fill([modelCfg.f; flipud(modelCfg.f)], [sim_p5; flipud(sim_p95)], [0.7 0.7 0.7], ...
    'EdgeColor', 'none', 'FaceAlpha', 0.5); hold on;
h_sim = plot(modelCfg.f, sim_spec_norm, 'LineWidth', 3, 'Color', [0.6 0.3 0.1]);
ylabel('Normalized power (-)', 'FontSize', FS_LABEL);
xlabel('Frequency (Hz)', 'FontSize', FS_LABEL);
title({'Simulated posterior', sprintf('EEG spectrum (R_{EEG} = %.2f)', R_EEG)}, ...
    'FontSize', FS_TITLE, 'FontUnits', 'points');
xlim([.5 40]);
set(ax25, 'FontSize', FS_TICK);
ylim(ax25, ylim(ax24));   % same y-axis as the empirical spectrum
axis square;

% (3,5) Simulated relative alpha power brain
ax35 = subplot_tight(3,5,15,margins);
node_all = readtable([bnPath filesep 'Data/ExampleFiles/AAL90/Node_AAL90.node'],'FileType','text');
dataVis = node_all{[1:70 79:90],1:end-1};
dataVis = dataVis(1:2:end,:);
dataVis(:,4) = simRelAlphaPow';
dataVis(:,5) = 400*abs(simRelAlphaPow');
writematrix(dataVis,'dataVis_SimRelAlpha.node','Delimiter','tab','FileType','text')

brain_fig4 = plot_brain_to_subplot(ax35, [bnPath filesep 'Data/SurfTemplate/BrainMesh_ICBM152Left.nv'], ...
                                   'dataVis_SimRelAlpha.node', 'temp_Alpha_config.mat', '');
if ishandle(brain_fig4), close(brain_fig4); end
title(ax35, {'Simulated relative', 'alpha power', sprintf('(R_{RelAlpha} = %.2f)', R_RelAlpha)}, ...
    'FontSize', FS_TITLE, 'FontUnits', 'points');
colormap(ax35, slanCM(13,64));
cb35 = colorbar(ax35, 'Location', 'southoutside');
style_cb(cb35, 'Relative alpha power (-)', FS_TICK, FS_LABEL);
caxis(ax35, [min(simRelAlphaPow(:)), max(simRelAlphaPow(:))]);
ax_pos = get(ax35, 'Position');
set(ax35, 'Position', [ax_pos(1)-.015, ax_pos(2)-0.04, ax_pos(3)*1.2, ax_pos(4)*1.15]);
cb_pos = get(cb35, 'Position');
set(cb35, 'Position', [cb_pos(1)+0.03, cb_pos(2)+0.03, cb_pos(3)*0.6, cb_pos(4)*0.7]);

%% ============================================ column b: model structure
% (1-2, 2-3) Brain network with top-10 % SC links
brain_margins = [0.06, 0.12];
ax12_13_22_23 = subplot_span(3,5,[2 3 7 8],brain_margins);

SC_thresh = modelCfg.SC;
SC_values = SC_thresh(SC_thresh > 0);
threshold = prctile(SC_values, 90);
SC_thresh(SC_thresh < threshold) = 0;
SC_thresh = (SC_thresh + SC_thresh') / 2;
writematrix(SC_thresh, 'SC_top10percent.edge', 'Delimiter', '\t', 'FileType', 'text');

node_all = readtable([bnPath filesep 'Data/ExampleFiles/AAL90/Node_AAL90.node'],'FileType','text');
dataVis = node_all{[1:70 79:90],1:end-1};
dataVis = dataVis(1:2:end,:);
node_strength = sum(modelCfg.SC, 2);
node_strength = node_strength / max(node_strength);
dataVis(:,4) = node_strength;
dataVis(:,5) = 400*abs(node_strength);
writematrix(dataVis,'dataVis_Gray.node','Delimiter','tab','FileType','text')

EC_Gray = EC;
cmap_Gray = slanCM(8,64); % Purples
EC_Gray.nod.CM = cmap_Gray;
EC_Gray.nod.CMt = cmap_Gray;
EC_temp = EC;
EC = EC_Gray;
save('temp_Gray_config.mat', 'EC');
EC = EC_temp;

brain_fig_gray = figure('Visible', 'off');
try
    BrainNet_MapCfg([bnPath filesep 'Data/SurfTemplate/BrainMesh_ICBM152Left.nv'], ...
                    'dataVis_Gray.node', 'SC_top10percent.edge', 'temp_Gray_config.mat');
    brain_axes = gca;
    all_children = allchild(brain_axes);
    copyobj(all_children, ax12_13_22_23);
    axis_props = {'View', 'DataAspectRatio', 'XLim', 'YLim', 'ZLim'};
    for i = 1:length(axis_props)
        try
            set(ax12_13_22_23, axis_props{i}, get(brain_axes, axis_props{i}));
        catch
        end
    end
    light('Parent', ax12_13_22_23);
    axis(ax12_13_22_23, 'off');
    ax_pos = get(ax12_13_22_23, 'Position');
    set(ax12_13_22_23, 'Position', [ax_pos(1), ax_pos(2)-0.08, ax_pos(3)*1.1, ax_pos(4)*1.1]);
    colormap(ax12_13_22_23, slanCM(8,64));
    cb_brain = colorbar(ax12_13_22_23, 'Location', 'southoutside');
    style_cb(cb_brain, 'Node strength (-)', FS_TICK, FS_LABEL);
    caxis(ax12_13_22_23, [min(node_strength(:)), max(node_strength(:))]);
    cb_pos = get(cb_brain, 'Position');
    set(cb_brain, 'Position', [cb_pos(1)+0.23, cb_pos(2)+0.05, cb_pos(3)*0.39, cb_pos(4)*0.78]);
catch ME
    fprintf('BrainNet with edges failed: %s\n', ME.message);
    close(brain_fig_gray);
    brain_fig_gray = plot_brain_to_subplot(ax12_13_22_23, [bnPath filesep 'Data/SurfTemplate/BrainMesh_ICBM152Left.nv'], ...
                                           'dataVis_Gray.node', 'temp_Gray_config.mat', 'SC Hub Strength');
end
if ishandle(brain_fig_gray), close(brain_fig_gray); end
figure(main_fig);

% (3, 2-3) Cortical hierarchy bar plot
bar_margins = [0.06, 0.16];
ax32_33 = subplot_span(3,5,[12 13],bar_margins);
bar_pos = get(ax32_33, 'Position');
set(ax32_33, 'Position', [bar_pos(1), 0.145, bar_pos(3), 0.155]);
t1t2_data = modelCfg.CHProxy;
area_names = modelCfg.AreaNames;
t1t2_normalized = (t1t2_data - min(t1t2_data)) / (max(t1t2_data) - min(t1t2_data));
[sorted_t1t2, sort_idx] = sort(t1t2_normalized, 'descend');
sorted_area_names = area_names(sort_idx);
cleaned_sorted_area_names = cell(size(sorted_area_names));
for i = 1:length(sorted_area_names)
    name = sorted_area_names{i};
    if length(name) >= 2 && strcmp(name(end-1:end), '_L')
        name = name(1:end-2);
    end
    name = strrep(name, '_', ' ');
    cleaned_sorted_area_names{i} = name;
end
cmap_T1T2 = slanCM(60,64);
n_colors = size(cmap_T1T2, 1);
color_indices = round((sorted_t1t2 - min(sorted_t1t2)) / (max(sorted_t1t2) - min(sorted_t1t2)) * (n_colors - 1)) + 1;
color_indices = min(max(color_indices,1),n_colors);
hold on;
for i = 1:length(sorted_t1t2)
    bar(i, sorted_t1t2(i), 'FaceColor', cmap_T1T2(color_indices(i), :), 'EdgeColor', 'black');
end
hold off;
h_xlabel = xlabel('AAL regions', 'FontSize', FS_LABEL);
ylabel('Normalized T1w/T2w ratio', 'FontSize', FS_LABEL);
title('Cortical hierarchy', 'FontSize', FS_TITLE, 'FontUnits', 'points');
xlim([.5 length(sorted_t1t2)+0.5]);
grid off;
% fewer x labels than original (larger font): ~10 labels, rotated more
step = 2;   % every second area
xtick_pos = 1:step:length(cleaned_sorted_area_names);
set(ax32_33, 'XTick', xtick_pos, 'XTickLabel', cleaned_sorted_area_names(xtick_pos), 'FontSize', round(FS_TICK*0.75));
xtickangle(ax32_33, 45);
% changing the axes font size resets title/label sizes; restore them
title(ax32_33, 'Cortical hierarchy', 'FontSize', FS_TITLE, 'FontUnits', 'points');
xlabel(ax32_33, 'AAL regions', 'FontSize', FS_LABEL); ylabel(ax32_33, 'Normalized T1w/T2w ratio', 'FontSize', FS_LABEL);

%% ------------------------------------------------ panel letters (A-D)
annotation('textbox', [0.00, 0.960, 0.06, 0.046], 'String', 'A', 'FontSize', FS_PANEL, 'FontWeight', 'bold', 'EdgeColor', 'none', 'HorizontalAlignment', 'center');
annotation('textbox', [0.19, 0.960, 0.06, 0.046], 'String', 'B', 'FontSize', FS_PANEL, 'FontWeight', 'bold', 'EdgeColor', 'none', 'HorizontalAlignment', 'center');
annotation('textbox', [0.59, 0.960, 0.06, 0.046], 'String', 'C', 'FontSize', FS_PANEL, 'FontWeight', 'bold', 'EdgeColor', 'none', 'HorizontalAlignment', 'center');
annotation('textbox', [0.79, 0.960, 0.06, 0.046], 'String', 'D', 'FontSize', FS_PANEL, 'FontWeight', 'bold', 'EdgeColor', 'none', 'HorizontalAlignment', 'center');

%% ---------------------------------------------------------------- save
rasterFile = fullfile(FIGURES_DIR, 'methods_figure_v3_raster.png');
print(rasterFile, '-r300', '-dpng');

brain_figs = findobj('Name', 'BrainNet');
if ~isempty(brain_figs), close(brain_figs); end
set(groot, 'DefaultAxesFontSize', 'remove');
set(groot, 'DefaultTextFontSize', 'remove');
set(groot, 'DefaultAxesTitleFontSizeMultiplier', 'remove');
set(groot, 'DefaultAxesLabelFontSizeMultiplier', 'remove');

%% ----------------------------------- composite with the microcircuit schematic (panel B)
% ImageMagick: the overlay (transparent RGBA, rendered at the raster width) is placed at the image origin.
overlay = fullfile(BASE_DIR, 'figures_src', 'methods', 'microcircuit_overlay.png');
outFile = fullfile(FIGURES_DIR, 'methods_figure_v3.png');
[st, msg] = system(sprintf('convert "%s" "%s" -composite "%s"', rasterFile, overlay, outFile));
if st ~= 0, error('ImageMagick composite failed: %s', msg); end
fprintf('Saved %s\n', outFile);
cd(BASE_DIR);

%% ---------------------------------------------------------------- helpers
function style_cb(cb, label_str, fs_tick, fs_label)
    set(cb, 'FontSize', fs_tick);
    ylabel(cb, label_str, 'FontSize', fs_label);
end

