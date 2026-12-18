% fig3_sensitivity_detailed.m — Fig 3: relative sensitivity per parameter, averaged (A-C) and resolved
% over frequency (D), FC pairs (E) and areas (F, BrainNet Viewer), plus the summed local and global
% T1w/T2w parameters.
% Output: results/figures/Figure_sobol_detailed_manuscript.png
clc; clear; close all;
%% Paths and data
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
S = load(fullfile(MODEL_DIR, 'modelCfg.mat')); modelCfg = S.modelCfg; clear S
load(fullfile(DERIVED_DIR, 'sensitivity', 'sweep_summary.mat'))   % per-setting means and percentiles (pipeline/reduce/r10_sensitivity.m)
nParams = size(UniqueSetups, 2);   % 27
SingleParamRanges = [];
for i = 1:size(modelCfg.fitParamBounds,2)
SingleParamRanges(i,:) = linspace(modelCfg.fitParamBounds(1,i),modelCfg.fitParamBounds(2,i),nStepsParam);
end

% Colormaps from slanCM (Zhaoxu Liu, MATLAB File Exchange), stored as arrays in tools/colormaps
CM12 = getfield(load(fullfile(BASE_DIR, 'tools', 'colormaps', 'slanCM_12_64.mat')), 'cmap');
CM13 = getfield(load(fullfile(BASE_DIR, 'tools', 'colormaps', 'slanCM_13_64.mat')), 'cmap');
bnPath = BRAINNET_DIR;
bnOptFile = fullfile(BASE_DIR, 'tools', 'brainnet', 'negposOpt_orig.mat');
% BrainNet Viewer reads node and option files from disk: write them to a temporary folder
startDir = pwd; tmpDir = tempname; mkdir(tmpDir); cd(tmpDir);

% Display-only name mapping to math symbols (TeX notation)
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
mapName = @(c) cellfun(@(s) paramNameMap(s), c, 'UniformOutput', false);
fitParamNamesDisplay = mapName(modelCfg.fitParamNames);

%% Compute sobol indices over spectra
close all
powerAllVal = powerAllUn(:,:,1);%./sum(powerAllUn(:,:,1),1);

powerAllVal = reshape(powerAllVal,[],nStepsParam,nParams);

freqSob = [];

for i = 1:size(powerAllVal,1)
tmp = var(squeeze(powerAllVal(i,2:end,:)),0,1,'omitnan');
tmp = tmp/sum(tmp);
freqSob(i,:) = tmp;
end



%% Compute sobol indices over FC pairs
close all
BOLDFCAll = BOLDFCAllUn(:,:,1);%./sum(powerAllUn(:,:,1),1);

BOLDFCAll = reshape(BOLDFCAll,[],nStepsParam,nParams);

pairsSob = [];
pairsSobMat = [];
for i = 1:size(BOLDFCAll,1)
tmp = var(squeeze(BOLDFCAll(i,2:end,:)),0,1,'omitnan');
tmp = tmp/sum(tmp);
pairsSob(i,:) = tmp;
end

for i = 1:size(pairsSob,2)
pairsSobMat(:,:,i) = reshape(pairsSob(:,i),size(modelCfg.BOLD_FC_mean,1),size(modelCfg.BOLD_FC_mean,2));
end
%%
% tiledlayout('flow')
pairSobMax = max(pairsSobMat,[],'all');
% for i=1:27
%     nexttile()
%     imagesc(pairsSobMat(:,:,i))
%     colorbar
% title(modelCfg.fitParamNames(i))
% end

%% Compute sobol indices over relative alpha power values
close all
relAlphaPowAll = relAlphaPowUn(:,:,1);%./sum(powerAllUn(:,:,1),1);

relAlphaPowAll = reshape(relAlphaPowAll,[],nStepsParam,nParams);

relAlSob = [];
for i = 1:size(relAlphaPowAll,1)
tmp = var(squeeze(relAlphaPowAll(i,2:end,:)),0,1,'omitnan');
tmp = tmp/sum(tmp);
relAlSob(i,:) = tmp;
end

%%
% tiledlayout('flow')
relAlSobMax = max(relAlSob,[],'all');
% for i=1:27
%     nexttile()
%     bar(relAlSob(:,i))
%     %colorbar
% title(modelCfg.fitParamNames(i))
% end

%% Parameter importance analysis - Average of Sobol indices across modalities
% Compute average of Sobol indices for each modality to identify most important parameters
close all

% Average across all FC pairs for each parameter
pairsSobAvg = mean(pairsSob, 1, 'omitnan'); 

% Average across all areas for relative alpha power for each parameter
relAlSobAvg = mean(relAlSob, 1, 'omitnan');

% Average across all frequency bins for each parameter  
freqSobAvg = mean(freqSob, 1, 'omitnan');

% Find and sort parameters with average Sobol > 0.01 for each modality separately

% Select top 12 parameters for each modality
nTopParams = 12;

% FC matrices: sort by FC average Sobol indices and take top 12
[~, fc_sort_idx] = sort(pairsSobAvg, 'descend');
fcHighSobol = fc_sort_idx(1:nTopParams);

% EEG spectra: sort by EEG average Sobol indices and take top 12
[~, eeg_sort_idx] = sort(freqSobAvg, 'descend');
eegHighSobol = eeg_sort_idx(1:nTopParams);

% Relative alpha: sort by relative alpha average Sobol indices and take top 12
[~, relAlpha_sort_idx] = sort(relAlSobAvg, 'descend');
relAlphaHighSobol = relAlpha_sort_idx(1:nTopParams);

% Comprehensive visualization of modalities with high Sobol indices
close all

% Set comprehensive Arial font settings for all figure elements
set(0, 'DefaultAxesFontName', 'Arial');
set(0, 'DefaultTextFontName', 'Arial');
set(0, 'DefaultUicontrolFontName', 'Arial');
set(0, 'DefaultUitableFontName', 'Arial');
set(0, 'DefaultUipanelFontName', 'Arial');
set(0, 'DefaultAxesFontSize', 10);
set(0, 'DefaultTextFontSize', 10);

% Calculate how many rows needed (always 1 for bar plots + 4 for 12 parameters + 1 for aggregated)
nRowsData = 4; % Fixed: always 12 parameters / 3 parameters per row = 4 rows
nRowsAggregated = 1; % 1 additional row for aggregated plots (2 per modality, but only need 1 row since we have 3 columns)
totalRows = 1 + nRowsData + nRowsAggregated; % 1 row for bar plots + 4 rows for parameters + 1 aggregated row = 6 rows total

% Create single large figure with 9 columns
fig4 = figure('Units','inches','Position',[0 0 24 16]);
set(fig4,'PaperUnits','inches','PaperSize',[24 16],'PaperPosition',[0 0 24 16]);

% Custom spacing parameters - you can adjust these!
hspace = 0.03;  % horizontal spacing between subplots (increased)
vspace = 0.04;  % vertical spacing between subplots (increased)
left_margin = 0.05;  % left margin
right_margin = 0.02;  % right margin
top_margin = 0.05;  % top margin
bottom_margin = 0.08;  % bottom margin (increased for x-labels)

% Calculate subplot dimensions
subplot_width = (1 - left_margin - right_margin - 8*hspace) / 9;
subplot_height = (1 - top_margin - bottom_margin - (totalRows-1)*vspace) / totalRows;

% Calculate subplot dimensions
subplot_width = (1 - left_margin - right_margin - 8*hspace) / 9;
subplot_height = (1 - top_margin - bottom_margin - (totalRows-1)*vspace) / totalRows;

% EEG bar plot (columns 1-3) - Brown color
bar_width = 3*subplot_width + 2*hspace;
ax1 = subplot('Position', [left_margin, 1-top_margin-subplot_height, bar_width, subplot_height]);
[val, idx] = sort(freqSobAvg, 'descend');
h1 = bar(freqSobAvg(idx));
h1.FaceColor = [0.6 0.3 0.1]; % Brown color for EEG
xticks(1:length(val))
xticklabels(fitParamNamesDisplay(idx))
xtickangle(40)
title('EEG spectra', 'FontSize', 12)
ylabel('Avg relative sensitivity (-)')
set(gca, 'TickLength', [0 0]);  % Remove tick marks
box off  % Remove box
% Add panel label A
text(-0.02, 1.3, 'A', 'Units', 'normalized', 'FontSize', 18, 'FontWeight', 'bold', 'FontName', 'Arial');

% FC bar plot (columns 4-6) - Blue color
x_pos_fc = left_margin + 3 * (subplot_width + hspace);
ax2 = subplot('Position', [x_pos_fc, 1-top_margin-subplot_height, bar_width, subplot_height]);
[val, idx] = sort(pairsSobAvg, 'descend');
h2 = bar(pairsSobAvg(idx));
cmap_fc = CM12; % Use reds colormap for FC matrices
h2.FaceColor = cmap_fc(55,:); % Use position 62 from red colormap
xticks(1:length(val))
xticklabels(fitParamNamesDisplay(idx))
xtickangle(40)
title('BOLD FC', 'FontSize', 12)
ylabel('Avg relative sensitivity (-)')
set(gca, 'TickLength', [0 0]);  % Remove tick marks
box off  % Remove box
% Add panel label B
text(-0.02, 1.3, 'B', 'Units', 'normalized', 'FontSize', 18, 'FontWeight', 'bold', 'FontName', 'Arial');

% Alpha bar plot (columns 7-9) - Orange color
x_pos_alpha = left_margin + 6 * (subplot_width + hspace);
ax3 = subplot('Position', [x_pos_alpha, 1-top_margin-subplot_height, bar_width, subplot_height]);
[val, idx] = sort(relAlSobAvg, 'descend');
h3 = bar(relAlSobAvg(idx));
h3.FaceColor = [0.8500 0.3250 0.0980]; % Orange color for Relative Alpha
xticks(1:length(val))
xticklabels(fitParamNamesDisplay(idx))
xtickangle(40)
title('Relative alpha power', 'FontSize', 12)
ylabel('Avg relative sensitivity (-)')
set(gca, 'TickLength', [0 0]);  % Remove tick marks
box off  % Remove box
% Add panel label C
text(-0.02, 1.3, 'C', 'Units', 'normalized', 'FontSize', 18, 'FontWeight', 'bold', 'FontName', 'Arial');

% Data rows: organized by groups of 3 parameters
for rowIdx = 1:nRowsData
    actualRow = rowIdx + 1; % +1 because first row is bar plots
    
    % Parameters for this row (3 per row)
    paramStart = (rowIdx - 1) * 3 + 1;
    paramEnd = min(rowIdx * 3, nTopParams);
    
    % EEG Spectra (columns 1-3)
    for colIdx = 1:3
        paramIdx = paramStart + (colIdx - 1);
        
        if paramIdx <= length(eegHighSobol)
            % Calculate position
            x_pos = left_margin + (colIdx-1) * (subplot_width + hspace);
            y_pos = 1 - top_margin - actualRow * (subplot_height + vspace);
            
            ax = subplot('Position', [x_pos, y_pos, subplot_width, subplot_height]);
            paramID = eegHighSobol(paramIdx);
            % Use brown color for EEG area plots
            area(modelCfg.f, freqSob(:, paramID), 'FaceColor', [0.6 0.3 0.1], 'EdgeColor', [0.6 0.3 0.1])
            % Add panel label D for the first EEG spectra plot
            if paramIdx == 1 && actualRow == 2  % First detailed plot row, first EEG plot
                text(-0.1, 1.2, 'D', 'Units', 'normalized', 'FontSize', 18, 'FontWeight', 'bold', 'FontName', 'Arial');
            end
            % Only add xlabel for the last EEG plot
            if paramIdx == length(eegHighSobol)
                xlabel('Frequency (Hz)')
            end
            % Set custom xticks for all EEG spectra
            xticks([0, 5, 10, 15, 20, 25, 30, 35, 40])
            title(sprintf('%s', fitParamNamesDisplay{paramID}), 'FontSize', 12)
            grid off  % Remove grid
            box off   % Remove all box lines
            ax = gca;
            ax.XAxis.Color = [0 0 0];  % Keep bottom axis
            ax.YAxis.Color = [0 0 0];  % Keep left axis
        end
    end
    
    % Define FC matrix spacing parameters (used by both FC and relative alpha sections)
    fc_spacing = hspace * 0.3;  % Much tighter spacing for FC matrices
    fc_width = subplot_width + (hspace - fc_spacing) * 0.67;  % Make wider
    
    % FC Matrices (columns 4-6)
    for colIdx = 4:6
        paramIdx = paramStart + (colIdx - 4);
        
        if paramIdx <= length(fcHighSobol)
            % Calculate position with tighter spacing for FC matrices
            x_pos = left_margin + 3 * (subplot_width + hspace) + (colIdx-4) * (fc_width + fc_spacing);
            y_pos = 1 - top_margin - actualRow * (subplot_height + vspace);
            
            ax = subplot('Position', [x_pos, y_pos, fc_width, subplot_height]);
            paramID = fcHighSobol(paramIdx);
            imagesc(pairsSobMat(:,:, paramID))
            colormap(ax, CM12); % Use reds colormap for FC matrices
            cb = colorbar;
            set(cb, 'FontName', 'Arial');  % Set colorbar font
            % Add panel label E for the first FC matrix plot
            if paramIdx == 1 && actualRow == 2  % First detailed plot row, first FC plot
                text(-0.15, 1.2, 'E', 'Units', 'normalized', 'FontSize', 18, 'FontWeight', 'bold', 'FontName', 'Arial');
            end
            % Add labels and colorbar description for the last FC plot
            if paramIdx == length(fcHighSobol)
                xlabel('Brain area')
                ylabel('Brain area')
            end
            title(sprintf('%s', fitParamNamesDisplay{paramID}), 'FontSize', 12)
            axis square
            set(gca, 'XTick', [], 'YTick', [])
            box off  % Remove all box lines
        end
    end
    
    % Relative Alpha Power (columns 7-9) - BrainNet Viewer brain plots
    for colIdx = 7:9
        paramIdx = paramStart + (colIdx - 7);
        
        if paramIdx <= length(relAlphaHighSobol)  % Show plots for available parameters
            % Calculate position - adjust for proper column positioning
            relAlpha_width = subplot_width * 1.2;  % Make slightly larger
            % Properly calculate x position for columns 7-9 starting after FC plots
            fc_total_width = 3 * (fc_width + fc_spacing) - fc_spacing; % Total width of FC section
            % Add a small offset to move slightly right
            x_pos = left_margin + 3 * (subplot_width + hspace) + fc_total_width + (colIdx-7) * (subplot_width + hspace) + hspace * 0.5;
            y_pos = 1 - top_margin - actualRow * (subplot_height + vspace);

            ax = subplot('Position', [x_pos, y_pos, relAlpha_width, subplot_height]);

            % Use corresponding parameter from relAlphaHighSobol 
            paramID = relAlphaHighSobol(paramIdx);

            % Get color values for this parameter - ensure proper dimensions
            colorValues = relAlSob(:, paramID);

            % Prepare node data for relative alpha power visualization
            node_all = readtable([bnPath filesep 'Data/ExampleFiles/AAL90/Node_AAL90.node'],'FileType','text');
            dataVis = node_all{[1:70 79:90],1:end-1};
            dataVis = dataVis(1:2:end,:);
            dataVis(:,4) = colorValues; % Use Sobol index values for this parameter
            dataVis(:,5) = 400*abs(colorValues); % Node size based on Sobol values
            temp_node_file = sprintf('dataVis_RelAlpha_param_%d.node', paramID);
            writematrix(dataVis, temp_node_file, 'Delimiter','tab','FileType','text')


% Load and prepare BASE configuration for brain plots (will be customized per subplot)
EC = load(bnOptFile);
EC = EC.EC;
% Modify EC for sagittal view (single view)
EC.lot.view = 1; % Single view
EC.lot.view_direction = 1; % Sagittal view
EC.lot.view_az = -90; % Sagittal azimuth
EC.lot.view_el = 0;   % Sagittal elevation

% Make nodes just twice bigger than original
EC.nod.size = 1; % Use size values from node file (column 5)
EC.nod.size_size = 4; % Double the default size (default is usually 3)
EC.nod.size_ratio = 2; % Double the default ratio (default is usually 1)
            % Create relative alpha colormap configuration locally
            EC_Alpha = EC;  % Copy base configuration
            cmap_Alpha = CM13; % Colormap 13 for relative alpha
            EC_Alpha.nod.CM = cmap_Alpha;
            EC_Alpha.nod.CMt = cmap_Alpha;
            % Save to temporary file (variable must be named EC for BrainNet)
            EC_temp = EC;  % Store current EC
            EC = EC_Alpha;
            temp_config_file = sprintf('temp_Alpha_config_param_%d.mat', paramID);
            save(temp_config_file, 'EC');
            EC = EC_temp;  % Restore

            % Plot relative alpha brain in subplot using colormap 13
            brain_fig = plot_brain_to_subplot(ax, [bnPath filesep 'Data/SurfTemplate/BrainMesh_ICBM152Left.nv'], ...
                               temp_node_file, temp_config_file, '');
            % Clean up BrainNet figure
            if ishandle(brain_fig), close(brain_fig); end

            % Add panel label F for the first relative alpha plot
            if paramIdx == 1 && actualRow == 2  % First detailed plot row, first relative alpha plot
            text(0.04, 1.2, 'F', 'Units', 'normalized', 'FontSize', 18, 'FontWeight', 'bold', 'FontName', 'Arial');
            end

            % Add title and colorbar for relative alpha plot
            title(sprintf('%s', fitParamNamesDisplay{paramID}), 'FontSize', 12, 'FontUnits', 'points');
            colormap(ax, CM13); % Same colormap as brain plot
            cb = colorbar(ax, 'Location', 'southoutside');
            set(cb, 'FontName', 'Arial');  % Set colorbar font
            % Only add label text for the last plot

            caxis(ax, [min(colorValues(:)), max(colorValues(:))]);

            % Increase brain size by expanding the axes
            ax_pos = get(ax, 'Position');
            set(ax, 'Position', [ax_pos(1), ax_pos(2), ax_pos(3)*1, ax_pos(4)*1]);

            % Make the colorbar smaller and adjust its position (move left and higher)
            cb_pos = get(cb, 'Position');
            % Thinner colorbar, top edge slightly higher, fewer ticks, so its tick labels clear the title below
            cb_top = cb_pos(2) + 0.025 + cb_pos(4)*0.7 + 0.005;
            set(cb, 'Position', [cb_pos(1)+.02, cb_top - cb_pos(4)*0.5, cb_pos(3)*0.6, cb_pos(4)*0.5]);
            cb.FontSize = 9;
            cb_t = cb.Ticks; cb.Ticks = cb_t(1:ceil(numel(cb_t)/3):end);  % at most 3 ticks
            if paramIdx == length(relAlphaHighSobol)
            % Place label below colorbar using text instead of ylabel
            %text(0.5, -0.7, 'Relative sensitivity (-)', ...
               % 'Units', 'normalized', 'FontSize', 12, 'FontName', 'Arial', ...
                %'HorizontalAlignment', 'center', 'Parent', ax);
            end
        else
            % Show blank space for remaining slots (no text)
            % Properly calculate x position for empty slots too
            fc_total_width = 3 * (fc_width + fc_spacing) - fc_spacing; % Total width of FC section
            % Add the same offset for consistency
            x_pos = left_margin + 3 * (subplot_width + hspace) + fc_total_width + (colIdx-7) * (subplot_width + hspace) + hspace * 0.5;
            y_pos = 1 - top_margin - actualRow * (subplot_height + vspace);
            
            ax = subplot('Position', [x_pos, y_pos, subplot_width, subplot_height]);
            axis off
        end
    end
end

% Add aggregated plots row
aggregatedRow = nRowsData + 2; % After bar plots and all parameter rows

% Define aggregated indices
localT1T2_indices = [2, 3, 4];
globalT1T2_indices = [6, 7, 15, 16:25];   % f_sig, o_sig, g^ch_th, FF and FB weights (27-parameter order)

% Aggregated EEG Spectra - Column 1: Local T1/T2
x_pos = left_margin;
y_pos = 1 - top_margin - aggregatedRow * (subplot_height + vspace);
ax = subplot('Position', [x_pos, y_pos, subplot_width, subplot_height]);
% Sum the Sobol indices for local T1/T2 parameters
aggregated_local = sum(freqSob(:, localT1T2_indices), 2);
area(modelCfg.f, aggregated_local, 'FaceColor', [0.6 0.3 0.1], 'EdgeColor', [0.6 0.3 0.1])
xticks([0, 5, 10, 15, 20, 25, 30, 35, 40])
title('Local T1w/T2w', 'FontSize', 12)
grid off
box off
ax.XAxis.Color = [0 0 0];
ax.YAxis.Color = [0 0 0];

% Aggregated EEG Spectra - Column 2: Global T1/T2
x_pos = left_margin + (subplot_width + hspace);
y_pos = 1 - top_margin - aggregatedRow * (subplot_height + vspace);
ax = subplot('Position', [x_pos, y_pos, subplot_width, subplot_height]);
% Sum the Sobol indices for global T1/T2 parameters
aggregated_global = sum(freqSob(:, globalT1T2_indices), 2);
area(modelCfg.f, aggregated_global, 'FaceColor', [0.6 0.3 0.1], 'EdgeColor', [0.6 0.3 0.1])
xticks([0, 5, 10, 15, 20, 25, 30, 35, 40])
title('Global T1w/T2w', 'FontSize', 12)
grid off
box off
ax.XAxis.Color = [0 0 0];
ax.YAxis.Color = [0 0 0];

% Aggregated BOLD FC - Column 4: Local T1/T2
x_pos = left_margin + 3 * (subplot_width + hspace);
y_pos = 1 - top_margin - aggregatedRow * (subplot_height + vspace);
ax = subplot('Position', [x_pos, y_pos, fc_width, subplot_height]);
% Sum the Sobol indices for local T1/T2 parameters
aggregated_fc_local = sum(pairsSobMat(:,:,localT1T2_indices), 3);
imagesc(aggregated_fc_local)
colormap(ax, CM12);
cb = colorbar;
set(cb, 'FontName', 'Arial');
title('Local T1w/T2w', 'FontSize', 12)
axis square
set(gca, 'XTick', [], 'YTick', [])
box off

% Aggregated BOLD FC - Column 5: Global T1/T2
x_pos = left_margin + 3 * (subplot_width + hspace) + (fc_width + fc_spacing);
y_pos = 1 - top_margin - aggregatedRow * (subplot_height + vspace);
ax = subplot('Position', [x_pos, y_pos, fc_width, subplot_height]);
% Sum the Sobol indices for global T1/T2 parameters
aggregated_fc_global = sum(pairsSobMat(:,:,globalT1T2_indices), 3);
imagesc(aggregated_fc_global)
colormap(ax, CM12);
cb = colorbar;
set(cb, 'FontName', 'Arial');
xlabel('Brain area')
ylabel('Brain area')
title('Global T1w/T2w', 'FontSize', 12)
axis square
set(gca, 'XTick', [], 'YTick', [])
box off

% Aggregated Relative Alpha - Column 7: Local T1/T2
fc_total_width = 3 * (fc_width + fc_spacing) - fc_spacing;
x_pos = left_margin + 3 * (subplot_width + hspace) + fc_total_width + hspace * 0.5;
y_pos = 1 - top_margin - aggregatedRow * (subplot_height + vspace);
relAlpha_width = subplot_width * 1.2;
ax = subplot('Position', [x_pos, y_pos, relAlpha_width, subplot_height]);

% Sum the Sobol indices for local T1/T2 parameters
aggregated_relAlpha_local = sum(relAlSob(:, localT1T2_indices), 2);

% Prepare node data
node_all = readtable([bnPath filesep 'Data/ExampleFiles/AAL90/Node_AAL90.node'],'FileType','text');
dataVis = node_all{[1:70 79:90],1:end-1};
dataVis = dataVis(1:2:end,:);
dataVis(:,4) = aggregated_relAlpha_local;
dataVis(:,5) = 400*abs(aggregated_relAlpha_local);
temp_node_file = 'dataVis_RelAlpha_LocalT1T2.node';
writematrix(dataVis, temp_node_file, 'Delimiter','tab','FileType','text')

% Load base config
EC = load(bnOptFile);
EC = EC.EC;
EC.lot.view = 1;
EC.lot.view_direction = 1;
EC.lot.view_az = -90;
EC.lot.view_el = 0;
EC.nod.size = 1;
EC.nod.size_size = 4;
EC.nod.size_ratio = 2;
cmap_Alpha = CM13;
EC.nod.CM = cmap_Alpha;
EC.nod.CMt = cmap_Alpha;
temp_config_file = 'temp_Alpha_config_LocalT1T2.mat';
save(temp_config_file, 'EC');

brain_fig = plot_brain_to_subplot(ax, [bnPath filesep 'Data/SurfTemplate/BrainMesh_ICBM152Left.nv'], ...
                   temp_node_file, temp_config_file, '');
if ishandle(brain_fig), close(brain_fig); end

title('Local T1w/T2w', 'FontSize', 12, 'FontUnits', 'points');
colormap(ax, CM13);
cb = colorbar(ax, 'Location', 'southoutside');
set(cb, 'FontName', 'Arial');
caxis(ax, [min(aggregated_relAlpha_local(:)), max(aggregated_relAlpha_local(:))]);
ax_pos = get(ax, 'Position');
set(ax, 'Position', [ax_pos(1), ax_pos(2), ax_pos(3)*1, ax_pos(4)*1]);
cb_pos = get(cb, 'Position');
cb_top = cb_pos(2) + 0.025 + cb_pos(4)*0.7 + 0.005;
set(cb, 'Position', [cb_pos(1)+.02, cb_top - cb_pos(4)*0.5, cb_pos(3)*0.6, cb_pos(4)*0.5]);
cb.FontSize = 9;
cb_t = cb.Ticks; cb.Ticks = cb_t(1:ceil(numel(cb_t)/3):end);  % at most 3 ticks

% Aggregated Relative Alpha - Column 8: Global T1/T2
x_pos = left_margin + 3 * (subplot_width + hspace) + fc_total_width + (subplot_width + hspace) + hspace * 0.5;
y_pos = 1 - top_margin - aggregatedRow * (subplot_height + vspace);
ax = subplot('Position', [x_pos, y_pos, relAlpha_width, subplot_height]);

% Sum the Sobol indices for global T1/T2 parameters
aggregated_relAlpha_global = sum(relAlSob(:, globalT1T2_indices), 2);

% Prepare node data
dataVis(:,4) = aggregated_relAlpha_global;
dataVis(:,5) = 400*abs(aggregated_relAlpha_global);
temp_node_file = 'dataVis_RelAlpha_GlobalT1T2.node';
writematrix(dataVis, temp_node_file, 'Delimiter','tab','FileType','text')

% Use same config
temp_config_file = 'temp_Alpha_config_GlobalT1T2.mat';
save(temp_config_file, 'EC');

brain_fig = plot_brain_to_subplot(ax, [bnPath filesep 'Data/SurfTemplate/BrainMesh_ICBM152Left.nv'], ...
                   temp_node_file, temp_config_file, '');
if ishandle(brain_fig), close(brain_fig); end

title('Global T1w/T2w', 'FontSize', 12, 'FontUnits', 'points');
colormap(ax, CM13);
cb = colorbar(ax, 'Location', 'southoutside');
set(cb, 'FontName', 'Arial');
caxis(ax, [min(aggregated_relAlpha_global(:)), max(aggregated_relAlpha_global(:))]);
ax_pos = get(ax, 'Position');
set(ax, 'Position', [ax_pos(1), ax_pos(2), ax_pos(3)*1, ax_pos(4)*1]);
cb_pos = get(cb, 'Position');
cb_top = cb_pos(2) + 0.025 + cb_pos(4)*0.7 + 0.005;
set(cb, 'Position', [cb_pos(1)+.02, cb_top - cb_pos(4)*0.5, cb_pos(3)*0.6, cb_pos(4)*0.5]);
cb.FontSize = 9;
cb_t = cb.Ticks; cb.Ticks = cb_t(1:ceil(numel(cb_t)/3):end);  % at most 3 ticks

% Clean up temporary files created for BrainNet visualizations
% Clean up temporary node files (individual parameters)
temp_node_files = dir('dataVis_RelAlpha_param_*.node');
for i = 1:length(temp_node_files)
    delete(temp_node_files(i).name);
end

% Clean up temporary config files (individual parameters)
temp_config_files = dir('temp_Alpha_config_param_*.mat');
for i = 1:length(temp_config_files)
    delete(temp_config_files(i).name);
end

% Clean up aggregated temporary files
if exist('dataVis_RelAlpha_LocalT1T2.node', 'file')
    delete('dataVis_RelAlpha_LocalT1T2.node');
end
if exist('dataVis_RelAlpha_GlobalT1T2.node', 'file')
    delete('dataVis_RelAlpha_GlobalT1T2.node');
end
if exist('temp_Alpha_config_LocalT1T2.mat', 'file')
    delete('temp_Alpha_config_LocalT1T2.mat');
end
if exist('temp_Alpha_config_GlobalT1T2.mat', 'file')
    delete('temp_Alpha_config_GlobalT1T2.mat');
end

%
print(fullfile(FIGURES_DIR, 'Figure_sobol_detailed_manuscript'),'-r300','-dpng')
close all
cd(startDir); rmdir(tmpDir, 's');
