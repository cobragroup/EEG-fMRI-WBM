% fig2_sensitivity.m — Fig 2: relative sensitivity of the three fits to each parameter (A) and the
% fits along the 17 most influential parameter sweeps (B).
% Output: results/figures/Figure_sobol_manuscript.png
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
% Colormap from slanCM (Zhaoxu Liu, MATLAB File Exchange), stored as an array in tools/colormaps
CM18 = getfield(load(fullfile(BASE_DIR, 'tools', 'colormaps', 'slanCM_18_64.mat')), 'cmap');

%% Compute and plot sobol indices
close all


%for EEG fit
EEGFitUnRes = reshape(EEGFitUn(:,1),nStepsParam,nParams);
EEGFitUnRes_5th = reshape(EEGFitUn(:,3),nStepsParam,nParams);
EEGFitUnRes_95th = reshape(EEGFitUn(:,4),nStepsParam,nParams);
EEGFitUnResVar = var(EEGFitUnRes(2:end,:),0,1,'omitnan');
EEGS1 = EEGFitUnResVar/sum(EEGFitUnResVar); 


%for BOLD fit
BOLDFitUnRes = reshape(BOLDFitUn(:,1),nStepsParam,nParams);
BOLDFitUnRes_5th = reshape(BOLDFitUn(:,3),nStepsParam,nParams);
BOLDFitUnRes_95th = reshape(BOLDFitUn(:,4),nStepsParam,nParams);
BOLDFitUnResVar = var(BOLDFitUnRes(2:end,:),0,1,'omitnan');
BOLDS1 = BOLDFitUnResVar/sum(BOLDFitUnResVar); 

% for EEG-BOLD fit
EEG_BOLDFitUnRes = reshape(EEG_BOLDFitUn(:,1),nStepsParam,nParams);
EEG_BOLDFitUnResVar = var(EEG_BOLDFitUnRes(2:end,:),0,1,'omitnan');
EEG_BOLDS1 = EEG_BOLDFitUnResVar/sum(EEG_BOLDFitUnResVar); 

% for EEG-BOLD to simulated EEG-BOLD fit
EEG_BOLD2SimFitUnRes = reshape(EEG_BOLD2SimFitUn(:,1),nStepsParam,nParams);
EEG_BOLD2SimFitUnResVar = var(EEG_BOLD2SimFitUnRes(2:end,:),0,1,'omitnan');
EEG_BOLD2SimS1 = EEG_BOLD2SimFitUnResVar/sum(EEG_BOLD2SimFitUnResVar); 

% for Relative alpha power fit
relAlphaFitUnRes = reshape(relAlphaFitUn(:,1),nStepsParam,nParams);
relAlphaFitUnRes_5th = reshape(relAlphaFitUn(:,3),nStepsParam,nParams);
relAlphaFitUnRes_95th = reshape(relAlphaFitUn(:,4),nStepsParam,nParams);
relAlphaFitUnResVar = var(relAlphaFitUnRes(2:end,:),0,1,'omitnan');
relAlphaFitS1 = relAlphaFitUnResVar/sum(relAlphaFitUnResVar); 
%%
cmap = CM18;
SobAll = [BOLDS1 ;EEGS1 ;relAlphaFitS1]'; % order: BOLD, EEG, RelAlpha
SobAll05 = any(SobAll>.01,2);
pNames = modelCfg.fitParamNames(SobAll05);
SobAllVis = SobAll(SobAll05,:);
[B,I] = sort(sum(SobAllVis,2),'descend');
pNames = pNames(I);
SobAllVis = SobAllVis(I,:);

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
pNamesDisplay = mapName(pNames);
fitParamNamesDisplay = mapName(modelCfg.fitParamNames);

%% Figure 4 - Almost all parameters sobol indices plus for first three show
% the sensitvity analysis curves
% Set comprehensive Arial font settings for all figure elements
set(0, 'DefaultAxesFontName', 'Arial');
set(0, 'DefaultTextFontName', 'Arial');
set(0, 'DefaultUicontrolFontName', 'Arial');
set(0, 'DefaultUitableFontName', 'Arial');
set(0, 'DefaultUipanelFontName', 'Arial');
set(0, 'DefaultAxesFontSize', 11);
set(0, 'DefaultTextFontSize', 11);

fig3 = figure('Units','inches','Position',[0 0 15.41 8.50]);
set(fig3,'PaperUnits','inches','PaperSize',[15.41 8.50],'PaperPosition',[0 0 15.41 8.50]);
t = tiledlayout(5,6);
t.TileSpacing = 'compact';
t.Padding = 'compact';
ax_A = nexttile(1,[2 6]);
imagesc(log10(SobAllVis)')
yticklabels({'BOLD FC', 'EEG spectra', 'Relative Alpha'});%, 'EEG-BOLD correlation'}) % Updated order
yticks(1:3)
xticks(1:size(SobAllVis,1))
xticklabels(pNamesDisplay)
xtickangle(15) % Rotate x-tick labels to prevent overlap
set(gca, 'FontSize', 13) % Make tick labels bigger
colormap(cmap)
cb = colorbar();
cb.Label.String = sprintf('Relative sensitivity\n(log_{10})');
cb.Label.FontSize = 13;
cb.Label.FontName = 'Arial';  % Explicitly set colorbar font
set(cb, 'FontName', 'Arial');  % Set colorbar tick labels font
caxis([min(log10(SobAllVis),[],'all') max(log10(SobAllVis),[],'all')])%[.01 .5])
set(gca, 'TickLength', [0 0]); % Remove tick marks
%set(gca, 'XColor', [1 1 1], 'YColor', [1 1 1]); % Make axis lines white (invisible on white background)
box off
% Add panel label A
text(-0.05, 1.05, 'A', 'Units', 'normalized', 'FontSize', 20, 'FontWeight', 'bold', 'FontName', 'Arial');
% Pin subplot A position so rotated tick labels don't compress B tiles
drawnow;
ax_A.Position = ax_A.Position;

for i = 1:17
nexttile()
pIdx = find(contains(modelCfg.fitParamNames,pNames(i)));

% Fill NaN values with neighboring values for EEGFitUnRes
tmpEEG = EEGFitUnRes(:,pIdx);
tmpEEG_5th = EEGFitUnRes_5th(:,pIdx);
tmpEEG_95th = EEGFitUnRes_95th(:,pIdx);
originalEEG = tmpEEG; % Keep original to avoid propagation
originalEEG_5th = tmpEEG_5th;
originalEEG_95th = tmpEEG_95th;
nanIdx = find(isnan(tmpEEG) | isnan(tmpEEG_5th) | isnan(tmpEEG_95th));
for j = 1:length(nanIdx)
    if nanIdx(j) > 1 && ~isnan(originalEEG(nanIdx(j)-1)) && ~isnan(originalEEG_5th(nanIdx(j)-1)) && ~isnan(originalEEG_95th(nanIdx(j)-1))
        tmpEEG(nanIdx(j)) = originalEEG(nanIdx(j)-1);
        tmpEEG_5th(nanIdx(j)) = originalEEG_5th(nanIdx(j)-1);
        tmpEEG_95th(nanIdx(j)) = originalEEG_95th(nanIdx(j)-1);
    elseif nanIdx(j) < length(tmpEEG) && ~isnan(originalEEG(nanIdx(j)+1)) && ~isnan(originalEEG_5th(nanIdx(j)+1)) && ~isnan(originalEEG_95th(nanIdx(j)+1))
        tmpEEG(nanIdx(j)) = originalEEG(nanIdx(j)+1);
        tmpEEG_5th(nanIdx(j)) = originalEEG_5th(nanIdx(j)+1);
        tmpEEG_95th(nanIdx(j)) = originalEEG_95th(nanIdx(j)+1);
    end
end

% Fill NaN values with neighboring values for BOLDFitUnRes  
tmpBOLD = BOLDFitUnRes(:,pIdx);
tmpBOLD_5th = BOLDFitUnRes_5th(:,pIdx);
tmpBOLD_95th = BOLDFitUnRes_95th(:,pIdx);
originalBOLD = tmpBOLD; % Keep original to avoid propagation
originalBOLD_5th = tmpBOLD_5th;
originalBOLD_95th = tmpBOLD_95th;
nanIdx = find(isnan(tmpBOLD) | isnan(tmpBOLD_5th) | isnan(tmpBOLD_95th));
for j = 1:length(nanIdx)
    if nanIdx(j) > 1 && ~isnan(originalBOLD(nanIdx(j)-1)) && ~isnan(originalBOLD_5th(nanIdx(j)-1)) && ~isnan(originalBOLD_95th(nanIdx(j)-1))
        tmpBOLD(nanIdx(j)) = originalBOLD(nanIdx(j)-1);
        tmpBOLD_5th(nanIdx(j)) = originalBOLD_5th(nanIdx(j)-1);
        tmpBOLD_95th(nanIdx(j)) = originalBOLD_95th(nanIdx(j)-1);
    elseif nanIdx(j) < length(tmpBOLD) && ~isnan(originalBOLD(nanIdx(j)+1)) && ~isnan(originalBOLD_5th(nanIdx(j)+1)) && ~isnan(originalBOLD_95th(nanIdx(j)+1))
        tmpBOLD(nanIdx(j)) = originalBOLD(nanIdx(j)+1);
        tmpBOLD_5th(nanIdx(j)) = originalBOLD_5th(nanIdx(j)+1);
        tmpBOLD_95th(nanIdx(j)) = originalBOLD_95th(nanIdx(j)+1);
    end
end

tmpRelAlpha = relAlphaFitUnRes(:,pIdx);
tmpRelAlpha_5th = relAlphaFitUnRes_5th(:,pIdx);
tmpRelAlpha_95th = relAlphaFitUnRes_95th(:,pIdx);
tmpRelAlpha(tmpRelAlpha==0) = nan;
tmpRelAlpha_5th(tmpRelAlpha_5th==0) = nan;
tmpRelAlpha_95th(tmpRelAlpha_95th==0) = nan;

% Fill NaN values with neighboring values for tmpRelAlpha
originalRelAlpha = tmpRelAlpha; % Keep original to avoid propagation
originalRelAlpha_5th = tmpRelAlpha_5th;
originalRelAlpha_95th = tmpRelAlpha_95th;
nanIdx = find(isnan(tmpRelAlpha) | isnan(tmpRelAlpha_5th) | isnan(tmpRelAlpha_95th));
for j = 1:length(nanIdx)
    if nanIdx(j) > 1 && ~isnan(originalRelAlpha(nanIdx(j)-1)) && ~isnan(originalRelAlpha_5th(nanIdx(j)-1)) && ~isnan(originalRelAlpha_95th(nanIdx(j)-1))
        tmpRelAlpha(nanIdx(j)) = originalRelAlpha(nanIdx(j)-1);
        tmpRelAlpha_5th(nanIdx(j)) = originalRelAlpha_5th(nanIdx(j)-1);
        tmpRelAlpha_95th(nanIdx(j)) = originalRelAlpha_95th(nanIdx(j)-1);
    elseif nanIdx(j) < length(tmpRelAlpha) && ~isnan(originalRelAlpha(nanIdx(j)+1)) && ~isnan(originalRelAlpha_5th(nanIdx(j)+1)) && ~isnan(originalRelAlpha_95th(nanIdx(j)+1))
        tmpRelAlpha(nanIdx(j)) = originalRelAlpha(nanIdx(j)+1);
        tmpRelAlpha_5th(nanIdx(j)) = originalRelAlpha_5th(nanIdx(j)+1);
        tmpRelAlpha_95th(nanIdx(j)) = originalRelAlpha_95th(nanIdx(j)+1);
    end
end

% Get default colors for consistency
ax = gca;
defaultColors = ax.ColorOrder;
% Change EEG color to brown
defaultColors(2,:) = [0.6 0.3 0.1]; % Brown color for EEG (now position 2)

% Plot shaded areas for percentiles first (background)
x_vals = SingleParamRanges(pIdx,:);

% Only plot shaded area if we have valid percentile data - BOLD first
validBOLD = ~isnan(tmpBOLD_5th) & ~isnan(tmpBOLD_95th) & ~isnan(tmpBOLD);
if sum(validBOLD) > 1
    try
        x_valid = x_vals(validBOLD);
        fill([x_valid, fliplr(x_valid)], [tmpBOLD_5th(validBOLD)', fliplr(tmpBOLD_95th(validBOLD)')], defaultColors(1,:), 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        hold on
    catch
        % Skip if fill fails
    end
end

% EEG second
validEEG = ~isnan(tmpEEG_5th) & ~isnan(tmpEEG_95th) & ~isnan(tmpEEG);
if sum(validEEG) > 1
    try
        x_valid = x_vals(validEEG);
        fill([x_valid, fliplr(x_valid)], [tmpEEG_5th(validEEG)', fliplr(tmpEEG_95th(validEEG)')], defaultColors(2,:), 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        hold on
    catch
        % Skip if fill fails
    end
end

% RelAlpha third
validRelAlpha = ~isnan(tmpRelAlpha_5th) & ~isnan(tmpRelAlpha_95th) & ~isnan(tmpRelAlpha);
if sum(validRelAlpha) > 1
    try
        x_valid = x_vals(validRelAlpha);
        fill([x_valid, fliplr(x_valid)], [tmpRelAlpha_5th(validRelAlpha)', fliplr(tmpRelAlpha_95th(validRelAlpha)')], defaultColors(3,:), 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        hold on
    catch
        % Skip if fill fails
    end
end

% Plot mean lines on top with updated order: BOLD, EEG, RelAlpha
plot(SingleParamRanges(pIdx,:),tmpBOLD,'Color',defaultColors(1,:),'LineWidth',2)
hold on

if i == 17  % Only show labels on the last plot
    ylabel("Pearson's R (-)")
    xlabel("Parameter value (-)")
end
hold on
plot(SingleParamRanges(pIdx,:),tmpEEG,'Color',defaultColors(2,:),'LineWidth',2)
plot(SingleParamRanges(pIdx,:),tmpRelAlpha,'Color',defaultColors(3,:),'LineWidth',2)
title(pNamesDisplay(i))
plot([modelCfg.fitParams(pIdx) modelCfg.fitParams(pIdx)],[-1 1],'k',LineWidth=2);

tmpLimits = [tmpEEG,tmpBOLD,tmpRelAlpha];
ylim([min(tmpLimits-.1,[],'all') 1])

xlimits = ~all(isnan(tmpLimits),2);
xlimits = SingleParamRanges(pIdx,xlimits);
xlim([min(xlimits) max(xlimits)])

box off

% Add panel label B for the first sensitivity curve plot - AFTER all plotting
if i == 1
    text(-0.37, 1.1, 'B', 'Units', 'normalized', 'FontSize', 20, 'FontWeight', 'bold', 'FontName', 'Arial', 'Color', 'black');
end


end

% Add legend in a separate tile
nexttile()
% Create invisible dummy plots for legend with custom colors - new order: BOLD, EEG, RelAlpha
h1 = plot(NaN, NaN, 'LineWidth', 2); % Default color for BOLD FC (position 1)
hold on
h2 = plot(NaN, NaN, 'Color', [0.6 0.3 0.1], 'LineWidth', 2); % Brown for EEG (position 2)
h3 = plot(NaN, NaN, 'LineWidth', 2); % Default color for Relative Alpha (position 3)
lgd = legend([h1, h2, h3], {'BOLD FC', 'EEG spectra', 'Relative Alpha'}, 'FontSize', 11, 'Location', 'best');
set(lgd, 'FontName', 'Arial');  % Explicitly set legend font
axis off % Hide axes for legend tile

%%
print(fullfile(FIGURES_DIR, 'Figure_sobol_manuscript'),'-r300','-dpng')
close all
