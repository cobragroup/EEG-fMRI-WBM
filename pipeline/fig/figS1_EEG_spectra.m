% figS1_EEG_spectra.m — Fig S1: mean simulated EEG spectrum for every step of every parameter sweep.
% Output: results/figures/EEG_spectra_supp.png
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

%% Visualize power changes

% Parameter display name map (math symbols, TeX notation)
paramNameMapSpec = containers.Map(...
    {'gLoc','gCHLocE','gCHLocPV','gCHLocSST','gNet','IntASlope','IntAOffset','DMat',...
     'tauE','tauPV','tauSST','tauVIP','sigma','gTh','gTh_CH',...
     'FFE','FFPV','FFSST','FFVIP','FFSI','FBE','FBPV','FBSST','FBVIP','FBSI',...
     'transSlope','transThresh'},...
    {'g_{loc}','g^{PYR}_{ch}','g^{PV}_{ch}','g^{SST}_{ch}','g_{net}','f_{sig}','o_{sig}','d',...
     '\tau_{PYR}','\tau_{PV}','\tau_{SST}','\tau_{VIP}','\sigma','g_{th}','g^{ch}_{th}',...
     'w^{PYR}_{FF}','w^{PV}_{FF}','w^{SST}_{FF}','w^{VIP}_{FF}','w^{SI}_{FF}',...
     'w^{PYR}_{FB}','w^{PV}_{FB}','w^{SST}_{FB}','w^{VIP}_{FB}','w^{SI}_{FB}',...
     'k','l'});
fitParamNamesDisplay_spec = cellfun(@(s) paramNameMapSpec(s), modelCfg.fitParamNames, 'UniformOutput', false);

% Visualize power changes for each parameter sweep
close all
powerAllVal = powerAllUn(:,:,1); % Extract power values for the first simulation set

% Reshape to [frequency x parameter sweep steps x parameters]
powerAllVal = reshape(powerAllVal,[],nStepsParam,nParams);

figure('units','normalized','outerposition',[0 0 1 1])
colors = parula(nStepsParam); % Use parula colormap with exact number of steps

tiledlayout(7, 4)
for p = 1:nParams
    nexttile()
    % Plot power spectra for each parameter sweep step with colors
    hold on
    for i = 1:nStepsParam
        plot(modelCfg.f, powerAllVal(:,i,p), 'LineWidth', 1, 'Color', colors(i,:))
    end
    hold off
    
    xticks([5 10 20 40])
    ax = gca;
    ax.FontSize = 8;
    title(fitParamNamesDisplay_spec{p}, 'FontSize', 12, 'FontWeight', 'bold', 'Interpreter', 'tex')
    
    % Add labels for the last subplot
    if p == nParams
        xlabel('Frequency (Hz)', 'FontSize', 12)
        ylabel('Power (-)', 'FontSize', 12)
    end
    
    % Add colormap for this subplot
    colormap(ax, parula)
    cb = colorbar(ax, 'Location', 'eastoutside');
    cb.Ticks = linspace(0, 1, min(5, nStepsParam)); % Show max 5 tick marks
    % Map colorbar ticks to actual parameter values
    tick_indices = round(linspace(1, nStepsParam, length(cb.Ticks)));
    cb.TickLabels = arrayfun(@(x) sprintf('%.2g', SingleParamRanges(p,x)), tick_indices, 'UniformOutput', false);
    cb.FontSize = 6;
    % Set colorbar limits to match the parameter value range
    caxis(ax, [0 1]); % Normalized range for colormap
    
    % Add label to colorbar for the last subplot
    if p == nParams
        ylabel(cb, 'Parameter value (-)', 'FontSize', 10)
    end
end

% Save the figure
print(fullfile(FIGURES_DIR, 'EEG_spectra_supp'), '-r300', '-dpng')
