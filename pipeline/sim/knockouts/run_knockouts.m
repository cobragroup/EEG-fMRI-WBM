% run_knockouts.m — knockout simulations (Fig 5): one connection or one model component switched off.
% Simulation part of WBM_WC_8pop_AAL_ga_16param_fitEEGspectrum_BOLD_turn_off_custom.m (Knock_out_2025),
% with paths through config.m; the plotting part of that script is pipeline/fig (Fig 5).
% Blocks: local connections one by one (and layer-grouped, by input row, by output column),
% feedforward, feedback and thalamic targets one by one (and layer-grouped), structural connectivity,
% delays, and the T1w/T2w gradient at each site (CH_E, CH_PV, CH_SST, CH_TH). 10 runs of 600 s per
% knockout; the fits are evaluated by evalFitness.m on samples 10000-590000.
% Model: WBM_WC_8pop_knockout.m (the pure-MATLAB model with switches
% popDown / LocConDown / ...). Reference spectrum: mean EEG spectrum of the 200 runs at the fitted
% parameters (data/derived/model/knockout_reference.mat, from GroupAllVals.mat).
% SEED: the paper's knockout runs were not seeded. Here run k of every block starts with
% rng(4e6 + k, 'twister'), so new runs are reproducible; they agree with the paper's runs in
% distribution, not value by value.
% Output: results/sim/knockouts/<block>/FitRes_<k>.mat
clc;clear;close;

% Load fitted model
nSims = 10;

run(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'config.m'))
addpath(fileparts(mfilename('fullpath')));
resultsFolder = fullfile(RESULT_DIR, 'sim', 'knockouts'); if ~exist(resultsFolder, 'dir'), mkdir(resultsFolder); end
cd(resultsFolder);   % the blocks write <block>/FitRes_<k>.mat relative to this folder

    load(fullfile(MODEL_DIR,'modelCfg.mat'))
modelCfgOrig = modelCfg;
    AALPicks = [1:70 79:90];
    AALPicks = AALPicks(1:2:end);
timeStart = 10000;
timeEnd = 590000;
    duration = 600;

%% Run a quick dummy simulation to get reference spectrum
disp('Running dummy simulation to prepare reference spectrum...')
modelCfg = modelCfgOrig;
modelCfg.duration = 120; % not used: every knockout loop below sets modelCfg.duration = duration (600 s)
modelCfg.popDown = logical(zeros(328,1));
modelCfg.LocConDown = ones(size(modelCfg.CLoc));
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll] = WBM_WC_8pop_knockout(modelCfg);
[~,~,~,~,~,~,~,f_mask] = evalFitness(EEG,BOLDReady,modelCfg,10000,110000);

% Load group analysis reference spectrum
Ref = load(fullfile(DERIVED_DIR, 'model', 'knockout_reference.mat'), 'refSpectrum');
% mean over the 200 runs at the fitted parameters of EEGpowerAll (freq bins x 41 areas x 200)
refSpectrum = Ref.refSpectrum;

% Prepare reference spectrum using f_mask from dummy simulation
if ~isempty(f_mask)
    refSpectrum_filtered = refSpectrum(f_mask, :);
    refSpectrumOcc = mean(refSpectrum_filtered(:, modelCfg.alphaMax_I), 2);
    norm_factor_ref = max(refSpectrumOcc);
    refSpectrumOcc_norm = refSpectrumOcc / norm_factor_ref;
    disp('Reference spectrum prepared successfully.')
else
    error('Dummy simulation failed to produce valid f_mask');
end

%% Go through 1-by-1 local connectivity matrix
refSpectrumPrepared = true; % Reference spectrum is now ready
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
y_BOLDAll = [];
y_EEGAll = [];
y_relAlphaAll = [];
aPowAll = []; powerOccAll = [];SimBOLDFCAll=[];
for i = 1:size(modelCfg.CLoc,1)
for j = 1:size(modelCfg.CLoc,2)
    disp([num2str(i) '-' num2str(j)])
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
     modelCfg.popDown = logical(zeros(328,1));
modelCfg.LocConDown = ones(size(modelCfg.CLoc));
modelCfg.LocConDown(i,j) = 0;
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);

[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll(i,j) = nan;
else
    y_BOLDAll(i,j) = y_BOLD;
end

if isempty(y_EEG)
    y_EEGAll(i,j) = nan;
else
    y_EEGAll(i,j) = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll(i,j) = nan;
else
    y_relAlphaAll(i,j) = y_relAlpha;
end


end
end

outFolder = 'LocC_1_by_1';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')

end

%% Turn down 1-by-1 joint layers
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
y_BOLDAll = [];
y_EEGAll = [];
y_relAlphaAll = [];
aPowAll = []; powerOccAll = [];SimBOLDFCAll=[];

for i = 1:size(modelCfg.CLoc,1)/2
for j = 1:size(modelCfg.CLoc,2)/2
    disp([num2str(i) '-' num2str(j)])
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
     modelCfg.popDown = logical(zeros(328,1));
modelCfg.LocConDown = ones(size(modelCfg.CLoc));
modelCfg.LocConDown(i,j) = 0;
modelCfg.LocConDown(i+4,j+4) = 0;
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);
[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll(i,j) = nan;
else
    y_BOLDAll(i,j) = y_BOLD;
end

if isempty(y_EEG)
    y_EEGAll(i,j) = nan;
else
    y_EEGAll(i,j) = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll(i,j) = nan;
else
    y_relAlphaAll(i,j) = y_relAlpha;

end
end
end
outFolder = 'LocC_1_by_1_layer_grouped';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')
end
%% Turn down 1-by-1 output from pop (column down)
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header

y_BOLDAll = [];
y_EEGAll = [];
y_relAlphaAll = [];
aPowAll = []; powerOccAll = [];SimBOLDFCAll=[];

for i = 1:size(modelCfg.CLoc,1)
    disp([num2str(i) '-' num2str(j)])
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
     modelCfg.popDown = logical(zeros(328,1));
modelCfg.LocConDown = ones(size(modelCfg.CLoc));
modelCfg.LocConDown(:,i) = 0;
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);
[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll(i) = nan;
else
    y_BOLDAll(i) = y_BOLD;
end

if isempty(y_EEG)
    y_EEGAll(i) = nan;
else
    y_EEGAll(i) = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll(i) = nan;
else
    y_relAlphaAll(i) = y_relAlpha;

end
end
outFolder = 'LocC_1_by_1_output_column';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')
end

%% Turn down 1-by-1 input to pop (row down)
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
y_BOLDAll = [];
y_EEGAll = [];
y_relAlphaAll = [];
aPowAll = []; powerOccAll = [];SimBOLDFCAll=[];

for i = 1:size(modelCfg.CLoc,1)
    disp([num2str(i) '-' num2str(j)])
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
     modelCfg.popDown = logical(zeros(328,1));
modelCfg.LocConDown = ones(size(modelCfg.CLoc));
modelCfg.LocConDown(i,:) = 0;
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);
[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll(i) = nan;
else
    y_BOLDAll(i) = y_BOLD;
end

if isempty(y_EEG)
    y_EEGAll(i) = nan;
else
    y_EEGAll(i) = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll(i) = nan;
else
    y_relAlphaAll(i) = y_relAlpha;

end

end

outFolder = 'LocC_1_by_1_input_row';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')

end




%% Turn down 1-by-1 output from pop (column down) - layer grouped
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
y_BOLDAll = [];
y_EEGAll = [];
y_relAlphaAll = [];
aPowAll = []; powerOccAll = [];SimBOLDFCAll=[];

for i = 1:size(modelCfg.CLoc,1)/2
    disp([num2str(i) '-' num2str(j)])
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
     modelCfg.popDown = logical(zeros(328,1));
modelCfg.LocConDown = ones(size(modelCfg.CLoc));
modelCfg.LocConDown(:,i) = 0;
modelCfg.LocConDown(:,i+4) = 0;
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);
[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll(i) = nan;
else
    y_BOLDAll(i) = y_BOLD;
end

if isempty(y_EEG)
    y_EEGAll(i) = nan;
else
    y_EEGAll(i) = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll(i) = nan;
else
    y_relAlphaAll(i) = y_relAlpha;

end

end

outFolder = 'LocC_1_by_1_output_column_layer_grouped';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')
end

%% Turn down 1-by-1 input to pop (row down) layer grouped
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
y_BOLDAll = [];
y_EEGAll = [];
y_relAlphaAll = [];
aPowAll = []; powerOccAll = [];SimBOLDFCAll=[];

for i = 1:size(modelCfg.CLoc,1)/2
    disp([num2str(i) '-' num2str(j)])
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
     modelCfg.popDown = logical(zeros(328,1));
modelCfg.LocConDown = ones(size(modelCfg.CLoc));
modelCfg.LocConDown(i,:) = 0;
modelCfg.LocConDown(i+4,:) = 0;
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);
[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll(i) = nan;
else
    y_BOLDAll(i) = y_BOLD;
end

if isempty(y_EEG)
    y_EEGAll(i) = nan;
else
    y_EEGAll(i) = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll(i) = nan;
else
    y_relAlphaAll(i) = y_relAlpha;

end

end

outFolder = 'LocC_1_by_1_input_row_layer_grouped';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')

end



%% Turn down FF to connections 1_by_1
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
y_BOLDAll = [];
y_EEGAll = [];
y_relAlphaAll = [];
aPowAll = []; powerOccAll = [];SimBOLDFCAll=[];

for i = 1:size(modelCfg.CLoc,1)
    disp([num2str(i)])
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
    modelCfg.LocConDown = ones(size(modelCfg.CLoc));

     modelCfg.popDown = logical(zeros(328,1));
modelCfg.FFTo(i) = 0;

[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);
[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll(i) = nan;
                SimBOLDFCAll(:,:,i) = nan;
    aPowAll(:,i) = nan;
    powerOccAll(:,i) = nan;
else
    y_BOLDAll(i) = y_BOLD;
    SimBOLDFCAll(:,:,i) = SimBOLDFC;
    aPowAll(:,i) = aPow(:);
    powerOccAll(:,i) = powerOcc;
end

if isempty(y_EEG)
    y_EEGAll(i) = nan;
else
    y_EEGAll(i) = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll(i) = nan;
else
    y_relAlphaAll(i) = y_relAlpha;

end

end

outFolder = 'Feedforward_1_by_1';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')
end

%% Turn down FF to connections 1_by_1 layer grouped
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
y_BOLDAll = [];
y_EEGAll = [];
y_relAlphaAll = [];
aPowAll = []; powerOccAll = [];SimBOLDFCAll=[];

for i = 1:size(modelCfg.CLoc,1)/2
    disp([num2str(i)])
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
    modelCfg.LocConDown = ones(size(modelCfg.CLoc));

     modelCfg.popDown = logical(zeros(328,1));
modelCfg.FFTo(i) = 0;
modelCfg.FFTo(i+4) = 0;
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);
[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll(i) = nan;
                SimBOLDFCAll(:,:,i) = nan;
    aPowAll(:,i) = nan;
    powerOccAll(:,i) = nan;
else
    y_BOLDAll(i) = y_BOLD;
        SimBOLDFCAll(:,:,i) = SimBOLDFC;
    aPowAll(:,i) = aPow(:);
    powerOccAll(:,i) = powerOcc;
end

if isempty(y_EEG)
    y_EEGAll(i) = nan;
else
    y_EEGAll(i) = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll(i) = nan;
else
    y_relAlphaAll(i) = y_relAlpha;

end

end

outFolder = 'Feedforward_1_by_1_layer_grouped';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')

end


%% Turn down FB to connections 1_by_1
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
y_BOLDAll = [];
y_EEGAll = [];
y_relAlphaAll = [];
aPowAll = []; powerOccAll = [];SimBOLDFCAll=[];

for i = 1:size(modelCfg.CLoc,1)
    disp([num2str(i)])
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
    modelCfg.LocConDown = ones(size(modelCfg.CLoc));

     modelCfg.popDown = logical(zeros(328,1));
modelCfg.FBTo(i) = 0;

[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);
[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll(i) = nan;
                SimBOLDFCAll(:,:,i) = nan;
    aPowAll(:,i) = nan;
    powerOccAll(:,i) = nan;
else
    y_BOLDAll(i) = y_BOLD;
            SimBOLDFCAll(:,:,i) = SimBOLDFC;
    aPowAll(:,i) = aPow(:);
    powerOccAll(:,i) = powerOcc;
end

if isempty(y_EEG)
    y_EEGAll(i) = nan;
else
    y_EEGAll(i) = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll(i) = nan;
else
    y_relAlphaAll(i) = y_relAlpha;

end

end

outFolder = 'Feedback_1_by_1';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')
end

%% Turn down FB to connections 1_by_1 layer grouped
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
y_BOLDAll = [];
y_EEGAll = [];
y_relAlphaAll = [];
aPowAll = []; powerOccAll = [];SimBOLDFCAll=[];

for i = 1:size(modelCfg.CLoc,1)/2
    disp([num2str(i)])
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
     modelCfg.popDown = logical(zeros(328,1));
     modelCfg.LocConDown = ones(size(modelCfg.CLoc));

modelCfg.FBTo(i) = 0;
modelCfg.FBTo(i+4) = 0;
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);
[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll(i) = nan;
                SimBOLDFCAll(:,:,i) = nan;
    aPowAll(:,i) = nan;
    powerOccAll(:,i) = nan;
else
    y_BOLDAll(i) = y_BOLD;
                SimBOLDFCAll(:,:,i) = SimBOLDFC;
    aPowAll(:,i) = aPow(:);
    powerOccAll(:,i) = powerOcc;
end

if isempty(y_EEG)
    y_EEGAll(i) = nan;
else
    y_EEGAll(i) = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll(i) = nan;
else
    y_relAlphaAll(i) = y_relAlpha;

end

end

outFolder = 'Feedback_1_by_1_layer_grouped';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')

end


%% Turn down Thalamus to connections 1_by_1
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
y_BOLDAll = [];
y_EEGAll = [];
y_relAlphaAll = [];
aPowAll = []; powerOccAll = [];SimBOLDFCAll=[];

for i = 1:size(modelCfg.CLoc,1)
    disp([num2str(i)])
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
    modelCfg.LocConDown = ones(size(modelCfg.CLoc));

     modelCfg.popDown = logical(zeros(328,1));
modelCfg.ThTo(i) = 0;

[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);
[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll(i) = nan;
                SimBOLDFCAll(:,:,i) = nan;
    aPowAll(:,i) = nan;
    powerOccAll(:,i) = nan;
else
    y_BOLDAll(i) = y_BOLD;
                SimBOLDFCAll(:,:,i) = SimBOLDFC;
    aPowAll(:,i) = aPow(:);
    powerOccAll(:,i) = powerOcc;
end

if isempty(y_EEG)
    y_EEGAll(i) = nan;
else
    y_EEGAll(i) = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll(i) = nan;
else
    y_relAlphaAll(i) = y_relAlpha;

end

end

outFolder = 'Thalamus_1_by_1';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')

end
%% Turn down Thalamus to connections 1_by_1 layer grouped
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
y_BOLDAll = [];
y_EEGAll = [];
y_relAlphaAll = [];
aPowAll = []; powerOccAll = [];SimBOLDFCAll=[];

for i = 1:size(modelCfg.CLoc,1)/2
    disp([num2str(i)])
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
    modelCfg.LocConDown = ones(size(modelCfg.CLoc));

     modelCfg.popDown = logical(zeros(328,1));
modelCfg.ThTo(i) = 0;
modelCfg.ThTo(i+4) = 0;
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);
[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll(i) = nan;
                SimBOLDFCAll(:,:,i) = nan;
    aPowAll(:,i) = nan;
    powerOccAll(:,i) = nan;
else
    y_BOLDAll(i) = y_BOLD;
                SimBOLDFCAll(:,:,i) = SimBOLDFC;
    aPowAll(:,i) = aPow(:);
    powerOccAll(:,i) = powerOcc;
end

if isempty(y_EEG)
    y_EEGAll(i) = nan;
else
    y_EEGAll(i) = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll(i) = nan;
else
    y_relAlphaAll(i) = y_relAlpha;

end

if isempty(SimBOLDFC)
    SimBOLDFCAll(:,:,i) = nan;
else
        SimBOLDFCAll(:,:,i) = SimBOLDFC;

end

if isempty(aPow)
    aPowAll(:,i) = nan;
else
        aPowAll(:,i) = aPow(:);
end

if isempty(powerOcc)
    powerOccAll(:,i) = nan;
else
        powerOccAll(:,i) = powerOcc(:);
end


end

outFolder = 'Thalamus_1_by_1_layer_grouped';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')

end










%% Turn down SC
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
     modelCfg.popDown = logical(zeros(328,1));
modelCfg.LocConDown = ones(size(modelCfg.CLoc));
modelCfg.SC  = zeros(size(modelCfg.SC));
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);

[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll = nan;
else
    y_BOLDAll= y_BOLD;
end

if isempty(y_EEG)
    y_EEGAll = nan;
else
    y_EEGAll = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll = nan;
else
    y_relAlphaAll = y_relAlpha;

end
aPowAll = aPow;
powerOccAll = powerOcc;
SimBOLDFCAll = SimBOLDFC;



outFolder = 'SC_down';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')

end



%% Turn down Delays
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
     modelCfg.popDown = logical(zeros(328,1));
modelCfg.LocConDown = ones(size(modelCfg.CLoc));
%     modelCfg.gCHLocE = 0;
%     modelCfg.gCHLocPV = 0;
%     modelCfg.gCHLocSST = 0;
%     modelCfg.gTh_CH = 0;
    modelCfg.DMat = zeros(size(modelCfg.DMat));
% modelCfg.SC  = zeros(size(modelCfg.SC));
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);

[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll = nan;
else
    y_BOLDAll= y_BOLD;
end

if isempty(y_EEG)
    y_EEGAll = nan;
else
    y_EEGAll = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll = nan;
else
    y_relAlphaAll = y_relAlpha;

end
aPowAll = aPow;
powerOccAll = powerOcc;
SimBOLDFCAll = SimBOLDFC;



outFolder = 'Delays_down';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')

end



%% Turn down CH E
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
     modelCfg.popDown = logical(zeros(328,1));
modelCfg.LocConDown = ones(size(modelCfg.CLoc));
    modelCfg.gCHLocE = 0;
%     modelCfg.gCHLocPV = 0;
%     modelCfg.gCHLocSST = 0;
%     modelCfg.gTh_CH = 0;
    % modelCfg.DMat = zeros(size(modelCfg.DMat));
% modelCfg.SC  = zeros(size(modelCfg.SC));
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);

[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll = nan;
else
    y_BOLDAll= y_BOLD;
end

if isempty(y_EEG)
    y_EEGAll = nan;
else
    y_EEGAll = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll = nan;
else
    y_relAlphaAll = y_relAlpha;

end

aPowAll = aPow;
powerOccAll = powerOcc;
SimBOLDFCAll = SimBOLDFC;

outFolder = 'CH_E_down';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')

end


%% Turn down CH PV
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
     modelCfg.popDown = logical(zeros(328,1));
modelCfg.LocConDown = ones(size(modelCfg.CLoc));
    % modelCfg.gCHLocE = 0;
    modelCfg.gCHLocPV = 0;
%     modelCfg.gCHLocSST = 0;
%     modelCfg.gTh_CH = 0;
    % modelCfg.DMat = zeros(size(modelCfg.DMat));
% modelCfg.SC  = zeros(size(modelCfg.SC));
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);

[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll = nan;
else
    y_BOLDAll= y_BOLD;
end

if isempty(y_EEG)
    y_EEGAll = nan;
else
    y_EEGAll = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll = nan;
else
    y_relAlphaAll = y_relAlpha;

end

outFolder = 'CH_PV_down';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')

end



%% Turn down CH SST
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
     modelCfg.popDown = logical(zeros(328,1));
modelCfg.LocConDown = ones(size(modelCfg.CLoc));
    % modelCfg.gCHLocE = 0;
    % modelCfg.gCHLocPV = 0;
    modelCfg.gCHLocSST = 0;
%     modelCfg.gTh_CH = 0;
    % modelCfg.DMat = zeros(size(modelCfg.DMat));
% modelCfg.SC  = zeros(size(modelCfg.SC));
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);

[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll = nan;
else
    y_BOLDAll= y_BOLD;
end

if isempty(y_EEG)
    y_EEGAll = nan;
else
    y_EEGAll = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll = nan;
else
    y_relAlphaAll = y_relAlpha;

end

outFolder = 'CH_SST_down';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')

end


%% Turn down CH TH
for k = 1:nSims
rng(4e6 + k, 'twister');   % added for reproducibility, see header
modelCfg = modelCfgOrig;
    modelCfg.duration  = duration;
     modelCfg.popDown = logical(zeros(328,1));
modelCfg.LocConDown = ones(size(modelCfg.CLoc));
    % modelCfg.gCHLocE = 0;
 %   modelCfg.gCHLocPV = 0;
%     modelCfg.gCHLocSST = 0;
     modelCfg.gTh_CH = 0;
    % modelCfg.DMat = zeros(size(modelCfg.DMat));
% modelCfg.SC  = zeros(size(modelCfg.SC));
[Rate,Time,EEG, BOLDReady,Net_I_FB_All,Net_I_FF_All,locIAll_All,CLocPAll]= WBM_WC_8pop_knockout(modelCfg);

[y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc]  = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd);

if isempty(y_BOLD)
y_BOLDAll = nan;
else
    y_BOLDAll= y_BOLD;
end

if isempty(y_EEG)
    y_EEGAll = nan;
else
    y_EEGAll = y_EEG;
end

if isempty(y_relAlpha)
    y_relAlphaAll = nan;
else
    y_relAlphaAll = y_relAlpha;

end

outFolder = 'CH_TH_down';
mkdir(outFolder)
save([outFolder filesep 'FitRes_' num2str(k) '.mat'],'y_BOLDAll','y_EEGAll','y_relAlphaAll','SimBOLDFCAll','aPowAll','powerOccAll')
end
