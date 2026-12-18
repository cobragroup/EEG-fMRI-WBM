% run_ga.m — genetic-algorithm fit of the 27 model parameters (the paper's fit, gaFitOutput.mat).
% Original script: WBM_WC_8pop_AAL_ga_28param_1MAD_fitBOLD_EEG_relAlpha.m (run 2025-04-24), with paths
% through config.m, the default configuration from model/modelCfgDefaults.m (identical to the
% script's own modelCfgDefaults(), checked by tests/test_model.m) and the group-level relative alpha
% from data/empirical. The model is the pure-MATLAB implementation in model/matlab_reference.
% Fitness: weighted sum of the EEG spectrum fit, the BOLD FC fit and the relative-alpha map fit
% (precision weights 1/MAD), see fitFC() below. Population 200, at most 400 generations; the paper's run
% was stopped by hand at a plateau after 53 generations. Every fitness evaluation simulates 600 s
% (modelCfgDefaults) and analyses samples 20000:end-5000, i.e. without the first 20 s and the last 5 s.
% The 120-s simulation after the GA only produces the example time series stored in gaFitOutput.mat.
% The paper's run also varied one extra value (position 16 of its 28-entry vectors, a weight on the PV
% populations in the EEG readout), which had no effect on the simulations because the EEG is read out
% from the PYR populations. This script searches the 27 model parameters.
% SEED: none. The GA ran with UseParallel = true and without rng, so a rerun gives a different
% population; the paper's result is data/model/modelCfg.mat (fitParams, population, populationScores).
% Output: results/sim/ga/<AnalysisName>/gaFitOutput.mat
%% Whole brain model fitting
% AAL brain areas model - average EEG and BOLD features

%% Load all data
clc;clear;close;
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'config.m'))
gaDir = fullfile(RESULT_DIR, 'sim', 'ga'); if ~exist(gaDir, 'dir'), mkdir(gaDir); end
diary(fullfile(gaDir, 'matlab_diary'))

addpath(fullfile(BASE_DIR, 'model')); addpath(fullfile(BASE_DIR, 'model', 'matlab_reference'));
assert(contains(which('WBM_WC_8pop'), 'matlab_reference'), 'pure-MATLAB model not first on the path');
%% Evaluation funtion
f = @fitFC;

A = [];
b = [];
Aeq = [];
beq = [];
lb = [0 0 0 0 0 0 -4 .1 0.005 0.005 0.005 0.005 0 0 0 0 0 0 0 0 0 0 0 0 0 0.1 0];
ub = [200 20 20 20 20 10 4 5 0.05 0.05 0.05 0.05 20 20 20 1 1 1 1 1 1 1 1 1 1 10 10];

fitParamNames = {'gLoc', 'gCHLocE', 'gCHLocPV', 'gCHLocSST', 'gNet', 'IntASlope', ...
    'IntAOffset', 'DMat', 'tauE','tauPV','tauSST','tauVIP','sigma','gTh','gTh_CH',...
    'FFE','FFPV','FFSST','FFVIP','FFSI', 'FBE','FBPV','FBSST','FBVIP','FBSI','transSlope', 'transThresh'};


fitParamBounds = [lb;ub];

nonlcon = [];
intcon = [];
nGen = 400;
popSize = 200;


dt = datestr(now,'yyyymmdd_HHMM');
AnalysisName = ['WBM_' dt '_1hem_nGen_400_popSize_200_wfit_1MAD_28params_fitBOLD_EEG_relAlpha'];
ResultsFolder = fullfile(gaDir, AnalysisName);
mkdir(ResultsFolder)

options = optimoptions('ga','PlotFcn', @gaplotbestf,'Display','iter','MaxGenerations',nGen,'PopulationSize',popSize,...  
'UseParallel',true);

[x,fval,exitflag,output,population,scores] = ga(f,27,A,b,Aeq,beq,lb,ub,nonlcon,intcon,options);

%% Generate best fit time series
modelCfg = modelCfgDefaults();
bestIdx = find(scores==min(scores));

gLoc = population(bestIdx,1); % 150 def
gCHLocE = population(bestIdx,2); % .3 def - Scaling parameter for cortical hierarchy
gCHLocPV = population(bestIdx,3); % .3 def - Scaling parameter for cortical hierarchy
gCHLocSST = population(bestIdx,4); % .3 def - Scaling parameter for cortical hierarchy
gNet = population(bestIdx,5); % Scaling feed-forward connections
IntASlope = population(bestIdx,6);
IntAOffset = population(bestIdx,7);
DMat = floor(modelCfg.DMat.*population(bestIdx,8));
tau_vector = modelCfg.tau_vector;
tau_vector([1 5]) = population(bestIdx,9);
tau_vector([2 6]) = population(bestIdx,10);
tau_vector([3 7]) = population(bestIdx,11);
tau_vector([4 8]) = population(bestIdx,12);
sigma = population(bestIdx,13);
gTh = population(bestIdx,14);
gTh_CH = population(bestIdx,15);

FFTo([1 5]) = population(bestIdx,16);
FFTo([2 6]) = population(bestIdx,17);
FFTo([3 7]) = population(bestIdx,18);
FFTo([4 8]) = population(bestIdx,19);
FFTo(1:4) = FFTo(1:4).*population(bestIdx,20);
FFTo(5:8) = FFTo(5:8).*(1-population(bestIdx,20));
FFTo = FFTo./max(FFTo);
ThTo = FFTo;

FBTo([1 5]) = population(bestIdx,21);
FBTo([2 6]) = population(bestIdx,22);
FBTo([3 7]) = population(bestIdx,23);
FBTo([4 8]) = population(bestIdx,24);
FBTo(1:4) = FBTo(1:4).*population(bestIdx,25);
FBTo(5:8) = FBTo(5:8).*(1-population(bestIdx,25));
FBTo = FBTo./max(FBTo);




%simulation duration in seconds
duration = 120;
fitParams = x;

modelCfg.gLoc = gLoc;
modelCfg.gCHLocE=gCHLocE;
modelCfg.gCHLocPV=gCHLocPV;
modelCfg.gCHLocSST=gCHLocSST;
modelCfg.gNet=gNet;
modelCfg.IntASlope=IntASlope;
modelCfg.IntAOffset=IntAOffset;
modelCfg.duration = duration;   
modelCfg.DMat = DMat;
modelCfg.gDMat = population(bestIdx,8);
modelCfg.tau_vector = tau_vector;
modelCfg.sigma = sigma;
modelCfg.gTh = gTh;
modelCfg.gTh_CH = gTh_CH;
modelCfg.FFTo = FFTo;
modelCfg.FBTo = FBTo;
modelCfg.ThTo = ThTo;
modelCfg.transSlope = population(bestIdx,26);
modelCfg.transThresh = population(bestIdx,27);



[Rate,Time,EEG, BOLDReady]= WBM_WC_8pop(modelCfg);

modelCfg.fitParams = fitParams;
modelCfg.fitParamNames = fitParamNames;
modelCfg.fitParamBounds = fitParamBounds;
modelCfg.population = population;
modelCfg.populationScores = scores;

save(fullfile(ResultsFolder ,'gaFitOutput.mat'),'modelCfg','Rate','Time','EEG', 'BOLDReady')


print(fullfile(ResultsFolder,'gaFitPerformance.png'),'-r300','-dpng')


close all
diary off

%% Functions

function y = fitFC(x)

modelCfg = modelCfgDefaults();
%gLoc, gCHLocE, gCHLocPV, gCHLocSST, gNet, IntASlope, IntAOffset, DMat,
%tauE,tauPV,tauSST,tauVIP,sigma,gTh,gTh_CH

gLoc = x(1); % 150 def
gCHLocE = x(2); % .3 def - Scaling parameter for cortical hierarchy
gCHLocPV = x(3); % 
gCHLocSST = x(4); % 
gNet = x(5);
IntASlope = x(6);
IntAOffset = x(7);
gDMat = x(8);
sigma = x(13);
gTh = x(14);
gTh_CH = x(15);
% Target populations - NEW parameters
% FFTo; FBTo; ThTo
FFTo([1 5]) = x(16);
FFTo([2 6]) = x(17);
FFTo([3 7]) = x(18);
FFTo([4 8]) = x(19);
FFTo(1:4) = FFTo(1:4).*x(20);
FFTo(5:8) = FFTo(5:8).*(1-x(20));
FFTo = FFTo./max(FFTo);
ThTo = FFTo;

FBTo([1 5]) = x(21);
FBTo([2 6]) = x(22);
FBTo([3 7]) = x(23);
FBTo([4 8]) = x(24);
FBTo(1:4) = FBTo(1:4).*x(25);
FBTo(5:8) = FBTo(5:8).*(1-x(25));
FBTo = FBTo./max(FBTo);




modelCfg.gLoc = gLoc;
modelCfg.gCHLocE=gCHLocE;
modelCfg.gCHLocPV=gCHLocPV;
modelCfg.gCHLocSST=gCHLocSST;
modelCfg.gNet=gNet;
modelCfg.IntASlope=IntASlope;
modelCfg.IntAOffset=IntAOffset;
modelCfg.DMat = floor(modelCfg.DMat.*gDMat);
modelCfg.gDMat = gDMat;
modelCfg.tau_vector([1 5]) = x(9);
modelCfg.tau_vector([2 6]) = x(10);
modelCfg.tau_vector([3 7]) = x(11);
modelCfg.tau_vector([4 8]) = x(12);
modelCfg.sigma = sigma;
modelCfg.gTh = gTh;
modelCfg.gTh_CH = gTh_CH;
modelCfg.FFTo = FFTo;
modelCfg.FBTo = FBTo;
modelCfg.ThTo = ThTo;
modelCfg.transSlope = x(26);
modelCfg.transThresh = x(27);
%% Simulation part
[Rate,Time,EEG, BOLDReady]= WBM_WC_8pop(modelCfg);
if isempty(BOLDReady)
    y = 3;
    disp('Simulation exploded')
    return
end

%% Evaluate BOLD functional connectivity
BOLD = [];
for aIdx = 1:size(BOLDReady,1)
    y = squeeze(BOLDReady(aIdx,20000:end-5000))';
    y = normalize(y);
    BOLD(:,aIdx) = conv(y,modelCfg.hrf1000,'valid');
end

SimBOLDFC = corr(BOLD);


% Evaluate quality of FIT to BOLD FC
fitVal = corr([SimBOLDFC(logical(triu(ones(size(SimBOLDFC)),1)))...
    modelCfg.BOLD_FC_mean(logical(triu(ones(size(SimBOLDFC)),1)))]);
y = fitVal(1,2);

if isnan(y)
    y = 3;
    disp('Unable to compute BOLD FC fit')
    return
end

% disp(['Sim-Emp-FC-corr = ' num2str(y)])
y_BOLDFC = -y;

%% Evaluate EEG power spectra
EEG_powComp = EEG(:,20000:end-5000)';
EEG_powComp = normalize(EEG_powComp)';
% Fit to EEG spectra
[power,f,t]  = stft(EEG_powComp',1000,'Window',  hann(2000,"periodic"));
        power= abs(power).^2;
        power = squeeze(median(power,2));
power = power(f>1 & f<40,:);

EEGspectra =modelCfg.EEGspectra;

y_EEG = diag(corr(power,EEGspectra));
y_EEG = y_EEG(modelCfg.alphaMax_I);
y_EEG = mean(y_EEG);
if isnan(y_EEG)
    y = 3;
    disp('Unable to compute EEG spectra fit')
    return
end
% disp(['Sim-Emp-EEGSpectra-corr = ' num2str(y_EEG)])

y_EEG = -y_EEG;
% modelCfg.EEGspectra=
% modelCfg.f 


%% Evaluate EEG(alpha)-fMRI BOLD area-area correlation pattern 
try
    for j = 1:size(EEG,1)
        % disp(j)
        tmp = bandpass(EEG(j,:),[8 12],1000); % Filter to Alpha
        tmp = tmp(20000:end-5000); % Shorten for filter and simulation effects
tmp = normalize(abs(hilbert(tmp))); % Signal envelope
EEG_env(j,:) = tmp;
        tmp = conv(tmp,modelCfg.hrf1000,'valid');
        tmp = normalize(tmp');
        tmp = bandpass(resample(tmp,1,100),[0.008 .09],10);

        EEG_env_conv(j,:) = tmp;

        tmp = BOLDReady(j,:);
        tmp = tmp(20000:end-5000);
        tmp = conv(tmp,modelCfg.hrf1000,'valid');
        tmp = normalize(tmp');
        tmp = bandpass(resample(tmp,1,100),[0.008 .09],10);

        BOLD_conv(j,:) = tmp;
    end

SimReg2RegCorrBOLD_EEG =  corr(EEG_env_conv',BOLD_conv');
SimReg2RegCorrBOLD_EEG = diag(SimReg2RegCorrBOLD_EEG);
EmpLocEEGBOLD = diag(modelCfg.EmpCorr_EEGBOLD);
SimEmpLocEEGBOLDCorr = corr(SimReg2RegCorrBOLD_EEG,EmpLocEEGBOLD);
% SimReg2RegCorrBOLD_EEGdiag = SimReg2RegCorrBOLD_EEG(diag(modelCfg.EmpCorr_EEGBOLD)<-.02);
% SimReg2RegCorrBOLD_EEGdiag = mean(SimReg2RegCorrBOLD_EEGdiag);

y_EEG_BOLD = SimEmpLocEEGBOLDCorr;
if isnan(y_EEG_BOLD)
    y = 3;
    disp('Unable to compute EEG-BOLD correlation pattern fit.')
    return
end

y_EEG_BOLD = -y_EEG_BOLD;
catch
  y = 3;
    disp('Unable to compute EEG-BOLD correlation pattern fit. (try-catch')
    return
end

%% Evaluate EEG(alpha)-fMRI BOLD area-area correlation pattern 
try
    f_temp = f(f>1&f<40);
    aPow = 100*sum(power(f_temp>8 & f_temp<12,:))./sum(power);
    % resSim.aPow = aPow;
    % Load Empirical data relative power
    AALPicks = [1:70 79:90];
AALPicks = AALPicks(1:2:end); % 1 hemi
    load(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'data', 'empirical', 'EEG_AlphaPowRelBroad_mean.mat'));   % 90 x 1 group mean
    EEG_AlphaPowRelBroad = mean(EEG_AlphaPowRelBroad(AALPicks,:),2);
y_relAlpha = -corr(aPow',EEG_AlphaPowRelBroad);

if isnan(y_relAlpha)
    y = 3;
    disp('Unable to compute relative alpha spatial fit.')
    return
end
catch
 y = 3;
    disp('Unable to compute relative alpha spatial fit (try-catch')
    return

end




%% Merge all criterions together
% y = y_EEG + y_BOLDFC + y_EEG_BOLD;
eegMax = 0.95;
boldfcMax = 0.67;
eegboldMax = 0.66;
relAlphaMax = 0.87;
wVar = [18.2646 19.0248 3.6257];% 5.7622]; % Precision (1/MAD) weights
wVar = wVar./sum(wVar);
y = wVar(1)*y_EEG/eegMax + wVar(2)*y_BOLDFC/boldfcMax + wVar(3)*y_relAlpha/relAlphaMax;% + wVar(4)*y_EEG_BOLD/eegboldMax;
% y = y_EEG + .1*y_EEG_BOLD;
% y = y_EEG_BOLD;

    disp(['EEG=' num2str(-y_EEG) '|BOLD=' num2str(-y_BOLDFC) '|RelAlpha=' num2str(-y_relAlpha) '|EEGBOLD=' num2str(-y_EEG_BOLD)])


end
