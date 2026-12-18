function [y_BOLD,y_EEG,SimBOLDFC,power,y_relAlpha,aPow,powerOcc,f_mask] = evalFitness(EEG,BOLDReady,modelCfg,timeStart,timeEnd)
% Evaluate BOLD functional connectivity
if isempty(BOLDReady)
    y_BOLD = [];
    y_EEG = [];
    SimBOLDFC = [];
    power = [];
    y_relAlpha = [];
    aPow=[];
    powerOcc = [];
    f_mask = [];
    disp('Simulation exploded')
    return
end

BOLD = [];
for aIdx = 1:size(BOLDReady,1)
    y = squeeze(BOLDReady(aIdx,timeStart:timeEnd))';
    y = normalize(y);
    BOLD(:,aIdx) = conv(y,modelCfg.hrf1000,'valid');
end

SimBOLDFC = corr(BOLD);

% Evaluate quality of FIT to BOLD FC
fitVal = corr([SimBOLDFC(logical(triu(ones(size(SimBOLDFC)),1)))...
    modelCfg.BOLD_FC_mean(logical(triu(ones(size(SimBOLDFC)),1)))]);
y_BOLD = fitVal(1,2);
if isnan(y_BOLD)
    y_BOLD = [];
    SimBOLDFC = [];
    y_EEG = [];
    power = [];
    y_relAlpha = [];
    aPow=[];
    powerOcc = [];
    f_mask = [];
    disp('Simulation exploded')
    return
end
%%
EEG_powComp = EEG(:,timeStart:timeEnd)';
EEG_powComp = normalize(EEG_powComp)';
% Fit to EEG spectra
[power,f,t]  = stft(EEG_powComp',1000,'Window',  hann(2000,"periodic"));
        power= abs(power).^2;
        power = squeeze(median(power,2));
% Filter power to 1-40 Hz and return the mask for reference spectrum filtering
f_mask = f>1 & f<40;
power = power(f_mask,:);

EEGspectra =modelCfg.EEGspectra;

y_EEG = diag(corr(power,EEGspectra));
y_EEG = y_EEG(modelCfg.alphaMax_I);
y_EEG = mean(y_EEG);
powerOcc = mean(power(:,modelCfg.alphaMax_I),2);
if isnan(y_EEG)
    y_EEG = [];
    power = [];
    y_relAlpha = [];
    aPow=[];
    powerOcc = [];
    f_mask = [];
    disp('Simulation exploded')
    return
end

%%
 % Use f_mask to get the filtered frequency vector for alpha power calculation
    f_filtered = f(f_mask);
    aPow = 100*sum(power(f_filtered>8 & f_filtered<12,:))./sum(power);
    % resSim.aPow = aPow;
    % Load Empirical data relative power
    AALPicks = [1:70 79:90];
AALPicks = AALPicks(1:2:end); % 1 hemi
    load(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'data', 'empirical', 'EEG_AlphaPowRelBroad_mean.mat'));   % 90 x 1 group mean
    EEG_AlphaPowRelBroad = mean(EEG_AlphaPowRelBroad(AALPicks,:),2);
y_relAlpha = corr(aPow',EEG_AlphaPowRelBroad);
if isnan(y_relAlpha)
    y_EEG = [];
    power = [];
    y_relAlpha = [];
    aPow=[];
    powerOcc = [];
    f_mask = [];
    disp('Simulation exploded')
    return
end



end
