% run_optimum_runs.m — repeated simulations at the fitted parameters (GroupAllVals, model insights).
% Port of forwardSim() in the evaluation script that produced the paper's 200 runs, without the
% diagnostic plots and without the scalp-EEG forward projection and back-projection (they need
% subject-level forward-model files that are not distributed, and no result of the paper uses them).
% The model is the pure-MATLAB implementation (model/matlab_reference), as in the original runs.
%
% SEED: the paper's 200 runs were not seeded, so they cannot be regenerated bit by bit. Here run s
% is seeded with rng(8e6 + s, 'twister'), so new runs are reproducible; they agree with the paper's
% runs in distribution, not value by value.
%
% Usage: OPT_RUNS="1:200" matlab -batch "run('pipeline/sim/optimum_runs/run_optimum_runs.m')"
% Output: results/sim/optimum_runs/simulation_<s>/resSim.mat
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'config.m'))
addpath(fullfile(BASE_DIR, 'model', 'matlab_reference'));
assert(contains(which('WBM_WC_8pop'), 'matlab_reference'), 'pure-MATLAB model not first on the path');
runs = eval(getenv('OPT_RUNS')); if isempty(runs), runs = 1:200; end
M = load(fullfile(MODEL_DIR, 'modelCfg.mat')); modelCfg = M.modelCfg;
outRoot = fullfile(RESULT_DIR, 'sim', 'optimum_runs');
for s = runs
    simFolder = fullfile(outRoot, ['simulation_' num2str(s)]);
    if ~exist(simFolder, 'dir'), mkdir(simFolder); end
    rng(8e6 + s, 'twister');
    forwardSim(simFolder, modelCfg);
end

function [] = forwardSim(simFolder,modelCfg)
    %% Simulate 600 s at the fitted parameters
    modelCfg.duration  = 600;
    [Rate,Time,EEG, BOLDReady]= WBM_WC_8pop(modelCfg);

    resSim.Rate = Rate;
    resSim.Time = Time;
    resSim.EEG = EEG;
    resSim.BOLDReady = BOLDReady;

    %% BOLD FC and its fit to the empirical FC
    BOLD = [];
    for aIdx = 1:size(BOLDReady,1)
        y = squeeze(BOLDReady(aIdx,10000:end-5000))';
        y = normalize(y);
        BOLD(:,aIdx) = normalize(conv(y,modelCfg.hrf1000,'valid')); %#ok<AGROW>
    end
    SimBOLDFC = corr(BOLD);
    SimEmpFCCorr  = corr([SimBOLDFC(logical(triu(ones(size(SimBOLDFC)),1)))...
        modelCfg.BOLD_FC_mean(logical(triu(ones(size(SimBOLDFC)),1)))]);
    SimEmpFCCorr = SimEmpFCCorr(1,2);
    SimBOLDFC(logical(eye(size(SimBOLDFC)))) = 0;
    resSim.SimBOLDFC = SimBOLDFC;
    resSim.SimEmpFCCorr = SimEmpFCCorr;

    %% EEG spectra and relative alpha power (EEG cropped from sample 10000, as in the original)
    EEG = EEG(:,10000:end);
    BOLDReady = BOLDReady(:,10000:end);
    resSim.EEG = EEG;
    resSim.BOLDReady = BOLDReady;
    [power,f,~]  = stft(EEG',1000,'Window',  hann(2000,"periodic"));
    power= abs(power).^2;
    power = squeeze(median(power,2));
    resSim.power = power;
    resSim.f = f;
    aPow = 100*sum(power(f>8 & f<12,:))./sum(power(f>1 & f<40,:));
    resSim.aPow = aPow;

    %% Alpha envelope - BOLD coupling (signals already cropped once above, cropped again here as in the original)
    EEG_env_conv= [];
    BOLD_conv = [];
    for i = 1:size(EEG,1)
        tmp = bandpass(EEG(i,:),[8 12],1000);
        tmp = tmp(10000:end-5000);
        tmp = conv(normalize(abs(hilbert(tmp))),modelCfg.hrf1000,'valid');
        tmp = normalize(tmp');
        tmp = bandpass(resample(tmp,1,100),[0.008 .09],10);
        EEG_env_conv(i,:) = tmp; %#ok<AGROW>

        tmp = BOLDReady(i,:);
        tmp = tmp(10000:end-5000);
        tmp = conv(tmp,modelCfg.hrf1000,'valid');
        tmp = normalize(tmp');
        tmp = bandpass(resample(tmp,1,100),[0.008 .09],10);
        BOLD_conv(i,:) = tmp; %#ok<AGROW>
    end
    resSim.EEG_env_conv = EEG_env_conv;
    resSim.BOLD_conv = BOLD_conv;
    BOLD_EEG_corr = corr(BOLD_conv',EEG_env_conv');
    resSim.BOLD_EEG_corr = diag(BOLD_EEG_corr);

    save([simFolder filesep 'resSim.mat' ],'resSim')
end
