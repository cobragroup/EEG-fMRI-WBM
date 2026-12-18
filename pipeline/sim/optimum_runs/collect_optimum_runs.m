% collect_optimum_runs.m — group files from the repeated runs at the fitted parameters.
% Aggregation loop of the evaluation script that wrote GroupAllVals.mat, without the scalp-EEG and
% back-projection fields (see run_optimum_runs.m), followed by the model-insight quantities
% (firing-rate statistics and spectra, feedforward/feedback input time series), as computed for
% model_insigths_data.mat in Figure_model_insights.m.
% Input:  results/sim/optimum_runs/simulation_<s>/resSim.mat
% Output: results/sim/optimum_runs/GroupAllVals.mat, results/sim/optimum_runs/model_insigths_data.mat
% The figure scripts read reduced versions of these files from data/derived (pipeline/reduce).
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'config.m'))
simRoot = fullfile(RESULT_DIR, 'sim', 'optimum_runs');
simsPath = dir(fullfile(simRoot, 'simulation_*'));
nSims = length(simsPath);

%% GroupAllVals
SimBOLDFC_group = []; SimEmpFCCorr_group = []; aPow_group = []; BOLD_EEG_corr_group = [];
EEGpowerAll = []; RatesPowerAll = []; InterAreaEEGBOLDCorr = [];
for i = 1:nSims
    disp(i)
    load(fullfile(simRoot, ['simulation_' num2str(i)], 'resSim.mat'))
    SimBOLDFC_group(:,:,i) = resSim.SimBOLDFC;
    SimEmpFCCorr_group(i) = resSim.SimEmpFCCorr;
    aPow_group(i,:) = resSim.aPow;
    BOLD_EEG_corr_group(i,:) = resSim.BOLD_EEG_corr;
    InterAreaEEGBOLDCorr(:,:,i) = corr(resSim.EEG_env_conv',resSim.BOLD_conv');

    % all areas power spectra (resSim.EEG is already cropped once; cropped again as in the original)
    EEG = resSim.EEG;
    EEG = EEG(:,10000:end);
    [EEGpower,f,t]  = stft(EEG',1000,'Window',  hann(2000,"periodic"));
    EEGpower= abs(EEGpower).^2;
    EEGpower = squeeze(median(EEGpower,2));
    EEGpowerAll(:,:,i) = EEGpower;

    for a = 1:size(resSim.Rate,1)
        ratesTemp = squeeze(resSim.Rate(a,:,10000:end));
        [RatesPower,f,t]  = stft(ratesTemp',1000,'Window',  hann(2000,"periodic"));
        RatesPower= abs(RatesPower).^2;
        RatesPower = squeeze(median(RatesPower,2));
        RatesPowerAll(a,:,:,i) = RatesPower;
    end
end
save(fullfile(simRoot, 'GroupAllVals.mat'), 'SimBOLDFC_group', 'SimEmpFCCorr_group', ...
    'aPow_group','BOLD_EEG_corr_group','InterAreaEEGBOLDCorr','EEGpowerAll','RatesPowerAll', '-v7.3')

%% Model insights
EEGpowerAll = []; RatesPowerAll = []; RatesMeanAll = []; RatesAllCorr = []; RatesSTDAll = [];
Net_I_FFCorrAll = []; Net_I_FBCorrAll = []; Net_I_FFMeanAll = []; Net_I_FBMeanAll = [];
Net_I_FFSTDAll = []; Net_I_FBSTDAll = []; NetPowerFF = []; NetPowerFB = [];
V = load(fullfile(DERIVED_DIR, 'model', 'variables_FFFB_computations.mat'));
DelMat = V.DelMat; scaling_matrix = V.scaling_matrix; FFMatrix = V.FFMatrix; FBMatrix = V.FBMatrix;
CHProxy = V.CHProxy; CLoc = V.CLoc; DMat = V.DMat;
for i = 1:nSims
    disp(i)
    load(fullfile(simRoot, ['simulation_' num2str(i)], 'resSim.mat'))

    % all areas power spectra
    EEG = resSim.EEG;
    EEG = EEG(:,10000:end);
    [EEGpower,f,t]  = stft(EEG',1000,'Window',  hann(2000,"periodic"));
    EEGpower= abs(EEGpower).^2;
    EEGpower = squeeze(median(EEGpower,2));
    EEGpowerAll(:,:,i) = EEGpower;

    RatesCorr = [];
    for a = 1:size(resSim.Rate,1)
        ratesTemp = squeeze(resSim.Rate(a,:,10000:end));
        RatesCorr = [RatesCorr ratesTemp']; %#ok<AGROW>
        RatesMeanAll(a,:,i) = mean(ratesTemp,2);
        RatesSTDAll(a,:,i) = std(ratesTemp,0,2);
        [RatesPower,f,t]  = stft(ratesTemp',1000,'Window',  hann(2000,"periodic"));
        RatesPower= abs(RatesPower).^2;
        RatesPower = squeeze(median(RatesPower,2));
        RatesPowerAll(a,:,:,i) = RatesPower;
    end
    RatesAllCorr(:,:,i) = corr(RatesCorr);

    % feedforward and feedback input time series
    ratesFFFB = permute(resSim.Rate, [2, 1, 3]);
    Net_I_FFAll = [];
    Net_I_FBAll = [];
    for t = 1:size(ratesFFFB,3)
        max_vals = max(t - DMat - 1, 0);
        DelIndAll = repmat(DelMat, [1, 1, length(CHProxy)]) + bsxfun(@times, scaling_matrix, reshape(max_vals, 1,  size(DMat, 1), length(CHProxy)));
        rateLagTempAll = ratesFFFB(DelIndAll);
        Net_I_FF = FFMatrix*rateLagTempAll(:);
        Net_I_FF = reshape(Net_I_FF,size(CLoc,1),length(CHProxy),length(CHProxy));
        Net_I_FF = squeeze(sum(Net_I_FF,2));
        Net_I_FFAll(:,t) = Net_I_FF(:);
        Net_I_FB = FBMatrix*rateLagTempAll(:);
        Net_I_FB = reshape(Net_I_FB,size(CLoc,1),length(CHProxy),length(CHProxy));
        Net_I_FB = squeeze(sum(Net_I_FB,2));
        Net_I_FBAll(:,t) = Net_I_FB(:);
    end
    Net_I_FFAll = Net_I_FFAll(:,10000:end);
    Net_I_FBAll = Net_I_FBAll(:,10000:end);

    Net_I_FFCorrAll(:,:,i) = corr(Net_I_FFAll');
    Net_I_FBCorrAll(:,:,i) = corr(Net_I_FBAll');
    Net_I_FFMeanAll(:,i) = mean(Net_I_FFAll,2);
    Net_I_FBMeanAll(:,i) = mean(Net_I_FBAll,2);
    Net_I_FFSTDAll(:,i) = std(Net_I_FFAll,0,2);
    Net_I_FBSTDAll(:,i) = std(Net_I_FBAll,0,2);

    [NetPower,f,t]  = stft(Net_I_FFAll',1000,'Window',  hann(2000,"periodic"));
    NetPower= abs(NetPower).^2;
    NetPowerFF(:,:,i) = squeeze(median(NetPower,2));
    [NetPower,f,t]  = stft(Net_I_FBAll',1000,'Window',  hann(2000,"periodic"));
    NetPower= abs(NetPower).^2;
    NetPowerFB(:,:,i) = squeeze(median(NetPower,2));
end
save(fullfile(simRoot, 'model_insigths_data.mat'), 'NetPowerFF','NetPowerFB','Net_I_FBSTDAll','Net_I_FFSTDAll', ...
    'Net_I_FBMeanAll','Net_I_FFMeanAll','Net_I_FBCorrAll','Net_I_FFCorrAll','RatesSTDAll','RatesMeanAll', ...
    'RatesAllCorr','RatesPowerAll','EEGpowerAll', '-v7.3')
