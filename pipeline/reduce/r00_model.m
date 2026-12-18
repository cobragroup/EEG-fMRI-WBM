% r00_model.m — model configuration and fitted parameters for data/model/.
% Extracts modelCfg from the genetic-algorithm output (gaFitOutput.mat, 324 MB with example time
% series) without the time series. modelCfg holds the model constants, the group-level fit targets,
% the 27 fitted parameters (fitParams, fitParamNames, fitParamBounds) and the final GA population.
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
if isempty(RAW_DIR), error('Set WBM_RAW_ROOT to the original project folder.'); end
RES = fullfile(RAW_DIR, 'results', 'WBM_20250424_2306_1hem_nGen_400_popSize_200_wfit_1MAD_28params_fitBOLD_EEG_relAlpha');
S = load(fullfile(RES, 'gaFitOutput.mat'), 'modelCfg');
modelCfg = S.modelCfg;
% The optimization also varied one extra value, at position 16 of its 28-entry vectors: a weight on the
% PV populations in the EEG readout. The EEG is read out from the PYR populations, so the value had no
% effect on the simulations; it is not a model parameter and is left out here (27 parameters).
modelCfg.fitParams(16) = []; modelCfg.fitParamNames(16) = []; modelCfg.fitParamBounds(:,16) = [];
modelCfg.population(:,16) = [];
if isfield(modelCfg, 'somDip'), modelCfg = rmfield(modelCfg, 'somDip'); end
save(fullfile(MODEL_DIR, 'modelCfg.mat'), 'modelCfg', '-v7');
fprintf('wrote data/model/modelCfg.mat\n');
