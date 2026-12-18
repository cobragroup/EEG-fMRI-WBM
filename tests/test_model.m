% test_model.m — checks that the model code and simulation inputs in the repository reproduce the
% paper's simulations.
%   1. modelCfgDefaults() + applyParams(fitted parameters) gives the fitted configuration stored by
%      the GA (data/model/modelCfg.mat) in every field the simulation uses.
%   2. pipeline/sim/sensitivity_sweep/make_grid.m regenerates data/derived/model/grid.mat exactly.
%   3. A 20-s simulation at the fitted parameters with rng(5e7 + 1, 'twister') (C MEX model) gives
%      the same firing rates, EEG and BOLD as the binary used for the paper's sweeps: SHA-256 of the
%      outputs against tests/reference/model_20s.txt. On another CPU or compiler the hashes can
%      differ; the summary values in the same file then show the size of the difference.
% Run from anywhere: matlab -batch "run('tests/test_model.m')"   (build the MEX first: model/build_mex.m)
run(fullfile(fileparts(mfilename('fullpath')), '..', 'config.m'))
addpath(fullfile(BASE_DIR, 'model'));
fail = 0;

%% 1. defaults + parameters = fitted configuration
M = load(fullfile(MODEL_DIR, 'modelCfg.mat')); fitted = M.modelCfg;
cfg = applyParams(modelCfgDefaults(), fitted.fitParams);
flds = {'gLoc','gCHLocE','gCHLocPV','gCHLocSST','gNet','IntASlope','IntAOffset','DMat','tau_vector','sigma', ...
        'gTh','gTh_CH','FFTo','FBTo','ThTo','transSlope','transThresh','CLoc','SC','CHProxy', ...
        'CHProxyDiff','FFFrom','FBFrom','dt','ds','r_init','hrf1000','alphaMax_I','BOLD_FC_mean','EEGspectra','f'};
bad = flds(~cellfun(@(f) isfield(fitted,f) && isequal(fitted.(f), cfg.(f)), flds));
if isempty(bad), fprintf('OK       defaults + fitted parameters = fitted configuration (%d fields)\n', numel(flds));
else, fprintf('DIFF     configuration fields: %s\n', strjoin(bad, ', ')); fail = 1; end

%% 2. sensitivity grid
G0 = load(fullfile(DERIVED_DIR, 'model', 'grid.mat'));
tmp = [tempname '.mat']; copyfile(fullfile(DERIVED_DIR, 'model', 'grid.mat'), tmp);
run(fullfile(BASE_DIR, 'pipeline', 'sim', 'sensitivity_sweep', 'make_grid.m'))
G1 = load(fullfile(DERIVED_DIR, 'model', 'grid.mat')); copyfile(tmp, fullfile(DERIVED_DIR, 'model', 'grid.mat')); delete(tmp);
if isequaln(G0, G1), fprintf('OK       grid.mat regenerated bit by bit\n'); else, fprintf('DIFF     grid.mat\n'); fail = 1; end

%% 3. reference simulation
assert(startsWith(which('wbm_inner_loop'), fullfile(BASE_DIR, 'model')), 'build the MEX first: run model/build_mex.m');
cfg.duration = 20;
rng(5e7 + 1, 'twister');
[r, ~, e, b] = WBM_WC_8pop(cfg);
ref = strtrim(splitlines(fileread(fullfile(BASE_DIR, 'tests', 'reference', 'model_20s.txt'))));
X = struct('rate', r, 'eeg', e, 'bold', b);
for nm = {'rate', 'eeg', 'bold'}
    v = double(X.(nm{1}));
    h = sha256(v);
    line = ref{startsWith(ref, [nm{1} ' '])};
    tok = strsplit(line);
    if strcmp(h, tok{2})
        fprintf('OK       %-4s identical to the paper binary\n', nm{1});
    else
        fprintf('DIFF     %-4s hash differs; mean %.15g (ref %s), max %.15g (ref %s)\n', nm{1}, mean(v(:)), tok{3}, max(v(:)), tok{4}); fail = 1;
    end
end
if fail, error('test_model: differences found'); end

function h = sha256(v)
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(v(:), 'uint8'));
h = sprintf('%02x', typecast(md.digest(), 'uint8'));
end
