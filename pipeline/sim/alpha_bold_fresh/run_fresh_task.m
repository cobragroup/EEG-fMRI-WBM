% run_fresh_task.m — one task of the fresh-seed alpha-BOLD sweep (Fig 4, Fig S2, alpha-BOLD numbers).
% Same 811 setups as the sensitivity sweep (data/derived/model/grid.mat), but every run has its own
% noise seed. data/derived/model/fresh_sweep_seeds.mat lists every run of the paper's analysis
% (138,400 runs: setup, rng_seed, ok); task t simulates rows 25*(t-1)+1 .. 25*t of that list
% (t = 1..5536).
% SEED: rng(rng_seed, 'twister') with the stored effective seed of each run (see
% pipeline/reduce/r10_model_seeds.py for how the seeds were assigned).
% Usage: FRESH_TASK=<t> matlab -batch "run('pipeline/sim/alpha_bold_fresh/run_fresh_task.m')"
%        (FRESH_MAXSEEDS=<n> limits the task to its first n runs, for a quick check)
% Output: results/sim/alpha_bold_fresh/fresh_<t>.mat (abmat, FC, aPow, spec, fBins, ok, rng_seed, setup)
t = str2double(getenv('FRESH_TASK')); assert(isfinite(t) && t>=1, 'FRESH_TASK missing');
here = fileparts(mfilename('fullpath'));
run(fullfile(here, '..', '..', '..', 'config.m'))
addpath(fullfile(BASE_DIR, 'model')); addpath(fullfile(here, '..'));
assert(startsWith(which('wbm_inner_loop'), fullfile(BASE_DIR, 'model')), 'build the MEX first: run model/build_mex.m');
T = load(fullfile(DERIVED_DIR, 'model', 'fresh_sweep_seeds.mat'));
rows = (25*(t-1)+1):min(25*t, numel(T.rng_seed)); assert(~isempty(rows), 'FRESH_TASK beyond the last run');
outDir = fullfile(RESULT_DIR, 'sim', 'alpha_bold_fresh'); if ~exist(outDir,'dir'), mkdir(outDir); end
outFile = fullfile(outDir, sprintf('fresh_%04d.mat', t));
if ~isempty(getenv('FRESH_MAXSEEDS'))
    rows = rows(1:min(end, str2double(getenv('FRESH_MAXSEEDS')))); outFile = strrep(outFile, '.mat', '_check.mat');
end
G = load(fullfile(DERIVED_DIR, 'model', 'grid.mat'));
base = modelCfgDefaults();
K = numel(rows); setup = double(T.setup(rows)); rng_seed = T.rng_seed(rows);
abmat = nan(41,41,K); FC = nan(41,41,K); aPow = nan(K,41); spec = nan(77,41,K); ok = false(K,1);
for i = 1:K
    k = setup(i);
    cfg = applyParams(base, G.theta_grid(k+1,:)); cfg.duration = 600;
    rng(rng_seed(i), 'twister');               % unique seed for every (setup, run)
    tic; [abmat(:,:,i), FC(:,:,i), aPow(i,:), spec(:,:,i), ok(i)] = sim_features(cfg);
    fprintf('setup %4d rng %d ok %d  SOG %+.3f (%.1fs)\n', k, rng_seed(i), ok(i), abmat(25,25,i), toc);
end
fBins = (1.5:0.5:39.5)';
save(outFile,'abmat','FC','aPow','spec','fBins','ok','rng_seed','setup','-v7');
fprintf('task %d done: %d/%d valid\n', t, sum(ok), K);
