% run_sweep_task.m — one task of the one-at-a-time sensitivity sweep (Fig 2, Fig 3, Fig S1).
% 811 setups (data/derived/model/grid.mat: setup 0 = fitted parameters, then 27 parameters x 30 values)
% x 200 runs = 162,200 simulations of 600 s, in tasks of 25 runs: task t (1..6488) simulates setup
% k = floor((t-1)/8), runs s = 25*mod(t-1,8) + (1:25).
% SEED: run s of every setup uses rng(9e6 + s, 'twister'), the same 200 seeds for every setup (paired
% design), exactly as in the paper's sweep.
% Usage: SWEEP_TASK=<t> matlab -batch "run('pipeline/sim/sensitivity_sweep/run_sweep_task.m')"
%        (SWEEP_MAXSEEDS=<n> limits the task to its first n runs, for a quick check)
% Output: results/sim/sensitivity_sweep/setup<k>_<s0>-<s1>.mat (abmat, FC, aPow, spec, fBins, ok, seeds, k, theta)
% CPU: ~1.5-2 min per run on one core (simulation ~11 s, analysis ~75 s); the full sweep ~5,000 CPU-h.
t = str2double(getenv('SWEEP_TASK')); assert(isfinite(t) && t>=1 && t<=6488, 'SWEEP_TASK must be 1..6488');
here = fileparts(mfilename('fullpath'));
run(fullfile(here, '..', '..', '..', 'config.m'))
addpath(fullfile(BASE_DIR, 'model')); addpath(fullfile(here, '..'));
assert(startsWith(which('wbm_inner_loop'), fullfile(BASE_DIR, 'model')), 'build the MEX first: run model/build_mex.m');
k = floor((t-1)/8); s0 = 25*mod(t-1,8) + 1; s1 = s0 + 24;
outDir = fullfile(RESULT_DIR, 'sim', 'sensitivity_sweep'); if ~exist(outDir,'dir'), mkdir(outDir); end
outFile = fullfile(outDir, sprintf('setup%04d_%03d-%03d.mat',k,s0,s1));
seeds = s0:s1;
if ~isempty(getenv('SWEEP_MAXSEEDS'))
    seeds = seeds(1:min(end, str2double(getenv('SWEEP_MAXSEEDS')))); outFile = strrep(outFile, '.mat', '_check.mat');
end
G = load(fullfile(DERIVED_DIR, 'model', 'grid.mat')); theta = G.theta_grid(k+1,:);
cfg = applyParams(modelCfgDefaults(), theta); cfg.duration = 600;
K = numel(seeds);
abmat = nan(41,41,K); FC = nan(41,41,K); aPow = nan(K,41); spec = nan(77,41,K); ok = false(K,1);
for i = 1:K
    rng(9e6 + seeds(i), 'twister');            % shared seed set across all setups (paired design)
    tic; [abmat(:,:,i), FC(:,:,i), aPow(i,:), spec(:,:,i), ok(i)] = sim_features(cfg);
    fprintf('setup %4d seed %3d ok %d  SOG %+.3f (%.1fs)\n', k, seeds(i), ok(i), abmat(25,25,i), toc);
end
fBins = (1.5:0.5:39.5)';
save(outFile,'abmat','FC','aPow','spec','fBins','ok','seeds','k','theta','-v7');
fprintf('task %d done: %d/%d valid\n', t, sum(ok), K);
