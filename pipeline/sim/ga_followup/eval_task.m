function eval_task()
% eval_task.m — one worker of the follow-up genetic algorithm (Methods, "Follow-up optimization"):
% four 600-s simulations of the population written by run_ga_followup.m, each analysed with
% sim_features (alpha-BOLD coupling, BOLD FC, relative alpha, EEG spectra), one result file each.
% Environment: GA_DIR (working folder), GA_GEN (generation), GA_TASK (1 .. nInd*K/4).
% SEED: rng(seed, 'twister') with the seed stored for every individual and repetition in
% gen_<G>/population.mat (6e7 + generation*1e5 + running index, unique for every simulation).
here = fileparts(mfilename('fullpath'));
run(fullfile(here, '..', '..', '..', 'config.m'))
addpath(fullfile(BASE_DIR, 'model')); addpath(fullfile(here, '..'));
assert(startsWith(which('wbm_inner_loop'), fullfile(BASE_DIR, 'model')), 'build the MEX first: run model/build_mex.m');
t = str2double(getenv('GA_TASK')); g = str2double(getenv('GA_GEN')); gaDir = getenv('GA_DIR');
assert(isfinite(t) && isfinite(g) && isfolder(gaDir));
gd = fullfile(gaDir, sprintf('gen_%03d', g));
S = load(fullfile(gd, 'population.mat'));       % P (nInd x 27), seeds (nInd x K)
[nInd, K] = size(S.seeds);
perTask = 4;
sims = (t-1)*perTask + (1:perTask);              % global simulation indices 1..nInd*K
if ~isempty(getenv('GA_THREADS')), maxNumCompThreads(str2double(getenv('GA_THREADS'))); end
base = modelCfgDefaults();
for s = sims
    if s > nInd*K, break, end
    ind = floor((s-1)/K) + 1; rep = mod(s-1, K) + 1;
    outFile = fullfile(gd, 'out', sprintf('i%03d_r%02d.mat', ind, rep));
    if isfile(outFile), continue, end
    cfg = applyParams(base, S.P(ind,:)); cfg.duration = 600;
    rng(S.seeds(ind, rep), 'twister');
    ab = NaN; fc = nan(41,41); ap = nan(1,41); sp = nan(77,41); ok = false;
    try
        [abm, fc, ap, sp, ok] = sim_features(cfg);
        if ok, ab = abm(SOG_IDX, SOG_IDX); end
    catch
    end
    save(outFile, 'ok', 'ab', 'fc', 'ap', 'sp', 'ind', 'rep', '-v7');
end
end
