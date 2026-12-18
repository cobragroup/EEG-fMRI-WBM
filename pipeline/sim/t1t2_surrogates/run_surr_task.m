% run_surr_task.m — one task of the T1w/T2w surrogate test (Table 1, Fig 1 simulated panels).
% The fitted model is simulated with the T1w/T2w map replaced by a BrainSMASH surrogate at one site
% (local PYR, PV or SST heterogeneity, thalamic input, feedforward/feedback) or at all sites at once,
% plus the real map:
%   conditions  real (surrogate index 0), global, locE, locPV, locSST, th, ffb
%   surrogates  data/derived/model/t1t2_surrogates.mat (1000 maps), up to 200 runs each, 25 per task
% Task t = line t of data/derived/model/t1t2_surrogate_tasks.txt (<cond> <surrogate> <first> <last seed>),
% the 12,773 chunks the paper simulated (Table 1 uses all of them; the campaign did not reach all
% 1000 surrogates per condition).
% SEED: run s uses rng(7e6 + s, 'twister'), the same 200 seeds for every condition and surrogate
% (paired design), exactly as in the paper.
% Usage: SURR_TASK=<t> matlab -batch "run('pipeline/sim/t1t2_surrogates/run_surr_task.m')"
%        (SURR_MAXSEEDS=<n> limits the task to its first n runs, for a quick check)
% Output: results/sim/t1t2_surrogates/<cond>_s<idx>_<s0>-<s1>.mat (FC, spec, aPow, ok, seeds, cond, sIdx, fBins)
t = str2double(getenv('SURR_TASK')); assert(isfinite(t) && t>=1, 'SURR_TASK missing');
here = fileparts(mfilename('fullpath'));
run(fullfile(here, '..', '..', '..', 'config.m'))
addpath(fullfile(BASE_DIR, 'model')); addpath(here);
assert(startsWith(which('wbm_inner_loop'), fullfile(BASE_DIR, 'model')), 'build the MEX first: run model/build_mex.m');
lines = strtrim(splitlines(fileread(fullfile(DERIVED_DIR, 'model', 't1t2_surrogate_tasks.txt'))));
lines = lines(~cellfun(@isempty, lines)); assert(t <= numel(lines), 'SURR_TASK beyond the last chunk');
tok = strsplit(lines{t});
cond = tok{1}; sIdx = str2double(tok{2}); s0 = str2double(tok{3}); s1 = str2double(tok{4});
outDir = fullfile(RESULT_DIR, 'sim', 't1t2_surrogates'); if ~exist(outDir,'dir'), mkdir(outDir); end
outFile = fullfile(outDir, sprintf('%s_s%03d_%03d-%03d.mat',cond,sIdx,s0,s1));
seeds = s0:s1;
if ~isempty(getenv('SURR_MAXSEEDS'))
    seeds = seeds(1:min(end, str2double(getenv('SURR_MAXSEEDS')))); outFile = strrep(outFile, '.mat', '_check.mat');
end

S = load(fullfile(DERIVED_DIR, 'model', 't1t2_surrogates.mat'));   % real (1x41 raw), surr (N x 41 raw)
if sIdx==0, surrRaw = S.real; else, surrRaw = S.surr(sIdx,:); end
M = load(fullfile(MODEL_DIR, 'modelCfg.mat'));
cfg = applyParams(modelCfgDefaults(), M.modelCfg.fitParams);
cfg = surr_cfg(cfg, S.real, surrRaw, cond);
cfg.duration = 600;

K = numel(seeds);
FC = nan(41,41,K); spec = nan(77,41,K); aPow = nan(K,41); ok = false(K,1);
for i = 1:K
    rng(7e6 + seeds(i), 'twister');            % same seed set for every condition/surrogate (paired design)
    tic;
    [~,~,EEG,BOLDReady] = WBM_WC_8pop_surrogate(cfg);
    if isempty(BOLDReady) || size(BOLDReady,2) < cfg.duration*1000 || any(isnan(BOLDReady(:))) || any(isnan(EEG(:)))
        fprintf('%s s%03d seed %3d unstable (BOLD size %s)\n', cond, sIdx, seeds(i), mat2str(size(BOLDReady))); continue
    end
    EEG = double(EEG); BOLDReady = double(BOLDReady);
    % --- BOLD FC, as in the group analysis ---
    BOLD = [];
    for a = 1:size(BOLDReady,1)
        y = squeeze(BOLDReady(a,10000:end-5000))';
        y = normalize(y);
        BOLD(:,a) = normalize(conv(y,cfg.hrf1000,'valid')); %#ok<SAGROW>
    end
    C = corr(BOLD); C(logical(eye(size(C)))) = 0;
    FC(:,:,i) = C;
    % --- EEG spectra + relative alpha, as in the group analysis ---
    E = EEG(:,10000:end);
    [power,f,~] = stft(E',1000,'Window',hann(2000,"periodic"));
    power = abs(power).^2;
    power = squeeze(median(power,2));
    aPow(i,:) = 100*sum(power(f>8 & f<12,:))./sum(power(f>1 & f<40,:));
    spec(:,:,i) = power(f>1 & f<40,:);
    ok(i) = true;
    fprintf('%s s%03d seed %3d ok (%.1fs)\n', cond, sIdx, seeds(i), toc);
end
fBins = (1.5:0.5:39.5)';
save(outFile,'FC','spec','aPow','ok','seeds','cond','sIdx','fBins','-v7');
fprintf('task %d done: %d/%d valid\n', t, sum(ok), K);
