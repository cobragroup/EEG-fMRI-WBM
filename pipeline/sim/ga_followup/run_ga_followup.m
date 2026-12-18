% run_ga_followup.m — follow-up genetic algorithm (Methods, "Follow-up optimization"): the paper's ga()
% settings with population size 200 and at most 100 generations over the 27 model parameters, the initial population built around
% the fitted parameters, and a cost that adds the alpha-BOLD coupling of the superior occipital gyrus
% (SOG) to the combined fit of the three targets:
%   F = -sigmoid((S3 - 0.885)/0.005) + mean(a_SOG)     (both from K = 20 simulations per individual)
% S3 is the combined fit of the original optimization (weights w, maxima as in pipeline/sim/ga); it is
% 0.94 at the fitted parameters, and the sigmoid penalizes S3 below about 0.90. The run in the paper
% stopped after 27 generations (no gain over 20 generations) without a parameter set meeting all four
% criteria, and is not analysed further in the paper.
% Every generation is evaluated on a PBS cluster (MetaCentrum): the population and its seeds are
% written to <GA_DIR>/gen_<G>/, an array of job_eval.pbs tasks runs eval_task.m, and the results are
% collected here. Adapt job_eval.pbs and the qsub/qstat calls to another scheduler.
% SEED: the initial population uses rng('shuffle') (not reproducible); every simulation has its own
% stored seed (6e7 + generation*1e5 + running index), so each generation can be re-evaluated exactly.
% Usage: GA_DIR=<work folder> matlab -batch "run('pipeline/sim/ga_followup/run_ga_followup.m')"
here0 = fileparts(mfilename('fullpath'));
run(fullfile(here0, '..', '..', '..', 'config.m'))
here = getenv('GA_DIR'); if isempty(here), here = fullfile(RESULT_DIR, 'sim', 'ga_followup'); end
if ~exist(here, 'dir'), mkdir(here); end
setenv('GA_DIR', here); setenv('GA_CODE', here0);
cd(here);
diary(fullfile(here,'driver_diary.txt'));
K = 20; popSize = 200; nGen = 100;
lb = [0 0 0 0 0 0 -4 .1 0.005 0.005 0.005 0.005 0 0 0 0.01 0 0 0 0 0 0 0 0 0 0 0.1 0];
ub = [200 20 20 20 20 10 4 5 0.05 0.05 0.05 0.05 20 20 20 1 1 1 1 1 1 1 1 1 1 1 10 10];
xWin = [10.79002373332143 5.433517464366538 2.384290821083823 15.228517733802267 ...
        3.688673355153065 3.6102204919466088 -2.526732365538191 3.2663597159392044 ...
        0.037024551769157 0.039059396194308 0.04829512080752885 0.0495133614337724 ...
        15.7949906974929 9.130502546380004 2.1872241943557613 0.37331493738401234 ...
        0.3183448280772524 0.8093772858178689 0.33947886755107226 0.2744794078855989 ...
        0.7432137742008172 0.39960859863266573 0.529330969397888 0.7834067838422563 ...
        0.7780438492816181 0.5836087173480035 0.6692332705054043 0.8120045295177332];
rng('shuffle','twister');
% the paper's run also varied an extra value (position 16 of its 28-entry vectors, a weight on the PV
% populations in the EEG readout) without effect on the simulations; here it is left out (27 parameters)
lb(16) = []; ub(16) = []; xWin(16) = [];
rangeP = ub - lb;
P0 = repmat(xWin, popSize, 1);
row = 1;
for nRand = [ones(1,56) 2*ones(1,50) 4*ones(1,45) 8*ones(1,30) 14*ones(1,15)]
    row = row + 1;
    if row <= 55, idx = mod(row-2,27)+1; else, idx = randperm(27,nRand); end
    P0(row,idx) = lb(idx) + rand(1,numel(idx)).*rangeP(idx);
end
P0(row+1:popSize,:) = lb + rand(popSize-row,27).*rangeP;
P0 = min(max(P0,lb),ub); P0(1,:) = xWin;
if isfile('ga_state.mat')
    Sst = load('ga_state.mat');
    if isfield(Sst,'state') && size(Sst.state.Population,1)==popSize
        P0 = Sst.state.Population;
        fprintf('restart from generation %d\n', Sst.state.Generation);
        movefile('ga_state.mat', sprintf('ga_state_upto_gen%03d.mat', Sst.state.Generation));
    end
end
opts = optimoptions('ga','Display','iter','MaxGenerations',nGen,'PopulationSize',popSize, ...
    'UseVectorized',true,'InitialPopulationMatrix',P0,'OutputFcn',@gaProgress);
[x,fval,exitflag,output,population,scores] = ga(@(P) dispatchFitness(P,K,here), 27, ...
    [],[],[],[],lb,ub,[],[],opts);
fid = fopen('GA_DONE','w'); fprintf(fid,'%d generations\n', output.generations); fclose(fid);
save('ga_final.mat','x','fval','output','population','scores');
diary off

function F = dispatchFitness(P, K, here)
nInd = size(P,1);
cf = fullfile(here,'gen_counter.txt');                    % a counter file, not a directory listing
if isfile(cf), gen = str2double(strtrim(fileread(cf))) + 1; else, gen = 1; end
fid = fopen(cf,'w'); fprintf(fid,'%d\n',gen); fclose(fid);
gd = fullfile(here, sprintf('gen_%03d', gen));
mkdir(gd); mkdir(fullfile(gd,'out'));
seeds = reshape(6e7 + gen*1e5 + (1:nInd*K), K, nInd)';  % unique for every simulation, every generation, every restart
save(fullfile(gd,'population.mat'), 'P', 'seeds', '-v7');
nTask = ceil(nInd*K/4);
% Clear anything an earlier attempt at this generation left in the scheduler,
% so a restarted driver does not compete with its own abandoned array.
system(sprintf(['for j in $(qstat -t -u $USER 2>/dev/null | awk ''$4=="gaK20g%d"{print $1}'' ' ...
    '| sed "s/\\[.*//" | sort -u); do qdel -W force "${j}[]" >/dev/null 2>&1; done'], gen));
cmd = sprintf(['qsub -J 1-%d -N gaK20g%d -v GA_GEN=%d,GA_DIR=%s,GA_CODE=%s,GA_THREADS=2 ' ...
    '%s/job_eval.pbs > %s/qsub.log 2>&1'], nTask, gen, gen, here, getenv('GA_CODE'), getenv('GA_CODE'), gd);
st = system(cmd); assert(st==0, 'qsub failed');
% collect: poll until every result file exists (or resubmit stragglers once)
need = nInd*K; tQ = tic; tAll = tic; nSeen = 0; tGrow = tic; nResub = 0; nAlive = 1;
while true
    dd = dir(fullfile(gd,'out','i*_r*.mat'));
    nHave = numel(dd); frac = nHave/need;
    if nHave >= need, break, end
    if frac >= 0.995                                              % the last few stragglers are not worth waiting for
        fprintf('generation %d: %d/%d files (%.1f%%) at %.1f min, proceeding\n', gen, nHave, need, 100*frac, toc(tAll)/60);
        break
    end
    if nHave > nSeen, nSeen = nHave; tGrow = tic; end             % results still arriving
    % Never judge the generation before results can plausibly have appeared:
    % the workers need to queue and start the runtime first.
    ready = (nHave > 0) || (toc(tAll) > 1200);
    % A busy queue is not a stall. Resubmitting into one only makes it slower,
    % and the duplicate array competes with the original for the same slots,
    % so the generation is judged stalled only when none of its tasks are left.
    if toc(tQ) > 60
        tQ = tic;
        [~, qout] = system(sprintf(['qstat -t -u $USER 2>/dev/null | ' ...
            'awk ''$4=="gaK20g%d" && ($10=="Q"||$10=="R"||$10=="B"||$10=="H")'' | wc -l'], gen));
        nAlive = str2double(strtrim(qout));
        if isnan(nAlive), nAlive = 1; end                          % qstat hiccup: assume alive
    end
    stalled = ready && nAlive == 0;
    if stalled
        if frac >= 0.95
            fprintf('generation %d: %d/%d files (%.0f%%) at %.1f min, proceeding\n', gen, nHave, need, 100*frac, toc(tAll)/60);
            break
        elseif nResub < 2
            have = {dd.name}; missing = [];
            for ii = 1:nInd, for rr = 1:K
                fn = sprintf('i%03d_r%02d.mat', ii, rr);
                if ~any(strcmp(have, fn)), missing(end+1) = (ii-1)*K + rr; end
            end, end
            tlist = unique(ceil(missing/4));
            mapFile = fullfile(gd,'retry_tasks.txt');
            fid = fopen(mapFile,'w'); fprintf(fid,'%d\n',tlist); fclose(fid);
            % Clear anything of this generation still held by the scheduler before
            % adding to it, so a retry replaces the old array instead of doubling it.
            system(sprintf(['for j in $(qstat -t -u $USER 2>/dev/null | awk ''$4=="gaK20g%d"{print $1}'' ' ...
                '| sed "s/\\[.*//" | sort -u); do qdel -W force "${j}[]" >/dev/null 2>&1; done'], gen));
            fprintf('generation %d: %d/%d files (%.0f%%) at %.1f min, resubmitting %d tasks\n', ...
                gen, nHave, need, 100*frac, toc(tAll)/60, numel(tlist));
            system(sprintf('qsub -J 1-%d -N gaK20g%d -v GA_GEN=%d,GA_DIR=%s,GA_CODE=%s,GA_THREADS=2,GA_TASKMAP=%s %s/job_eval.pbs', ...
                numel(tlist), gen, gen, here, getenv('GA_CODE'), mapFile, getenv('GA_CODE')));
            nResub = nResub + 1; nSeen = nHave; tGrow = tic; tAll = tic; nAlive = 1;
        elseif frac >= 0.95
            fprintf('generation %d: %d/%d files (%.0f%%) after retries, proceeding\n', gen, nHave, need, 100*frac);
            break
        else
            error('generation %d: only %d/%d files (%.0f%%) after a retry, aborting so the job chain restarts it', ...
                gen, nHave, need, 100*frac);
        end
    end
    % Time cap, but a generation is never scored on a fraction of its runs:
    % individuals would be compared at different K, which is worse than waiting.
    if toc(tAll) > 5400
        if frac >= 0.95
            fprintf('generation %d: 90 min cap, %d/%d files, proceeding\n', gen, nHave, need);
            break
        elseif nAlive == 0
            error('generation %d: 90 min cap with only %d/%d files and an empty queue, aborting so the job chain restarts it', gen, nHave, need);
        end
    end
    pause(3);
end
S3 = nan(nInd,1); A = nan(nInd,1); DIV = zeros(nInd,1);
persistent emp
if isempty(emp)
    run(fullfile(getenv('GA_CODE'), '..', '..', '..', 'config.m'))
    picks = AAL_PICKS;
    e1 = load(fullfile(EMPIRICAL_DIR,'BOLD_FC_mean.mat'));
    emp.FC = e1.BOLD_FC_mean(picks,picks);
    e2 = load(fullfile(EMPIRICAL_DIR,'EEG_AlphaPowRelBroad_mean.mat'));   % mean over the 72 subjects
    emp.RA = mean(e2.EEG_AlphaPowRelBroad(picks,:),2);
    [~,emp.alphaI] = maxk(emp.RA,5);
    e3 = load(fullfile(EMPIRICAL_DIR,'empirical_targets.mat'));
    emp.spec = e3.spec_obs(:);
    emp.iu = find(triu(ones(41),1));
    emp.w = [0.4464 0.4650 0.0886]; emp.mx = [0.95 0.67 0.87];
end
for i = 1:nInd
    fc = zeros(41,41,0); ap = zeros(0,41); sp = zeros(77,41,0); a = [];
    for r = 1:K
        f = fullfile(gd,'out',sprintf('i%03d_r%02d.mat', i, r));
        try, dd = load(f); catch, continue, end
        if dd.ok
            fc = cat(3, fc, dd.fc); ap = [ap; dd.ap]; sp = cat(3, sp, dd.sp); a(end+1) = dd.ab;
        end
    end
    DIV(i) = K - numel(a);
    if numel(a) < K/2, continue, end                    % mostly diverged -> stays NaN
    mFC = mean(fc,3); mRA = mean(ap,1)'; mSp = squeeze(mean(mean(sp(:,emp.alphaI,:),2),3));
    rFC = corr(mFC(emp.iu), emp.FC(emp.iu));
    rSp = corr(mSp, emp.spec); rRA = corr(mRA, emp.RA);
    S3(i) = emp.w(1)*rSp/emp.mx(1) + emp.w(2)*rFC/emp.mx(2) + emp.w(3)*rRA/emp.mx(3);
    A(i) = mean(a);
end
F = -1./(1+exp(-(S3-0.885)/0.005)) + A;
F(~isfinite(F)) = 10;
T = table((1:nInd)', S3, A, F, DIV, 'VariableNames', {'ind','S3','aSOG','F','nDiv'});
writetable(T, fullfile(gd,'fitness.csv'));
end

function [state,options,optchanged] = gaProgress(options,state,flag)
optchanged = false;
persistent t0 logFile
switch flag
    case 'init'
        t0 = tic; logFile = fullfile(pwd,'ga_progress.txt');
        hdr = sprintf('%4s %9s %8s %9s %9s %6s %7s','gen','best_F','S3','a_SOG','mean_F','div','min');
        fprintf('%s\n',hdr); fid=fopen(logFile,'w'); fprintf(fid,'%s\n',hdr); fclose(fid);
    case 'iter'
        sc = state.Score; ok = sc < 5;
        [bF,bi] = min(sc);
        gd = sprintf('gen_%03d', state.Generation);
        bS3 = NaN; bA = NaN; dv = NaN;
        try
            T = readtable(fullfile(gd,'fitness.csv'));
            [~,k] = min(T.F); bS3 = T.S3(k); bA = T.aSOG(k); dv = mean(T.nDiv)/20*100;
        catch
        end
        line = sprintf('%4d %+9.4f %8.4f %+9.4f %+9.4f %5.0f%% %7.1f', ...
            state.Generation, bF, bS3, bA, mean(sc(ok)), dv, toc(t0)/60);
        fprintf('%s\n',line);
        fid=fopen(logFile,'a'); fprintf(fid,'%s\n',line); fclose(fid);
        save(fullfile(pwd,'ga_state.mat'),'state');
        % Leave before PBS kills the job, so the chain line in the shell script can resubmit.
        if toc(t0) > 45*3600
            fprintf('approaching the walltime, saving and exiting after generation %d\n', state.Generation);
            state.StopFlag = 'walltime'; optchanged = true; return
        end
        % Graceful stop: touch a STOP file, or let the plateau rule end the run.
        if isfile(fullfile(pwd,'STOP'))
            fprintf('STOP file found, finishing after generation %d\n', state.Generation);
            state.StopFlag = 'stopped by request';
            optchanged = true; return
        end
        best = state.Best(:);
        if numel(best) >= 25
            recent = best(end-19:end); earlier = best(1:end-20);
            if min(recent) >= min(earlier) - 0.005          % no real gain over the last 20 generations
                fprintf('no improvement over 20 generations, finishing after generation %d\n', state.Generation);
                state.StopFlag = 'plateau';
                optchanged = true; return
            end
        end
        if state.Generation < options.MaxGenerations
            state.Score = nan(size(state.Score)); optchanged = true;
        end
end
end
