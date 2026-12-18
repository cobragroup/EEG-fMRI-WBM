% numbers_sensitivity.m — statements about the sensitivity analysis in the Results and Discussion.
% Relative sensitivity as in Fig 2 and Fig 3 (variance of the mean fit across the 29 settings after the
% first, divided by the sum over the 27 parameters). Output: results/numbers/sensitivity.txt
clc; clear; close all;
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
S = load(fullfile(MODEL_DIR, 'modelCfg.mat')); modelCfg = S.modelCfg; clear S
load(fullfile(DERIVED_DIR, 'sensitivity', 'sweep_summary.mat'))
nParams = size(UniqueSetups, 2);
names = modelCfg.fitParamNames;
fid = fopen(fullfile(NUMBERS_DIR, 'sensitivity.txt'), 'w');
out = @(varargin) cellfun(@(f) fprintf(f, varargin{:}), {1, fid}, 'UniformOutput', false);
out('sweep: %d parameters x %d steps x %d runs = %d simulations\n', nParams, nStepsParam, nSimsSame, nParams*nStepsParam*nSimsSame);

% relative sensitivity per target (rows of SobAll: parameters; columns: BOLD FC, EEG spectra, relative alpha)
fits = {BOLDFitUn, EEGFitUn, relAlphaFitUn};
SobAll = zeros(nParams, 3);
for k = 1:3
    R = reshape(fits{k}(:,1), nStepsParam, nParams);
    v = var(R(2:end,:), 0, 1, 'omitnan');
    SobAll(:,k) = v / sum(v);
end
tgt = {'BOLD FC', 'EEG spectra', 'relative alpha'};
sel = any(SobAll > .01, 2);
out('parameters with relative sensitivity > 0.01 for at least one target: %d of %d\n', sum(sel), nParams);
[~, I] = sort(sum(SobAll, 2), 'descend');
out('ranking by summed relative sensitivity (BOLD FC, EEG spectra, relative alpha):\n');
for i = 1:sum(sel)
    p = I(i);
    out('  %2d %-12s %.4f  [%.4f %.4f %.4f]\n', i, names{p}, sum(SobAll(p,:)), SobAll(p,:));
end
for k = 1:3
    [v, J] = sort(SobAll(:,k), 'descend');
    out('%s, parameters > 0.01 in order:', tgt{k});
    for j = find(v > .01)', out(' %s %.3f', names{J(j)}, v(j)); end
    out('\n');
end
t1t2 = names([2 3 4 6 7 15 16:25]);   % local and global T1w/T2w parameters, as summed in Fig 3 (27-parameter order)
out('T1w/T2w-related parameters, targets with relative sensitivity > 0.01:\n');
for i = 1:numel(t1t2)
    p = find(strcmp(names, t1t2{i}));
    if isempty(p), continue, end
    hit = tgt(SobAll(p,:) > .01);
    out('  %-10s %s\n', t1t2{i}, strjoin(hit, ', '));
end
fclose(fid);
