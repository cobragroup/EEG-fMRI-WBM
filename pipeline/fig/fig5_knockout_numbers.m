% fig5_knockout_numbers.m — knockout results quoted in the text (Results, "Knockout analysis").
% Classification as in the original analysis
% (Knock_out_2025/WBM_WC_8pop_AAL_ga_16param_fitEEGspectrum_BOLD_turn_off_custom.m):
%   fits are averaged over the 10 runs of a knockout;
%   critical  = the averaged fit is NaN, i.e. at least one run diverged;
%   sensitive = EEG fit < 0.9 or BOLD fit < 0.6 or relative-alpha fit < 0.7.
% Writes results/numbers/knockout.txt.
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))
D = load(fullfile(DERIVED_DIR, 'knockout', 'knockout.mat'));
F = D.fit; pn = D.popNames;
fid = fopen(fullfile(NUMBERS_DIR, 'knockout.txt'), 'w');
out = @(varargin) cellfun(@(h) fprintf(h, varargin{:}), {1, fid}, 'UniformOutput', false);

E = mean(F.local_EEG, 3); B = mean(F.local_BOLD, 3); R = mean(F.local_relAlpha, 3);
out('== local connections (from -> to), %d runs each ==\n', D.nSims);
[ti, fj] = find(isnan(E));
out('critical: %d\n', numel(ti));
for k = 1:numel(ti), out('  %s -> %s\n', pn{fj(k)}, pn{ti(k)}); end
[ti, fj] = find(E < .9 | B < .6 | R < .7);
out('sensitive (EEG < 0.9 or BOLD < 0.6 or rel. alpha < 0.7): %d\n', numel(ti));
for k = 1:numel(ti)
    out('  %-7s -> %-7s  EEG %.4f  BOLD %.4f  rel. alpha %.4f\n', pn{fj(k)}, pn{ti(k)}, ...
        E(ti(k),fj(k)), B(ti(k),fj(k)), R(ti(k),fj(k)));
end

for c = {'thalamus', 'feedforward', 'feedback'}
    e = mean(F.([c{1} '_EEG']), 2); b = mean(F.([c{1} '_BOLD']), 2); r = mean(F.([c{1} '_relAlpha']), 2);
    out('== %s input to each population ==\n', c{1});
    out('critical: %d (%s)\n', sum(isnan(e)), strjoin(pn(isnan(e)), ', '));
    s = e < .9 | b < .6 | r < .7;
    out('sensitive: %d (%s)\n', sum(s), strjoin(pn(s), ', '));
    for j = 1:8, out('  %-7s EEG %.4f  BOLD %.4f  rel. alpha %.4f\n', pn{j}, e(j), b(j), r(j)); end
end

out('== structural knockouts ==\n');
lab = {'SC', 'no long-range connections'; 'delays', 'no delays'; 'grad_PYR', 'no PYR-PYR gradient'; ...
       'grad_PV', 'no PV output gradient'; 'grad_SST', 'no SST output gradient'; 'grad_TH', 'no thalamic input gradient'};
for c = 1:size(lab, 1)
    y = F.(lab{c,1});
    out('%-28s diverged runs %2d/%d  mean fit EEG %.4f  BOLD %.4f  rel. alpha %.4f\n', lab{c,2}, ...
        sum(any(isnan(y), 2)), size(y, 1), mean(y));
end

out('== BOLD FC panels of Fig 5: mean upper-triangle difference from the optimized model (mean of the 10 runs) ==\n');
ut = logical(triu(ones(size(D.BOLDfc_baseline)), 1));
for c = 1:numel(D.panel)
    m10 = mean(D.panel(c).SimBOLDFC, 3);
    out('%-18s %+.4f\n', D.panel(c).name, mean(m10(ut) - D.BOLDfc_baseline(ut)));
end

%% Fit ranges quoted in Methods (Knockout analysis): the sensitive removals shown in Fig 5C-D
%% (BOLD fit below 0.55) and all other single-connection removals without divergence
V = zeros(0, 3);
for c = {'local', 'thalamus', 'feedforward', 'feedback'}
    y = {F.([c{1} '_EEG']), F.([c{1} '_BOLD']), F.([c{1} '_relAlpha'])};
    d = ndims(y{1});
    m = cellfun(@(v) reshape(mean(v, d), [], 1), y, 'UniformOutput', false);
    m = [m{:}];
    m = m(all(isfinite(m), 2) & ~(m(:,1) == 0 & m(:,2) == 0), :);
    V = [V; m]; %#ok<AGROW>
end
sens = V(:,2) < 0.55;
out('== single-connection removals without divergence: fit ranges (EEG, BOLD, rel. alpha) ==\n');
out('sensitive (shown, n=%d): EEG %.2f-%.2f  BOLD %.2f-%.2f  rel. alpha %.2f-%.2f\n', sum(sens), ...
    min(V(sens,1)), max(V(sens,1)), min(V(sens,2)), max(V(sens,2)), min(V(sens,3)), max(V(sens,3)));
out('other (n=%d): EEG %.2f-%.2f  BOLD %.2f-%.2f  rel. alpha %.2f-%.2f\n', sum(~sens), ...
    min(V(~sens,1)), max(V(~sens,1)), min(V(~sens,2)), max(V(~sens,2)), min(V(~sens,3)), max(V(~sens,3)));
fclose(fid);
