#!/usr/bin/env python3
"""Table 1 (LaTeX) and the surrogate numbers in the text: surrogate maps of the cortical hierarchy.

Reads data/derived/surrogates/surrogate_groups.mat (pipeline/reduce/r02_surrogates.py) and the group-level
empirical targets. Only maps with all 200 simulations enter. A map counts as stable when at least one
simulation remained stable, and is fitted when at least five did. Fits are Pearson correlations of the
averages over the stable simulations with the empirical targets; the table gives their median across
the fitted maps. p = (1 + m)/(N + 1), m = number of fitted maps reaching the fit of the measured map,
N = number of maps in the condition (maps that are not fitted count as not reaching it).

Writes results/tables/table1_surrogates.tex and results/numbers/surrogates.txt.
"""
import os, sys
import numpy as np
from scipy.io import loadmat

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import config as C

P = C.AAL_PICKS
empFC = loadmat(os.path.join(C.EMPIRICAL_DIR, 'BOLD_FC_mean.mat'))['BOLD_FC_mean'][np.ix_(P, P)]
empSpec = loadmat(os.path.join(C.EMPIRICAL_DIR, 'empirical_targets.mat'))['spec_obs'].ravel()
empRA = loadmat(os.path.join(C.EMPIRICAL_DIR, 'EEG_AlphaPowRelBroad_mean.mat'))['EEG_AlphaPowRelBroad'][P].mean(1)
iu = np.triu_indices(41, 1)

D = loadmat(os.path.join(C.DERIVED_DIR, 'surrogates', 'surrogate_groups.mat'))
cond = np.array([str(c.item()) for c in D['cond'].ravel()])
s = D['s'].ravel().astype(int); n_all = D['n_all'].ravel(); n_ok = D['n_ok'].ravel()

def fits(i):
    return (np.corrcoef(D['fc_triu'][i], empFC[iu])[0, 1],
            np.corrcoef(D['spec_alpha_mean'][i], empSpec)[0, 1],
            np.corrcoef(D['apow_mean'][i], empRA)[0, 1])

real = fits(np.flatnonzero((cond == 'real') & (s == 0))[0])
site = {'global': 'All uses of the map',
        'locE': r'Local PYR self-excitation ($g^\text{PYR}_\text{ch}$)',
        'locPV': r'Local PV output ($g^\text{PV}_\text{ch}$)',
        'locSST': r'Local SST output ($g^\text{SST}_\text{ch}$)',
        'th': r'Thalamic input ($g^\text{ch}_\text{th}$)',
        'ffb': 'Inter-areal connections'}
names = {'global': 'all uses at once', 'locE': 'local PYR self-excitation', 'locPV': 'local PV output',
         'locSST': 'local SST output', 'th': 'thalamic input', 'ffb': 'inter-areal connections'}

rows, lines = [], []
lines.append('measured map (200 simulations): R_BOLD %.3f  R_EEG %.3f  R_RelAlpha %.3f' % real)
lines.append('condition                   maps  stable  fitted |  R_BOLD median   p  |  R_EEG median    p  |  R_RelAlpha median  p')
for c in ['global', 'locE', 'locPV', 'locSST', 'th', 'ffb']:
    idx = np.flatnonzero((cond == c) & (n_all >= 200))
    N = len(idx); stable = int(np.sum(n_ok[idx] > 0))
    fitted = [fits(i) for i in idx if n_ok[i] >= 5]
    cells, txt = [], []
    for j in range(3):
        v = [f[j] for f in fitted]
        if not v:
            cells.append(r'no stable map & ---'); txt.append('      ---      ---'); continue
        k = sum(1 for x in v if x >= real[j]); p = (1 + k) / (N + 1)
        ps = f'{p:.3f}' if p >= 0.001 else '$<0.001$'
        cells.append(f'{np.median(v):.2f} & {ps}')
        txt.append(f'{np.median(v):9.3f} {p:7.3f}')
    rows.append(f'{site[c]} & ' + ' & '.join(cells) + r' \\')
    lines.append(f'{names[c]:26s} {N:5d} {stable:7d} {len(fitted):7d} |' + ' |'.join(txt))

cap = (r'\caption{\textbf{Surrogate maps of the cortical hierarchy.} The T1w/T2w map was replaced by surrogate maps '
       r'preserving its spatial autocorrelation, at each use of the map separately and at all uses at once, with 200 '
       r'surrogate maps per condition and 200 simulations per map. Fits are the median across the surrogate maps that '
       r'retained a stable regime. The measured map gives $R_\text{BOLD} = %.2f$, '
       r'$R_\text{EEG} = %.2f$ and $R_\text{RelAlpha} = %.2f$. The Monte Carlo $p$-value is $(1+m)/(N+1)$, '
       r'where $m$ counts surrogate maps reaching the measured-map fit and $N$ is the total number of surrogate maps in '
       r'the condition. The $p$-values are uncorrected for multiple comparisons.}' % real)
tex = ("\\begin{table*}[!ht]\n\\centering\n" + cap + "\n\\label{tab:surrogate_test}\n"
       "\\begin{tabular}{|l|cc|cc|cc|}\n\\hline\n"
       "T1w/T2w map replaced in & $R_\\text{BOLD}$ & $p$ & $R_\\text{EEG}$ & $p$ & $R_\\text{RelAlpha}$ & $p$ \\\\\n\\hline\n"
       + "\n".join(rows) + "\n\\hline\n\\end{tabular}\n\\end{table*}\n")

with open(os.path.join(C.TABLES_DIR, 'table1_surrogates.tex'), 'w') as f:
    f.write(tex)
with open(os.path.join(C.NUMBERS_DIR, 'surrogates.txt'), 'w') as f:
    f.write('\n'.join(lines) + '\n')
print(tex)
print('\n'.join(lines))
