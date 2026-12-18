#!/usr/bin/env python3
"""Alpha-BOLD numbers at the optimized parameters (Results, first paragraph of the alpha-BOLD section).

Empirical: band-passed (0.008-0.09 Hz, as the simulations) group data and the 72 subject values of the superior
occipital gyrus (SOG). Simulated optimum: 200 fresh-seed runs at the optimized parameters.
- SOG local coupling: median, one-sided Wilcoxon signed-rank test against zero (empirical and simulated).
- Empirical vs simulated in SOG: two-sided Mann-Whitney U test (72 subjects vs 200 runs, independent groups), with
  P(empirical < simulated) and the Hodges-Lehmann shift. It compares location only: the runs are shorter (585 s
  analyzed vs 1137 s per subject), which widens the simulated distribution but does not shift it.
- Occipital map: five areas with the highest empirical relative alpha; empirical map = median over subjects (the
  paper's value; the mean over subjects is printed for comparison), simulated map = median over runs, both averaged
  over the five; Spearman r_s and one-sided BrainSMASH p = (1+m)/(N+1) over
  10,000 surrogates of the empirical map (nh=40, pv=100, exponential kernel, resample, seed 0).

Output: results/numbers/alphabold_stats.txt
"""
import os, sys
import numpy as np
from scipy.io import loadmat
from scipy.stats import wilcoxon, spearmanr, mannwhitneyu
from brainsmash.mapgen.base import Base

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import config as C

picks = C.AAL_PICKS; SOG = C.SOG_IDX
lines = []
def out(s=''):
    print(s); lines.append(s)

E = loadmat(os.path.join(C.EMPIRICAL_DIR, 'alphaBOLD_bp.mat'))
Rmean = E['Reg2RegCorr_bp_mean'][np.ix_(picks, picks)]           # 41 x 41, mean over the 72 subjects
e = E['SOG_bp_subjects'].ravel()                                   # 72 subjects
M = loadmat(os.path.join(C.DERIVED_DIR, 'alphabold', 'empirical_medians.mat'))
Dm = M['diag_median_bp'].ravel()                                  # median over subjects, local coupling of each area
A = loadmat(os.path.join(C.DERIVED_DIR, 'alphabold', 'optimum.mat'))['abmat']
out(f'fresh optimum runs: {A.shape[2]}')

def describe(name, x):
    p = wilcoxon(x, alternative='less').pvalue
    out(f'{name:34s} n={len(x):3d} median {np.median(x):+.4f} mean {x.mean():+.4f} '
        f'IQR [{np.percentile(x,25):+.3f},{np.percentile(x,75):+.3f}] '
        f'5-95% [{np.percentile(x,5):+.3f},{np.percentile(x,95):+.3f}] min {x.min():+.3f} max {x.max():+.3f} '
        f'p(one-sided<0) {p:.2g}')

out('== superior occipital gyrus, local coupling ==')
describe('empirical band-passed', e)
describe('simulated optimum, fresh seeds', A[SOG, SOG])
order = np.argsort(Dm)
out(f'band-passed SOG rank among 41 by median: {int(np.where(order == SOG)[0][0]) + 1}; '
    f'next most negative: index {order[1]} {Dm[order[1]]:+.4f}; negative areas {np.sum(Dm < 0)}')

out('== empirical vs simulated, superior occipital gyrus ==')
s = A[SOG, SOG]
mw = mannwhitneyu(e, s, alternative='two-sided')
p_less = np.mean(np.less.outer(e, s)) + 0.5 * np.mean(np.equal.outer(e, s))
out(f'Mann-Whitney U two-sided, band-passed empirical (n={len(e)}) vs simulated optimum (n={len(s)}): '
    f'U {mw.statistic:.0f} p {mw.pvalue:.3f}; P(empirical < simulated) {p_less:.3f}; '
    f'Hodges-Lehmann shift (empirical - simulated) {np.median(np.subtract.outer(e, s)):+.4f}')

out('== occipital map ==')
ra = loadmat(os.path.join(C.EMPIRICAL_DIR, 'EEG_AlphaPowRelBroad_mean.mat'))['EEG_AlphaPowRelBroad'][picks].mean(1)
alphaI = np.argsort(ra)[-5:]
out(f'five highest relative alpha (model indices, 0-based): {sorted(alphaI.tolist())}')
D = loadmat(os.path.join(C.ATLAS_DIR, 'AAL_distanceMat.mat'))['distanceMat'][np.ix_(picks, picks)]
sim_map = np.median(A[alphaI, :, :], 2).mean(0)
for name, R in (('median over subjects', M['Reg2RegCorr_bp_median']), ('mean over subjects', Rmean)):
    emp_map = R[alphaI, :].mean(0)
    surr = Base(x=emp_map, D=D, nh=40, pv=100, kernel='exp', resample=True, seed=0)(n=10000)
    rs = spearmanr(sim_map, emp_map).statistic
    null = np.array([spearmanr(sim_map, x).statistic for x in surr])
    out(f"empirical map {name:21s} vs fresh optimum map: r_s {rs:+.3f}  p_BrainSMASH {(1 + np.sum(null >= rs)) / (len(null) + 1):.4f}")

with open(os.path.join(C.NUMBERS_DIR, 'alphabold_stats.txt'), 'w') as f:
    f.write('\n'.join(lines) + '\n')
