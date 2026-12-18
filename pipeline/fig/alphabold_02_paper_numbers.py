#!/usr/bin/env python3
"""Paper numbers from the fresh-seed sweep (run alphabold_01_sweep_stats.py first).

Supplementary Figure S2 caption: analyzed settings (>= 20 stable runs, in the FDR), settings that diverged in every
simulation, settings with 1-19 stable runs, settings without data. Results: parameters with any setting at q < 0.05,
and for g^PV_ch (gCHLocPV) and w^SI_FF (FFSI) the range of significant settings and of their medians, plus the most
anticorrelated setting with its fits (rFC = R_BOLD, rSpec = R_EEG, rRelA = R_RelAlpha).

Output: results/numbers/alphabold_paper_numbers.txt
"""
import os, sys
import numpy as np
from scipy.io import loadmat

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import config as C

G = loadmat(os.path.join(C.DERIVED_DIR, 'alphabold', 'grid.mat'))
names = [str(np.asarray(n).ravel()[0]).strip() for n in G['names'].ravel()]
out = []
def say(s=''): print(s); out.append(s)
Cn = [l.split() for l in open(os.path.join(C.NUMBERS_DIR, 'sens_counts_fresh.txt'))][1:]
cnt = {int(x[0]): (int(x[4]), int(x[5])) for x in Cn}
nset = len(G['param_idx'].ravel()) - 1
have = [k for k in range(1, nset + 1) if k in cnt]
div_all = [k for k in have if cnt[k][1] == 0]
partial = [k for k in have if 0 < cnt[k][1] < 20]
R = [l.split() for l in open(os.path.join(C.NUMBERS_DIR, 'sens_results_fresh.txt'))]
hdr, R = R[0], R[1:]
col = {h: i for i, h in enumerate(hdr)}
say(f'settings {nset}: with data {len(have)}, missing {nset - len(have)}; analyzed (rows) {len(R)}; '
    f'diverged in every simulation {len(div_all)}; 1-19 stable {len(partial)} {[(k, cnt[k]) for k in partial]}')
say(f'runs per analyzed setting: n_all min {min(cnt[k][0] for k in have if cnt[k][1] >= 20)}, '
    f'stable min {min(cnt[k][1] for k in have if cnt[k][1] >= 20)}')
emp = -0.0732   # empirical SOG median, results/numbers/alphabold_stats.txt
sig = {}
for r in R:
    q = float(r[col['q_FDR']]); med = float(r[col['SOG_median']])
    if q < 0.05: sig.setdefault(r[0], []).append((int(r[1]), float(r[2]), med, q))
say(f'parameters with any setting q<0.05: {len(sig)}')
for p, v in sorted(sig.items(), key=lambda kv: min(m for _, _, m, _ in kv[1])):
    meds = [m for _, _, m, _ in v]
    say(f'  {p:12s} {len(v):2d} steps, values {min(x for _, x, _, _ in v):.4g}..{max(x for _, x, _, _ in v):.4g}, '
        f'median {min(meds):+.4f}..{max(meds):+.4f}, any <= empirical {sum(m <= emp for m in meds)}')
for p in ('gCHLocPV', 'FFSI'):   # g^PV_ch, w^SI_FF
    rows = sorted((r for r in R if r[0] == p), key=lambda r: int(r[1]))
    if not rows: continue
    kmin = min(rows, key=lambda r: float(r[col['SOG_median']]))
    say(f'{p}: most anticorrelated step {kmin[1]} value {float(kmin[2]):.4g} median {float(kmin[col["SOG_median"]]):+.4f} q {float(kmin[col["q_FDR"]]):.4g}; '
        f'rFC {kmin[col["rFC"]]} rRelA {kmin[col["rRelA"]]}')
open(os.path.join(C.NUMBERS_DIR, 'alphabold_paper_numbers.txt'), 'w').write('\n'.join(out) + '\n')
