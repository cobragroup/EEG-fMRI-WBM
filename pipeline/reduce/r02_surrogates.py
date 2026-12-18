#!/usr/bin/env python3
"""Reduce the T1w/T2w surrogate simulations to what Table 1 and the text need.

Input (WBM_RAW_ROOT, not distributed): pipelines/t1t2_surrogates_v2/out/<cond>_s<NNN>_<a>-<b>.mat,
25 simulations per file, 200 per surrogate map. Conditions: real (measured map, s000), global (all uses
of the map), locE, locPV, locSST (local PYR, PV, SST scaling), th (thalamic input), ffb (inter-areal).
Each file holds FC (41 x 41 x 25), aPow (25 x 41, relative alpha in %), spec (77 x 41 x 25) and ok
(stable simulations).

Output: data/derived/surrogates/surrogate_groups.mat, one row per (condition, surrogate map):
  cond, s          condition name and surrogate index
  n_all, n_ok      simulations finished and simulations that remained stable
  fc_triu          upper triangle (820) of the FC averaged over the stable simulations
  apow_mean        relative alpha (41) averaged over the stable simulations
  spec_alpha_mean  EEG spectrum (77 bins) averaged over the five areas with the highest empirical
                   relative alpha and over the stable simulations
The three averages are NaN when fewer than five simulations remained stable (such maps are not fitted).
The averages are computed exactly as in the analysis of the paper (same operations, same order), so the
fits and p values of Table 1 are reproduced bit for bit.
"""
import glob, os, re, sys
from collections import defaultdict
import numpy as np
from scipy.io import loadmat, savemat

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import config as C

if not C.RAW_DIR:
    sys.exit('Set WBM_RAW_ROOT to the original project folder.')
outdir = os.path.join(C.RAW_DIR, 'pipelines', 't1t2_surrogates_v2', 'out')

empRA = loadmat(os.path.join(C.EMPIRICAL_DIR, 'EEG_AlphaPowRelBroad_mean.mat'))['EEG_AlphaPowRelBroad'][C.AAL_PICKS].mean(1)
alphaI = np.argsort(empRA)[-5:]
iu = np.triu_indices(41, 1)

g = defaultdict(lambda: {'FC': [], 'aP': [], 'sp': [], 'n': 0, 'ok': 0})
for f in sorted(glob.glob(os.path.join(outdir, '*.mat'))):
    m = re.match(r'(\w+)_s(\d+)_', os.path.basename(f))
    d = loadmat(f)
    ok = d['ok'].astype(bool).ravel()
    e = g[(m.group(1), int(m.group(2)))]
    e['n'] += len(ok); e['ok'] += int(ok.sum())
    e['FC'].append(d['FC'][:, :, ok]); e['aP'].append(d['aPow'][ok]); e['sp'].append(d['spec'][:, :, ok])

keys = sorted(g)
G = len(keys)
fc = np.full((G, iu[0].size), np.nan); ap = np.full((G, 41), np.nan); sp = np.full((G, 77), np.nan)
n_all = np.zeros(G); n_ok = np.zeros(G)
for i, k in enumerate(keys):
    e = g[k]; n_all[i] = e['n']; n_ok[i] = e['ok']
    if e['ok'] >= 5:
        FC = np.concatenate(e['FC'], 2); aP = np.vstack(e['aP']); S = np.concatenate(e['sp'], 2)
        fc[i] = FC.mean(2)[iu]
        ap[i] = aP.mean(0)
        sp[i] = S[:, alphaI, :].mean(1).mean(1)

os.makedirs(os.path.join(C.DERIVED_DIR, 'surrogates'), exist_ok=True)
out = os.path.join(C.DERIVED_DIR, 'surrogates', 'surrogate_groups.mat')
savemat(out, dict(cond=np.array([k[0] for k in keys], dtype=object), s=np.array([k[1] for k in keys], float),
                  n_all=n_all, n_ok=n_ok, fc_triu=fc, apow_mean=ap, spec_alpha_mean=sp,
                  info='T1w/T2w surrogate test, one row per (condition, surrogate map); see pipeline/reduce/r02_surrogates.py'),
        do_compression=True)
print(f'wrote {os.path.relpath(out, C.BASE_DIR)}: {G} groups')
