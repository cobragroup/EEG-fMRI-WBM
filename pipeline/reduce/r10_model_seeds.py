#!/usr/bin/env python3
"""Effective random seeds of every run of the fresh-seed alpha-BOLD sweep (data/derived/model/).

Each run of the fresh-seed sweep was started with rng(seed, 'twister') with its own seed. The runs came
from batches that wrote the seed differently into the output chunks (stored = the 'seeds' variable):
  first batch, August (MetaCentrum)  stored 2000..26199 (unique per setup), rng(9e6 + stored)
  one local chunk                    setup 621, stored 6150..6174,           rng(5e7 + k*1000 + stored)
  full sweep (local)                 stored 1e7 + s,                         rng(5e7 + k*1000 + stored)
  full sweep (MetaCentrum)           stored 51e6 + k*1000 + s,               rng(9e6 + stored)
MetaCentrum ran the compiled task script, which calls rng(9e6 + stored); the local script calls
rng(5e7 + k*1000 + stored). Which batch wrote an August chunk is known from the task lists
(tasks_meta_fresh.txt, tasks_meta_fresh2.txt) and the record of the one local chunk in the August range.
Chunks whose effective seeds were already seen are duplicates and are skipped, as in the analysis.
Writes fresh_sweep_seeds.mat: setup (k over the 27 parameters, extra_entry.new_k), rng_seed (effective seed passed to rng), ok (stable run),
one row per run in the analysis, in the order the analysis reads them.
"""
import glob, os, re, sys
import numpy as np
from scipy.io import loadmat, savemat

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import config as C
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extra_entry as X   # the extra value at position 16 of the original vectors (see extra_entry.py)

if not C.RAW_DIR:
    sys.exit('Set WBM_RAW_ROOT to the original project folder.')
out_dir = os.path.join(C.RAW_DIR, 'pipelines', 'alpha_bold_sens_fresh', 'out')

LOCAL_AUGUST = {(621, 6150)}      # (setup, first stored seed) of the local chunk in the August range

def rng_seed(k, s, s_first):
    s = int(s)
    if s >= 51_000_000: return 9_000_000 + s                    # full sweep, MetaCentrum
    if 10_000_000 <= s < 11_000_000: return 50_000_000 + k * 1000 + s   # full sweep, local
    if (k, int(s_first)) in LOCAL_AUGUST: return 50_000_000 + k * 1000 + s
    return 9_000_000 + s                                         # August batch, MetaCentrum

K, SEED, OK = [], [], []
seen = set(); n_dup = 0
for fn in sorted(glob.glob(os.path.join(out_dir, 'setup*.mat'))):
    if fn.endswith('_smoke.mat'): continue
    k = int(re.search(r'setup(\d+)_', fn).group(1))             # original setting number
    if X.new_k(k) is None: continue                                 # setting of the extra value, left out
    d = loadmat(fn, variable_names=['seeds', 'ok'])
    sd = d['seeds'].ravel()
    eff = [rng_seed(k, s, sd[0]) for s in sd]
    if any(e in seen for e in eff): n_dup += 1; continue
    seen.update(eff)
    K += [X.new_k(k)] * len(eff); SEED += eff; OK += list(d['ok'].astype(bool).ravel())
K = np.array(K, dtype=np.int32); SEED = np.array(SEED, dtype=np.int64); OK = np.array(OK, dtype=bool)
assert len(np.unique(SEED)) == len(SEED)
savemat(os.path.join(C.DERIVED_DIR, 'model', 'fresh_sweep_seeds.mat'),
        {'setup': K.reshape(-1, 1), 'rng_seed': SEED.astype(np.float64).reshape(-1, 1), 'ok': OK.reshape(-1, 1),
         'info': 'fresh-seed alpha-BOLD sweep: one row per simulated run; rng(rng_seed, ''twister'') before the run'},
        do_compression=True)
print(f'{len(K)} runs in {len(np.unique(K))} setups, {OK.sum()} stable, {n_dup} duplicate chunks skipped')
