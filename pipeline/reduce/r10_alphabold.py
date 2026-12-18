#!/usr/bin/env python3
"""Reduce the fresh-seed alpha-BOLD sweep (pipelines/alpha_bold_sens_fresh/out, 6.4 GB) to data/derived/alphabold/.

Every simulation of the sweep has its own noise seed: setting k (0 = optimized parameters, 1-810 = one-at-a-time
steps of grid.mat), 200 runs each, saved in chunks of 25 runs. A run is stable when ok = 1. The chunk handling
(unreadable or duplicate chunks skipped, duplicates found by the effective rng seed) is the one used for the paper.

Written:
  grid.mat     the sweep grid over the 27 parameters (extra_entry.grid27): parameter names, bounds, optimized values, value of every setting
  sweep.mat    per stable run (after removing duplicate chunks): setting k, seed, local alpha-BOLD coupling of the
               superior occipital gyrus (sog) and of the five areas with the most negative empirical local
               coupling (occ_diag, areas occ_idx); per setting: runs in total and stable, mean over runs of the
               local coupling of every area (diag_mean), median over runs of the coupling maps of the five areas
               with the highest empirical relative alpha (ab_median_alpha, areas alpha_idx), mean simulated BOLD FC
               (upper triangle, fc_mean_iu), mean alpha power (apow_mean) and mean spectrum over the alpha areas
               (spec_mean).
  fig_runs.mat local coupling of the superior occipital gyrus per run as the figure scripts read it (all files of a
               setting, stable runs without NaN, no duplicate removal), stored only when it differs from sweep.mat.
  empirical_medians.mat  medians over the 72 subjects of the coupling (group level): local coupling of each area,
               full 41 x 41 matrix
  optimum.mat  full coupling matrices of the 200 runs at the optimized parameters (setting 0), 41 x 41 x 200.
"""
import glob, os, re, shutil, sys
import numpy as np
from scipy.io import loadmat, savemat

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import config as C
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extra_entry as X   # the extra value at position 16 of the original vectors (see extra_entry.py)

raw = C.RAW_DIR
if not raw:
    sys.exit('Set WBM_RAW_ROOT to the original project folder.')
OUT = os.path.join(C.DERIVED_DIR, 'alphabold'); os.makedirs(OUT, exist_ok=True)
fresh = os.path.join(raw, 'pipelines', 'alpha_bold_sens_fresh', 'out')
savemat(os.path.join(OUT, 'grid.mat'), X.grid27(loadmat(os.path.join(raw, 'pipelines', 'alpha_bold_sens', 'grid.mat'))))

picks = C.AAL_PICKS
ra = loadmat(os.path.join(raw, 'data/AAL90/eeg/EEG_AlphaPowRelBroad.mat'))['EEG_AlphaPowRelBroad'][picks].mean(1)
alphaI = np.argsort(ra)[-5:]
Cemp = loadmat(os.path.join(raw, 'pipelines', 'alpha_bold_empirical', 'Reg2RegOrt_bp.mat'))['EmpCorr_EEGBOLD_bp'][np.ix_(picks, picks)]
occI = np.argsort(np.diag(Cemp))[:5]
iu = np.triu_indices(41, 1)

def eff_seed(k, s):
    s = int(s)
    if s >= 51_000_000: return 9_000_000 + s
    if 10_000_000 <= s < 11_000_000: return 50_000_000 + k * 1000 + s
    return ('aug', k, s)

runs = {}; figruns = {}; seen = set()
for fn in sorted(glob.glob(os.path.join(fresh, 'setup*.mat'))):
    if fn.endswith('_smoke.mat'): continue
    k0 = int(re.search(r'setup(\d+)_', fn).group(1))           # original setting number
    k = X.new_k(k0)
    if k is None: continue                                     # setting of the extra value (no effect), left out
    try: d = loadmat(fn)
    except Exception as e: print('unreadable chunk skipped:', os.path.basename(fn), e); continue
    ok = d['ok'].astype(bool).ravel()
    okf = ok & ~np.isnan(d['abmat']).any(axis=(0, 1))          # figure scripts: stable and no NaN, every file
    figruns.setdefault(k, []).append(d['abmat'][C.SOG_IDX, C.SOG_IDX, okf])
    eff = [eff_seed(k0, s) for s in d['seeds'].ravel()]
    if any(e in seen for e in eff): print('duplicate chunk skipped:', os.path.basename(fn)); continue
    seen.update(eff)
    g = runs.setdefault(k, {'ab': [], 'FC': [], 'aPow': [], 'sp': [], 'n_all': 0, 'seeds': []}); g['seeds'].append(d['seeds'].ravel()[ok])
    g['ab'].append(d['abmat'][:, :, ok]); g['FC'].append(d['FC'][:, :, ok]); g['aPow'].append(d['aPow'][ok]); g['n_all'] += len(ok)
    if 'spec' in d: g['sp'].append(d['spec'][:, alphaI, :][:, :, ok].mean(1))

ks = sorted(runs); K = len(ks)
n_all = np.array([runs[k]['n_all'] for k in ks]); n_stable = np.array([sum(a.shape[2] for a in runs[k]['ab']) for k in ks])
run_k, run_seed, run_sog, run_occ = [], [], [], []
diag_mean = np.full((K, 41), np.nan); ab_med = np.full((K, 5, 41), np.nan); fc_iu = np.full((K, iu[0].size), np.nan)
apow = np.full((K, 41), np.nan); spec = np.full((K, 77), np.nan)
for i, k in enumerate(ks):
    g = runs[k]
    ab = np.concatenate(g['ab'], 2); FC = np.concatenate(g['FC'], 2); aP = np.vstack(g['aPow']); n = ab.shape[2]
    run_k.append(np.full(n, k)); run_seed.append(np.concatenate(g['seeds'])); run_sog.append(ab[C.SOG_IDX, C.SOG_IDX, :])
    run_occ.append(np.array([[ab[j, j, s] for j in occI] for s in range(n)]).reshape(n, 5))
    if n == 0: continue
    diag_mean[i] = np.array([np.diag(ab[:, :, s]) for s in range(n)]).mean(0)
    ab_med[i] = np.median(ab[alphaI, :, :], 2)
    fc_iu[i] = FC.mean(2)[iu]; apow[i] = aP.mean(0)
    if g['sp']: spec[i] = np.concatenate(g['sp'], 1).mean(1)
savemat(os.path.join(OUT, 'sweep.mat'), dict(
    k=np.array(ks).reshape(-1, 1), n_all=n_all.reshape(-1, 1), n_stable=n_stable.reshape(-1, 1),
    run_k=np.concatenate(run_k).reshape(-1, 1), run_seed=np.concatenate(run_seed).reshape(-1, 1),
    run_sog=np.concatenate(run_sog).reshape(-1, 1), run_occ_diag=np.vstack(run_occ),
    occ_idx=occI.reshape(1, -1), alpha_idx=alphaI.reshape(1, -1),
    diag_mean=diag_mean, ab_median_alpha=ab_med, fc_mean_iu=fc_iu, apow_mean=apow, spec_mean=spec,
    info='fresh-seed alpha-BOLD sweep reduced by pipeline/reduce/r10_alphabold.py; indices 0-based, k = setting '
         '(0 optimized, 1-810 grid.mat rows 2-811, 27 parameters)'), do_compression=True)
print(f'sweep.mat: {K} settings, {sum(len(r) for r in run_k)} stable runs')

# figure-script view (no duplicate removal, NaN filter): store only if it differs
diff = [k for k in figruns if k not in runs or not np.array_equal(np.concatenate(figruns[k]), np.concatenate(runs[k]['ab'], 2)[C.SOG_IDX, C.SOG_IDX, :])]
print('settings where the figure view differs:', diff)
if diff:
    savemat(os.path.join(OUT, 'fig_runs.mat'), dict(k=np.array(diff).reshape(-1, 1),
            sog=np.array([np.concatenate(figruns[k]) for k in diff], dtype=object).reshape(-1, 1)), do_compression=True)

# optimum: setting 0, all files, stable runs, no duplicate removal (as the statistics of the optimum)
fs = sorted(glob.glob(os.path.join(fresh, 'setup0000_*.mat')))
A = np.concatenate([loadmat(f)['abmat'] for f in fs], axis=2)
ok = np.concatenate([loadmat(f)['ok'].ravel() for f in fs]).astype(bool)
savemat(os.path.join(OUT, 'optimum.mat'), dict(abmat=A[:, :, ok],
        info='alpha envelope - BOLD coupling matrices (41 x 41, row = alpha area, column = BOLD area) of the stable '
             'runs at the optimized parameters, fresh seeds'), do_compression=True)
print(f'optimum.mat: {A[:, :, ok].shape[2]} runs from {len(fs)} files')

# empirical: medians over the 72 subjects of the band-passed coupling (group-level statistics): the local coupling of
# every area (ranks the superior occipital gyrus among the 41 areas) and the whole 41 x 41 matrix (the empirical
# occipital map of the map test is the median over subjects, as in the paper: r_s = 0.02, p = 0.44)
E = loadmat(os.path.join(raw, 'pipelines', 'alpha_bold_empirical', 'Reg2RegOrt_bp.mat'))
Rbp = E['Reg2RegCorr_bp'][np.ix_(picks, picks)]
med = np.median(np.array([np.diagonal(Rbp[:, :, s]) for s in range(Rbp.shape[2])]), 0)
savemat(os.path.join(OUT, 'empirical_medians.mat'), dict(diag_median_bp=med.reshape(-1, 1), Reg2RegCorr_bp_median=np.median(Rbp, 2),
        info='band-passed alpha-BOLD coupling on the 41 areas, median over the 72 subjects: local coupling of each area '
             '(diag_median_bp) and the full matrix (row = alpha area, column = BOLD area)'), do_compression=True)
print('empirical_medians.mat written')
