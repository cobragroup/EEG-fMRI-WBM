#!/usr/bin/env python3
"""Numbers quoted in the text for the model insights (Results 'Model insights', Discussion, Fig S3 and S5).

Reads the BrainSMASH statistics in data/derived/insights/brainsmash_statistics/ (Spearman r with T1w/T2w,
node strength and the seven Yeo networks; two-sided surrogate p from 10,000 BrainSMASH surrogates; FDR flags,
Benjamini-Hochberg within each feature group) and writes results/numbers/insights_numbers.txt.
q-values are the Benjamini-Hochberg adjusted p-values within the same group as the FDR flags in the files
(the 45 band-power tests, 5 bands x 9 features).
"""
import os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import config as C

D = os.path.join(C.DERIVED_DIR, 'insights', 'brainsmash_statistics')
lines = []
def out(s=''):
    print(s); lines.append(s)

def bh_q(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    r = np.empty(n); r[o] = np.minimum(q, 1); return r

# The statistics files were computed from maps exported from the same 200-run averages that the figures
# use (data/derived/insights/insights_means.mat); check that the Spearman r with T1w/T2w is reproduced.
from scipy.io import loadmat
from scipy.stats import spearmanr
M = loadmat(os.path.join(C.DERIVED_DIR, 'insights', 'insights_means.mat'))
cfg = loadmat(os.path.join(C.MODEL_DIR, 'modelCfg.mat'), squeeze_me=True)['modelCfg']
freqs = np.asarray(cfg['f'].item()).ravel(); t1t2 = np.asarray(cfg['CHProxy'].item()).ravel()
E = M['EEGpower_mean']
band_r = {b: spearmanr(E[(freqs >= lo) & (freqs <= hi)].sum(0) / E.sum(0), t1t2)[0]
          for b, (lo, hi) in {'delta': (1, 4), 'theta': (4, 8), 'alpha': (8, 12), 'beta': (12, 30), 'gamma': (30, 40)}.items()}
pvsst_r = spearmanr(M['RatesMeanAll'][:, 1] / M['RatesMeanAll'][:, 2], t1t2)[0]

bp = pd.read_csv(os.path.join(D, 'bandpower_9features_statistics.csv'))
bp['q'] = bh_q(bp['p_surrogate'])
assert ((bp['q'] <= 0.05) == bp['sig_FDR']).all(), 'q-values disagree with the stored FDR flags'
out('== simulated EEG band power vs T1w/T2w (Fig S3B), q = BH over the 45 band-power tests ==')
for b in ['delta', 'theta', 'alpha', 'beta', 'gamma']:
    r = bp[(bp.band == b) & (bp.feature == 'T1/T2')].iloc[0]
    assert abs(r.r - band_r[b]) < 1e-12, (b, r.r, band_r[b])
    out(f'{b:6s} r_s {r.r:+.2f}  p_surr {r.p_surrogate:.4f}  q {r.q:.2f}  FDR {bool(r.sig_FDR)}')

pr = pd.read_csv(os.path.join(D, 'population_ratios_9features_statistics.csv'))
r = pr[(pr.ratio_name == 'PV/SOM (sup)') & (pr.feature == 'T1/T2')].iloc[0]
assert abs(r.r - pvsst_r) < 1e-12, (r.r, pvsst_r)
out('== superficial PV/SST mean firing-rate ratio vs T1w/T2w (Fig S5B) ==')
out(f'r_s {r.r:.2f}  p_surr {r.p_surrogate:.4f} (smallest possible two-sided p with 10,000 surrogates: {2/10001:.4f})  FDR {bool(r.sig_FDR)}')

fr = pd.read_csv(os.path.join(D, 'firingrates_9features_statistics.csv'))
out('== firing rates vs node strength (Fig S4B): r_s per population and measure ==')
for m in ['Mean', 'STD']:
    s = fr[(fr.feature == 'Degree') & (fr.measure == m)]
    out(f'{m:4s} ' + '  '.join(f'{p} {v:+.2f}{"*" if f else ""}' for p, v, f in zip(s.population, s.r, s.sig_FDR)) + '   (* FDR)')

cb = pd.read_csv(os.path.join(D, 'connectivity_blocks_2features_statistics.csv'))
out('== local microcircuit FC (Fig S5C): connections with FDR-significant correlation ==')
for feat in ['T1/T2', 'Node Degree']:
    s = cb[cb.feature == feat]
    out(f'{feat:11s} {int(s.sig_FDR.sum())} of {len(s)} FDR, {int(s.sig_uncorr.sum())} uncorrected p < 0.05')

os.makedirs(C.NUMBERS_DIR, exist_ok=True)
with open(os.path.join(C.NUMBERS_DIR, 'insights_numbers.txt'), 'w') as f:
    f.write('\n'.join(lines) + '\n')
