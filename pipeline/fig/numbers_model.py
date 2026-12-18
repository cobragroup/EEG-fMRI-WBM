#!/usr/bin/env python3
"""Model facts quoted in Methods, from data/model and data/derived/sensitivity.

- local T1w/T2w modulation: number of areas in which a connection is set to zero because the
  modulation would reverse its sign (PYR self-excitation, PV output, SST output);
- fits of the optimized model in the per-run definition used by the sensitivity and knockout
  analyses (mean over the 200 runs at the fitted setting of the sweep);
- number of settings per parameter that enter the relative sensitivity.
Writes results/numbers/model.txt.
"""
import os, sys
import numpy as np
from scipy.io import loadmat
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import config as C

lines = []
def out(s=''):
    print(s); lines.append(s)

m = loadmat(os.path.join(C.MODEL_DIR, 'modelCfg.mat'), squeeze_me=True)['modelCfg']
g = lambda k: m[k].item()
H = np.asarray(g('CHProxy'), float).ravel()          # z-scored T1w/T2w of the 41 areas
# factors (1 + H * g * sign) of model/WBM_WC_8pop.m (locCHE -1, locCHPV +1, locCHSST -1)
out('== local T1w/T2w modulation: areas with the connection set to zero (sign would reverse) ==')
out(f'PYR self-excitation {int(np.sum(1 - H * g("gCHLocE") < 0))} of {H.size}')
out(f'PV output {int(np.sum(1 + H * g("gCHLocPV") < 0))} of {H.size}')
out(f'SST output {int(np.sum(1 - H * g("gCHLocSST") < 0))} of {H.size}')

d = loadmat(os.path.join(C.DERIVED_DIR, 'sensitivity', 'sweep_summary.mat'))
nSteps = int(d['nStepsParam'].item())
fo = d['fit_at_optimum'].ravel()          # mean per-run fits of 200 runs at the fitted parameters (r10_sensitivity.m)
out('== optimized model, per-run fits averaged over 200 runs (sensitivity/knockout definition) ==')
out(f'R_EEG {fo[0]:.4f}  R_BOLD {fo[1]:.4f}  R_RelAlpha {fo[2]:.4f}')
out('== relative sensitivity ==')
out(f'settings per parameter {nSteps}; settings entering the variance {nSteps - 1} (lower bound excluded)')

with open(os.path.join(C.NUMBERS_DIR, 'model.txt'), 'w') as f:
    f.write('\n'.join(lines) + '\n')
