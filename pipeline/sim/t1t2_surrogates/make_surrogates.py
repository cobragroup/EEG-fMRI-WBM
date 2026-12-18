#!/usr/bin/env python3
"""BrainSMASH surrogates of the T1w/T2w map on the 41 left-hemisphere AAL areas (Table 1).

Variogram-matched surrogates (Burt et al. 2020) of the raw T1w/T2w values, with the precomputed
inter-area distance matrix data/atlas/AAL_distanceMat.mat (not the Euclidean distance between centroids,
which it correlates with at r = 0.96 over the 41 areas), nh=40 distance bins, pv=100, exponential
kernel, resampled from the real values.
Surrogates 1-100 were drawn with seed 0, surrogates 101-1000 with seed 1.
Writes results/sim/t1t2_surrogates/t1t2_surrogates.mat (real, surr, corr_with_real, params); the copy
used by the simulations is data/derived/model/t1t2_surrogates.mat (tests/test_model.m checks they agree).
The T1w/T2w map is covered by the HCP Data Use Terms (data/t1t2/NOTICE), and so are its surrogates.
"""
import os, sys
import numpy as np
from scipy.io import loadmat, savemat
from brainsmash.mapgen.base import Base
from brainsmash.mapgen.stats import pearsonr

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
import config as C

picks = C.AAL_PICKS
real = loadmat(os.path.join(C.T1T2_DIR, 'AAL90_T1T2.mat'))['AAL90_T1T2'].ravel()[picks]
D = loadmat(os.path.join(C.ATLAS_DIR, 'AAL_distanceMat.mat'))['distanceMat'][np.ix_(picks, picks)]
kw = dict(pv=100, nh=40, kernel='exp', resample=True)
surr = np.vstack([Base(x=real, D=D, seed=0, **kw)(n=100),
                  Base(x=real, D=D, seed=1, **kw)(n=900)])
r = np.array([pearsonr(real, s) for s in surr]).ravel()
out = os.path.join(C.RESULT_DIR, 'sim', 't1t2_surrogates'); os.makedirs(out, exist_ok=True)
savemat(os.path.join(out, 't1t2_surrogates.mat'),
        {'real': real[None, :], 'surr': surr, 'picks1': picks + 1, 'corr_with_real': r,
         'params': 'nh=40 pv=100 exp; 1-100 seed0, 101-1000 seed1'})
print(f'{len(surr)} surrogates; corr with real: median {np.median(r):+.3f}')
