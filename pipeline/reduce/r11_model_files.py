#!/usr/bin/env python3
"""Simulation inputs for pipeline/sim, copied unchanged to data/derived/model/.

t1t2_surrogates.mat   BrainSMASH surrogates of the T1w/T2w map on the 41 areas (real map + 1000 surrogates),
                      made by pipeline/sim/t1t2_surrogates/make_surrogates.py; derived from the HCP T1w/T2w map
                      and covered by the HCP Data Use Terms (data/t1t2/NOTICE).
variables_FFFB_computations.mat
                      index and feedforward/feedback matrices of the model at the fitted parameters, used to
                      rebuild the feedforward/feedback input time series from the firing rates (model insights).
"""
import os, shutil, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import config as C

if not C.RAW_DIR:
    sys.exit('Set WBM_RAW_ROOT to the original project folder.')
RES = os.path.join(C.RAW_DIR, 'results', 'WBM_20250424_2306_1hem_nGen_400_popSize_200_wfit_1MAD_28params_fitBOLD_EEG_relAlpha')
for src, dst in [(os.path.join(C.RAW_DIR, 'pipelines', 't1t2_surrogates_v2', 'surrogates.mat'), 't1t2_surrogates.mat'),
                 (os.path.join(RES, 'variables_FFFB_computations.mat'), 'variables_FFFB_computations.mat')]:
    shutil.copyfile(src, os.path.join(C.DERIVED_DIR, 'model', dst))
    print('copied data/derived/model/' + dst)
