#!/usr/bin/env python3
"""Group-level empirical, atlas, connectivity and model files for data/.

Runs once on the original project folder (WBM_RAW_ROOT), after r00_model.m, and writes the files shipped in data/.
Only group averages leave the original data, with one exception: the band-passed alpha-BOLD
coupling in the superior occipital gyrus for each of the 72 subjects (one correlation per subject),
needed for Fig 4B, the test against zero and the Mann-Whitney test against the model.
"""
import os, shutil, sys
import numpy as np
from scipy.io import loadmat, savemat

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import config as C

raw = C.RAW_DIR
if not raw:
    sys.exit('Set WBM_RAW_ROOT to the original project folder.')
A = os.path.join(raw, 'data', 'AAL90')
RES = os.path.join(raw, 'results', 'WBM_20250424_2306_1hem_nGen_400_popSize_200_wfit_1MAD_28params_fitBOLD_EEG_relAlpha')

def save(path, **v):
    savemat(path, v, do_compression=True)
    print('wrote', os.path.relpath(path, C.BASE_DIR))

def copy(src, dst):
    shutil.copyfile(src, dst)
    print('copied', os.path.relpath(dst, C.BASE_DIR))

# empirical, group level
copy(os.path.join(A, 'bold', 'BOLD_FC_mean.mat'), os.path.join(C.EMPIRICAL_DIR, 'BOLD_FC_mean.mat'))
ra = loadmat(os.path.join(A, 'eeg', 'EEG_AlphaPowRelBroad.mat'))['EEG_AlphaPowRelBroad']     # 90 x 72
save(os.path.join(C.EMPIRICAL_DIR, 'EEG_AlphaPowRelBroad_mean.mat'),
     EEG_AlphaPowRelBroad=ra.mean(1, keepdims=True),
     info='relative broadband alpha power, mean over the 72 subjects (90 x 1, AAL90 order)')
# fit targets on the 41 areas, from the group data above and modelCfg (run r00_model.m first)
cfg = loadmat(os.path.join(C.MODEL_DIR, 'modelCfg.mat'), squeeze_me=True)['modelCfg']
fc41 = loadmat(os.path.join(A, 'bold', 'BOLD_FC_mean.mat'))['BOLD_FC_mean'][np.ix_(C.AAL_PICKS, C.AAL_PICKS)]
upper = np.triu(np.ones((41, 41), bool), 1)
spectra, alpha_areas = cfg['EEGspectra'].item(), cfg['alphaMax_I'].item().astype(int) - 1
save(os.path.join(C.EMPIRICAL_DIR, 'empirical_targets.mat'),
     fc_obs=fc41.flatten('F')[upper.flatten('F')].reshape(1, -1),
     spec_obs=spectra[:, alpha_areas].mean(1).reshape(1, -1),
     relA_obs=ra.mean(1)[C.AAL_PICKS].reshape(1, -1),
     info='group-level fit targets on the 41 areas: FC upper triangle in MATLAB column order (820), '
          'EEG spectrum averaged over the five areas with the highest relative alpha (77 bins), relative alpha (41)')
E = loadmat(os.path.join(raw, 'pipelines', 'alpha_bold_empirical', 'Reg2RegOrt_bp.mat'))
bp = E['Reg2RegCorr_bp']                                                                    # 90 x 90 x 72
sog = C.AAL_PICKS[C.SOG_IDX]
save(os.path.join(C.EMPIRICAL_DIR, 'alphaBOLD_bp.mat'),
     EmpCorr_EEGBOLD_bp=E['EmpCorr_EEGBOLD_bp'],
     Reg2RegCorr_bp_mean=bp.mean(2),
     SOG_bp_subjects=bp[sog, sog, :].reshape(-1, 1),
     info='alpha envelope - BOLD coupling, band-passed 0.008-0.09 Hz (AAL90 order). '
          'EmpCorr_EEGBOLD_bp and Reg2RegCorr_bp_mean are group level; SOG_bp_subjects holds the local coupling '
          'in the left superior occipital gyrus for each of the 72 subjects.')

# atlas
for f in ['AAL90_labels.mat', 'aalCentroids.mat', 'AAL_distanceMat.mat']:
    copy(os.path.join(A, f), os.path.join(C.ATLAS_DIR, f))
copy(os.path.join(RES, 'Print_brains', 'AAL2Yeo7_mapping.mat'), os.path.join(C.ATLAS_DIR, 'AAL2Yeo7_mapping.mat'))

# structural connectivity (Skoch et al. 2022, CC BY 4.0)
copy(os.path.join(A, 'sc', 'SCmat.mat'), os.path.join(C.SC_DIR, 'SCmat.mat'))
copy(os.path.join(A, 'delays', 'dwi_tracts_AAL_delays.mat'), os.path.join(C.SC_DIR, 'dwi_tracts_AAL_delays.mat'))

# T1w/T2w (HCP Data Use Terms)
copy(os.path.join(A, 'heterogeneity', 'AAL90_T1T2.mat'), os.path.join(C.T1T2_DIR, 'AAL90_T1T2.mat'))
