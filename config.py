"""EEG-fMRI-WBM — central configuration (Python mirror of config.m).

Paths are resolved from this file's location, so nothing needs editing.
"""
import os
import numpy as np

BASE_DIR      = os.path.dirname(os.path.abspath(__file__))
DATA_DIR      = os.path.join(BASE_DIR, "data")
EMPIRICAL_DIR = os.path.join(DATA_DIR, "empirical")
ATLAS_DIR     = os.path.join(DATA_DIR, "atlas")
SC_DIR        = os.path.join(DATA_DIR, "sc")
T1T2_DIR      = os.path.join(DATA_DIR, "t1t2")
MODEL_DIR     = os.path.join(DATA_DIR, "model")
DERIVED_DIR   = os.path.join(DATA_DIR, "derived")
RESULT_DIR    = os.path.join(BASE_DIR, "results")
FIGURES_DIR   = os.path.join(RESULT_DIR, "figures")
TABLES_DIR    = os.path.join(RESULT_DIR, "tables")
NUMBERS_DIR   = os.path.join(RESULT_DIR, "numbers")

# Raw simulation outputs: needed only by pipeline/reduce (not distributed).
RAW_DIR = os.environ.get("WBM_RAW_ROOT", "")

# 41 modelled areas: left-hemisphere AAL90 areas without the subcortical ones (0-based)
AAL_PICKS = np.r_[np.arange(0, 70), np.arange(78, 90)][::2]
SOG_IDX = 24   # superior occipital gyrus among the 41 areas (0-based)

for _d in (FIGURES_DIR, TABLES_DIR, NUMBERS_DIR):
    os.makedirs(_d, exist_ok=True)
