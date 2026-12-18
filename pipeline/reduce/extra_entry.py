"""The extra value in the stored simulation outputs.

The paper's optimization and parameter sweeps also varied one extra value, at position 16 of their
28-entry parameter vectors: a weight on the PV populations in the EEG readout. The EEG is read out from
the PYR populations, so this value had no effect on the simulations (runs that differ only in it are
identical). It is not a model parameter, and the reduced data in data/ leave it out: parameter vectors
have the 27 model parameters, and the 30 sweep settings that varied it are dropped. Sweep settings are
numbered k = (parameter - 1) * 30 + step over the 27 parameters (k = 0: the fitted parameters); the
original outputs use the 28-entry numbering, in which the dropped settings are 451-480.
"""
import numpy as np

POS = 16                      # 1-based position of the extra value in the original vectors
NAME = 'somDip'
N_STEPS = 30
DROPPED = range((POS - 1) * N_STEPS + 1, POS * N_STEPS + 1)     # original settings 451..480


def new_k(k_orig):
    """Setting number over the 27 parameters for an original setting, None for a dropped one."""
    k_orig = int(k_orig)
    if k_orig in DROPPED:
        return None
    return k_orig - N_STEPS if k_orig > DROPPED[-1] else k_orig


def drop_col(a):
    """Remove the extra value from 28-entry vectors (last axis)."""
    return np.delete(np.asarray(a), POS - 1, axis=-1)


def grid27(G):
    """Sweep grid over the 27 parameters from the original grid.mat dict (theta_grid 841 x 28, ...)."""
    pidx = np.asarray(G['param_idx']).ravel()
    keep = pidx != POS
    newp = np.where(pidx > POS, pidx - 1, pidx)[keep]
    names = [str(np.asarray(n).ravel()[0]).strip() for n in np.asarray(G['names']).ravel()]
    del names[POS - 1]
    out = dict(theta_grid=drop_col(G['theta_grid'])[keep], param_idx=newp.reshape(1, -1).astype(np.asarray(G['param_idx']).dtype),
               step_idx=np.asarray(G['step_idx']).ravel()[keep].reshape(1, -1),
               value=np.asarray(G['value']).ravel()[keep].reshape(1, -1),
               names=np.array(names, dtype=object).reshape(1, -1),
               lb=drop_col(np.asarray(G['lb']).ravel()).reshape(1, -1), ub=drop_col(np.asarray(G['ub']).ravel()).reshape(1, -1),
               winner=drop_col(np.asarray(G['winner']).ravel()).reshape(1, -1))
    return out
