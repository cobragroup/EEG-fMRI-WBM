# Model

Laminar whole-brain model: 41 left-hemisphere AAL areas, 8 populations per area (PYR, PV, SST, VIP in a
superficial and a deep layer), firing-rate dynamics with a shared transfer function, noise, delayed
inter-areal feedforward/feedback input and thalamic input; EEG as a weighted sum of the populations,
BOLD through a hemodynamic response.

| File | What it is |
|---|---|
| `WBM_WC_8pop.m` + `wbm_inner_loop.c` | the model with the time loop in C (MEX). Used for the sensitivity sweep, the fresh-seed alpha-BOLD sweep and the T1w/T2w surrogate test. Build once with `build_mex.m`. |
| `matlab_reference/WBM_WC_8pop.m` | the same model in pure MATLAB. Used for the genetic-algorithm fit, the 200 runs at the fitted parameters and the knockouts. It draws its noise in a different order, so the same seed gives different (equally distributed) runs than the MEX model. |
| `modelCfgDefaults.m` | default configuration built from `data/` |
| `applyParams.m` | applies the 27 model parameters (`modelCfg.fitParamNames` order, Table S1) |

The fitted model is `applyParams(modelCfgDefaults(), modelCfg.fitParams)` with `modelCfg` from
`data/model/modelCfg.mat`; `tests/test_model.m` checks that this equals the configuration stored by the fit
and that a 20-s run reproduces the binary of the paper's sweeps bit by bit (Linux x86-64, GCC 8.5,
MATLAB R2024a). Simulations use `cfg.duration = 600` s, `dt = 1` ms.
