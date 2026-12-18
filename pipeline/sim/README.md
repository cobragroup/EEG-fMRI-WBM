# Simulations

These scripts regenerate the simulation outputs that `pipeline/reduce` turns into `data/derived`.
They are not needed to make the figures (the figures read `data/derived`), and most of them need a
cluster: one 600-s run takes about 1.5 min on one core (simulation ~11 s, analysis ~75 s) with the MEX
model, several minutes with the pure-MATLAB model. Build the MEX first: `model/build_mex.m`.
Outputs go to `results/sim/<pipeline>/`.

| Pipeline | Script | Model | Seeds | Runs | Used for |
|---|---|---|---|---|---|
| Genetic-algorithm fit | `ga/run_ga.m` | pure MATLAB | none (parallel GA); the result is `data/model/modelCfg.mat` | 53 generations x 200 (at most 400; stopped at a plateau), 600 s each | fitted parameters, Table S1 |
| Follow-up GA with the SOG alpha-BOLD coupling in the cost | `ga_followup/run_ga_followup.m` (`eval_task.m`, `job_eval.pbs`, PBS cluster) | MEX | initial population `rng('shuffle')`; every simulation `rng(6e7 + generation*1e5 + i)` | 27 generations x 200 x 20 (rerunning individual 1 of generation 1 gave its stored combined fit to 15 digits) | Methods only (no figure) |
| Runs at the fitted parameters | `optimum_runs/run_optimum_runs.m`, `collect_optimum_runs.m` | pure MATLAB | paper: none; here `rng(8e6 + s)` | 200 | GroupAllVals (reference in Fig 2, 3, 5), model insights (Fig S3-S5) |
| One-at-a-time sensitivity sweep | `sensitivity_sweep/run_sweep_task.m` (grid: `make_grid.m`) | MEX | `rng(9e6 + s)`, s = 1..200, same for every setup | 811 x 200 (1 fitted + 27 parameters x 30) | Fig 2, Fig 3, Fig S1 |
| Fresh-seed alpha-BOLD sweep | `alpha_bold_fresh/run_fresh_task.m` | MEX | per run, `data/derived/model/fresh_sweep_seeds.mat` | 138,400 (811 setups) | Fig 4, Fig S2, alpha-BOLD numbers |
| T1w/T2w surrogate test | `t1t2_surrogates/run_surr_task.m` (maps: `make_surrogates.py`) | MEX, map swapped per site (`WBM_WC_8pop_surrogate.m`, `surr_cfg.m`) | `rng(7e6 + s)`, s = 1..200, same for every map | 319,325 (`data/derived/model/t1t2_surrogate_tasks.txt`) | Table 1, Fig 1 (simulated panels) |
| Knockouts | `knockouts/run_knockouts.m` (`evalFitness.m`, `WBM_WC_8pop_knockout.m`) | pure MATLAB with switches | paper: none; here `rng(4e6 + k)` | 10 per knockout | Fig 5 |

`sim_features.m` is the per-run analysis shared by both sweeps (alpha envelope/BOLD coupling, BOLD FC,
relative alpha power, EEG spectra).

**Reproducibility.** With the seeds above, the sweeps and the surrogate test reproduce the stored runs:
rerunning one stored run of each gave identical EEG spectra and relative alpha, and BOLD-derived values
within 1e-11 (local runs) or 2e-8 (runs made on MetaCentrum with the compiled task script). The GA, the
200 runs at the fitted parameters and the knockouts were run without seeds in the paper, so their reruns
match in distribution only; the seeds added here make new runs reproducible.
