# EEG-fMRI-WBM

Code and group-level data for the study:
> Jiricek S, Chien VSC, Schmidt H, Koudelka V, Marecek R, Sánchez SM, Mantini D, Hlinka J.
> *A laminar spatially heterogeneous whole-brain model captures resting-state EEG and fMRI.*

The repository regenerates every figure, table and result number of the paper from the data in
`data/`, and contains the model and the simulation pipelines that produced those data.
`run_all.sh` runs everything and checks the output against the paper: each figure must match the
published PNG pixel for pixel, each table row by row, and each quoted number after rounding.

---

## Repository structure

```
EEG-fMRI-WBM/
├── config.m / config.py   paths and constants (MATLAB and Python mirrors)
├── run_all.sh             all figures, tables and numbers, then the tests
├── data/                  inputs, tracked in git (see data/LICENSE)
│   ├── empirical/         group-level EEG-fMRI features of 72 subjects
│   ├── atlas/             AAL90 labels, centroids, distances, AAL-to-Yeo-7 mapping
│   ├── sc/                structural connectivity and tract lengths (Škoch et al. 2022)
│   ├── t1t2/              T1w/T2w map (HCP Data Use Terms, see data/t1t2/NOTICE)
│   ├── model/             model configuration with the 27 fitted parameters
│   └── derived/           reduced simulation outputs read by the figure scripts
├── model/                 whole-brain model (C MEX and MATLAB), parameter handling
├── pipeline/
│   ├── sim/               simulations (cluster scale), see pipeline/sim/README.md
│   ├── reduce/            raw simulation outputs -> data/derived (needs the raw outputs)
│   └── fig/               figures, tables and numbers of the paper
├── figures_src/           hand-drawn layers (Fig 1 schematic, Fig 5 composition)
├── figures/paper/         the figures as published (reference for the tests)
├── tools/                 colormaps, BrainNet Viewer helpers
├── tests/                 pixel, table, number and model tests
└── results/               generated output (not tracked)
```

---

## Requirements

| Software | Version used | Needed for |
|---|---|---|
| MATLAB | R2024a with Signal Processing and Statistics and Machine Learning toolboxes; Global Optimization and Parallel Computing toolboxes for the GA only | figures, model, simulations |
| Python | 3.12 with the packages pinned in `pyproject.toml` (`uv sync`) | statistics, tables |
| BrainNet Viewer | 1.7 (release 20191031), [nitrc.org/projects/bnv](https://www.nitrc.org/projects/bnv/) | brain renders in Fig 1, 3, S3-S5 |
| ImageMagick | 6.9 (`convert`, `compare`, `identify`) | Fig 1 composite, pixel tests |
| Inkscape | 1.4.2 | Fig 5 export |
| Fonts | Carlito, Liberation Sans | Fig 5 (metric-compatible with Calibri and Arial) |

BrainNet Viewer is not redistributed. Download it, then apply the one change used for the paper's
renders (14 `whitebg` calls disabled so the figure background is not recoloured):

```bash
unzip BrainNetViewer_20191031.zip -d external/
mv external/BrainNetViewer_20191031 external/BrainNetViewer
tools/brainnet/patch_brainnet.sh external/BrainNetViewer
```

(or set `BRAINNET_VIEWER` to its folder).

---

## Reproducing the paper

```bash
uv sync
MATLAB=/path/to/matlab INKSCAPE=/path/to/inkscape PAPER_DIR=/path/to/latex/source ./run_all.sh
```

This takes about 30 minutes, most of it the brain renders of Fig 3. Each MATLAB script runs in its
own `matlab -batch` process. The figures are pixel-identical to the published ones with MATLAB
R2024a run as `matlab -batch` on Linux; another MATLAB version, operating system or a desktop session
can change font rendering and figure size, giving visually identical figures with pixel differences.
`PAPER_DIR` (the LaTeX source of the paper) is only needed for the table and number checks.

| Paper | Script (`pipeline/fig/`) | Output (`results/`) |
|---|---|---|
| Fig 1 | `methods_figure_v3.m` | `figures/methods_figure_v3.png` |
| Fig 2 | `fig2_sensitivity.m` | `figures/Figure_sobol_manuscript.png` |
| Fig 3 | `fig3_sensitivity_detailed.m` | `figures/Figure_sobol_detailed_manuscript.png` |
| Fig 4 | `alphabold_04_Figure_alphaBOLD.m` (after `alphabold_01_sweep_stats.py`) | `figures/Figure_alphaBOLD.png` |
| Fig 5 | `fig5_knockout_panels.m`, `fig5_knockout_compose.sh` | `figures/figure6_knockout_final.png` |
| Fig 6 | `figure_FF_FB_SC.m` | `figures/figure_FF_FB_SC.png` |
| Table 1 | `table1_surrogates.py` | `tables/table1_surrogates.tex` |
| Fig S1 | `figS1_EEG_spectra.m` | `figures/EEG_spectra_supp.png` |
| Fig S2 | `alphabold_05_Figure_supp_alphaBOLD_all.m` | `figures/Figure_supp_alphaBOLD_all.png` |
| Fig S3-S5 | `Figure_insights.m` | `figures/Figure_insights_*_stat.png` |
| Tables S1, S2 | `tables_S1_S2.m` | `tables/table_S1_parameters.tex`, `table_S2_areas.tex` |
| Numbers in the text | `alphabold_01..03_*.py`, `numbers_sensitivity.m`, `fig5_knockout_numbers.m`, `table1_surrogates.py`, `insights_numbers.py` | `numbers/*.txt` |

Fig 5 is exported from its Inkscape composition (`figures_src/knockout/`), which holds the hand-drawn
circuit diagrams and the data panels; `tests/test_knockout_panels.py` checks that the data panels in
the composition are the ones `fig5_knockout_panels.m` draws from `data/derived/knockout`. The
schematic of Fig 1B is a hand-drawn layer (`figures_src/methods/`) composited onto the MATLAB figure.

### Tests

| Test | Checks |
|---|---|
| `tests/compare_figures.sh` | every figure in `results/figures` against `figures/paper`, 0 differing pixels |
| `tests/compare_tables.py` | Tables S1 and S2 against the supplementary LaTeX, row by row |
| `tests/check_numbers.py` | every result number in the text against `results/numbers`, Table 1 verbatim |
| `tests/test_knockout_panels.py` | Fig 5 data panels in the composition against the regenerated panels |
| `tests/test_model.m` | fitted configuration, sweep grid, and a 20-s simulation against reference hashes |

---

## Data

All data are group-level, with one exception: the alpha-BOLD coupling of the superior occipital
gyrus for each of the 72 subjects (one correlation per subject, `data/empirical/alphaBOLD_bp.mat`),
which Fig 4B and the tests against zero and against the model use. Raw and preprocessed EEG-fMRI
data are not shared here.

`data/derived` holds the simulation outputs in the reduced form the figures read (per-setting
averages and percentiles, per-run values only where a test uses them). The scripts in
`pipeline/reduce` made them from the original outputs (about 19 GB), which are not distributed; they
document every reduction and can be rerun after regenerating the simulations with `pipeline/sim`.

## Simulations and seeds

`pipeline/sim/README.md` lists every simulation pipeline, its seeds and its size. The sensitivity
sweep, the fresh-seed alpha-BOLD sweep and the T1w/T2w surrogate test were run with recorded seeds and
reproduce the stored runs. The genetic algorithm, the 200 runs at the fitted parameters and the
knockouts were run without fixed seeds; their reruns match the stored results in distribution only.
The full set of simulations needs a cluster (several thousand CPU hours).

---

## License

Code: GNU Affero General Public License v3.0, see `LICENSE`.
Data: see `data/LICENSE` (CC BY 4.0 for the data of this study and the structural connectivity;
HCP Open Access Data Use Terms for the T1w/T2w map).
BrainNet Viewer, BrainSMASH and the other tools keep their own licenses and are not redistributed.
