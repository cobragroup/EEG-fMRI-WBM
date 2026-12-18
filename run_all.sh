#!/usr/bin/env bash
# Reproduce every figure, table and number of the paper from data/ and check them against the paper.
#
# Needs: MATLAB R2024a (matlab on PATH or MATLAB=/path/to/matlab), Python 3 with numpy, scipy and
# brainsmash (pyproject.toml), ImageMagick, BrainNet Viewer 1.7 patched with
# tools/brainnet/patch_brainnet.sh (BRAINNET_VIEWER or external/BrainNetViewer), Inkscape 1.4.2
# (INKSCAPE) with the Carlito and Liberation Sans fonts (FONT_DIR if not installed).
# Pixel-identical figures are expected with MATLAB R2024a run as matlab -batch on Linux.
#
# Usage: ./run_all.sh            all figures, tables and numbers, then the tests
#        ./run_all.sh --no-tests
set -uo pipefail
cd "$(dirname "$0")"
MATLAB="${MATLAB:-matlab}"
PY="${PYTHON:-python3}"
fail=0
step() { echo; echo "=== $*"; }
run_py() { step "$1"; "$PY" "$1" || { echo "FAILED $1"; fail=1; }; }
# every MATLAB script in its own process: figure defaults set by one script must not leak into the next
run_m()  { step "$1"; "$MATLAB" -batch "run('$(pwd)/$1')" || { echo "FAILED $1"; fail=1; }; }

# numbers and tables (Python)
run_py pipeline/fig/alphabold_01_sweep_stats.py
run_py pipeline/fig/alphabold_02_paper_numbers.py
run_py pipeline/fig/alphabold_03_stats_optimum.py
run_py pipeline/fig/table1_surrogates.py
run_py pipeline/fig/insights_numbers.py
run_py pipeline/fig/numbers_model.py

# figures, tables and numbers (MATLAB)
run_m pipeline/fig/methods_figure_v3.m              # Fig 1
run_m pipeline/fig/fig2_sensitivity.m               # Fig 2
run_m pipeline/fig/fig3_sensitivity_detailed.m      # Fig 3 (about 10 min, 30 brain renders)
run_m pipeline/fig/numbers_sensitivity.m
run_m pipeline/fig/alphabold_04_Figure_alphaBOLD.m  # Fig 4
run_m pipeline/fig/fig5_knockout_panels.m           # Fig 5 data panels
run_m pipeline/fig/fig5_knockout_numbers.m
step pipeline/fig/fig5_knockout_compose.sh; bash pipeline/fig/fig5_knockout_compose.sh || { echo FAILED; fail=1; }   # Fig 5
run_m pipeline/fig/figure_FF_FB_SC.m                # Fig 6
run_m pipeline/fig/figS1_EEG_spectra.m              # Fig S1
run_m pipeline/fig/alphabold_05_Figure_supp_alphaBOLD_all.m   # Fig S2
run_m pipeline/fig/Figure_insights.m                # Fig S3-S5
run_m pipeline/fig/tables_S1_S2.m                   # Tables S1, S2

if [ "${1:-}" != "--no-tests" ]; then
  step "model/build_mex.m (C MEX model for tests/test_model.m)"
  "$MATLAB" -batch "run('$(pwd)/model/build_mex.m')" || fail=1
  step tests
  tests/compare_figures.sh || fail=1
  "$PY" tests/test_knockout_panels.py || fail=1
  "$MATLAB" -batch "run('$(pwd)/tests/test_model.m')" || fail=1
  if [ -n "${PAPER_DIR:-}" ]; then
    "$PY" tests/compare_tables.py "$PAPER_DIR/02_Article_Supplementary_submit.tex" || fail=1
    "$PY" tests/check_numbers.py "$PAPER_DIR" || fail=1
  else
    echo "PAPER_DIR not set: skipping the comparison of tables and numbers with the LaTeX source"
  fi
fi
echo; [ $fail -eq 0 ] && echo "ALL DONE, ALL CHECKS PASSED" || echo "SOME STEPS OR CHECKS FAILED"
exit $fail
