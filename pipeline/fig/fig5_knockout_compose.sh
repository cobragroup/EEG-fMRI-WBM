#!/usr/bin/env bash
# fig5_knockout_compose.sh — render Fig 5 (results/figures/figure6_knockout_final.png).
#
# The figure is composed in Inkscape (figures_src/knockout/knockout_figure_final.svg): the circuit
# diagrams of panels A and C, the panel titles and labels, and the data panels of B and D, which
# are the SVGs written by pipeline/fig/fig5_knockout_panels.m (tests/test_knockout_panels.py checks
# that the panels in the composition are those panels). This script exports the composition.
#
# Requires Inkscape 1.4.2 (e.g. the AppImage from inkscape.org; set INKSCAPE to its path) and the
# fonts Carlito and Liberation Sans (metric-compatible with Calibri and Arial, used in the SVG).
# If they are not installed system-wide, set FONT_DIR to a folder that holds their .ttf files.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
INKSCAPE="${INKSCAPE:-inkscape}"
OUT="$ROOT/results/figures/figure6_knockout_final.png"
TMP="$ROOT/results/tmp_fig5"
mkdir -p "$ROOT/results/figures" "$TMP"

# Calibri -> Carlito, Arial -> Liberation Sans
cat > "$TMP/fonts.conf" <<EOF
<?xml version="1.0"?>
<!DOCTYPE fontconfig SYSTEM "fonts.dtd">
<fontconfig>
  <include ignore_missing="yes">/etc/fonts/fonts.conf</include>
  ${FONT_DIR:+<dir>$FONT_DIR</dir>}
  <cachedir>$TMP/fontcache</cachedir>
  <alias><family>Calibri</family><prefer><family>Carlito</family></prefer></alias>
  <alias><family>calibri</family><prefer><family>Carlito</family></prefer></alias>
  <alias><family>Arial</family><prefer><family>Liberation Sans</family></prefer></alias>
</fontconfig>
EOF

FONTCONFIG_FILE="$TMP/fonts.conf" "$INKSCAPE" "$ROOT/figures_src/knockout/knockout_figure_final.svg" \
  --export-area-drawing --export-width=2897 \
  --export-background=white --export-background-opacity=1 \
  --export-filename="$OUT" 2>/dev/null
echo "wrote ${OUT#$ROOT/}"
