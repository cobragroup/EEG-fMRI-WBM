#!/usr/bin/env bash
# Render the hand-drawn microcircuit schematic of Figure 1B (microcircuit_overlay.svg) to the transparent
# overlay microcircuit_overlay.png used by pipeline/fig/methods_figure_v3.m. The PNG is in the repository,
# so this is needed only after editing the SVG.
#
# Headless Chromium renders the SVG2 arrow markers correctly (context-stroke, auto-start-reverse);
# ImageMagick/librsvg and resvg do not. The paper figure was rendered with playwright-core 1.63.0
# (its chromium-headless-shell build); other versions may differ in anti-aliasing.
#
#   npm install playwright-core@1.63.0
#   PLAYWRIGHT_BROWSERS_PATH=$PWD/browsers npx playwright-core install chromium-headless-shell
#   PLAYWRIGHT_BROWSERS_PATH=$PWD/browsers figures_src/methods/render_overlay.sh
#
# The SVG canvas holds the 8000 x 5625 MATLAB raster in an image slot 1262.7332 canvas units wide at
# (89.114861, 47.794983); the overlay is rendered at the scale where that slot equals the raster width
# and cropped to the slot.
set -euo pipefail
cd "$(dirname "$0")"
W=8000; H=5625
K=$(python3 -c "print($W/1262.7332)")
PW=$(python3 -c "print(round(1428*$K))")
OX=$(python3 -c "print(round(89.114861*$K))"); OY=$(python3 -c "print(round(47.794983*$K))")
node chromium_render.js microcircuit_overlay.svg _overlay_full.png "$PW"
convert _overlay_full.png -crop ${W}x${H}+${OX}+${OY} +repage microcircuit_overlay.png
rm -f _overlay_full.png
echo "written figures_src/methods/microcircuit_overlay.png"
