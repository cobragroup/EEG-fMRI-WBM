#!/usr/bin/env bash
# Pixel comparison of every generated figure with the figure in the paper.
# Usage: tests/compare_figures.sh            (all figures in figures/paper/)
#        tests/compare_figures.sh NAME.png   (one figure)
# Pass = identical size and 0 differing pixels (ImageMagick compare -metric AE, fuzz 0).
cd "$(dirname "$0")/.." || exit 2
names=("$@"); [ ${#names[@]} -eq 0 ] && names=($(cd figures/paper && ls *.png))
fail=0
for n in "${names[@]}"; do
  ref=figures/paper/$n; gen=results/figures/$n
  if [ ! -f "$gen" ]; then echo "MISSING  $n"; fail=1; continue; fi
  sr=$(identify -format '%wx%h' "$ref"); sg=$(identify -format '%wx%h' "$gen")
  if [ "$sr" != "$sg" ]; then echo "SIZE     $n  paper $sr  generated $sg"; fail=1; continue; fi
  ae=$(compare -metric AE "$ref" "$gen" null: 2>&1 | awk '{print $1}')
  if [ "$ae" = "0" ]; then echo "OK       $n"; else echo "DIFF     $n  $ae pixels"; fail=1; fi
done
exit $fail
