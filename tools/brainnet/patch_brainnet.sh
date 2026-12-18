#!/usr/bin/env bash
# Prepare BrainNet Viewer (version 1.7, release 20191031; Xia et al. 2013, https://www.nitrc.org/projects/bnv/)
# for the figure scripts. BrainNet Viewer is not redistributed here.
#
# The brain renders in the paper were made with whitebg() disabled in BrainNet.m (14 calls), so that
# BrainNet does not recolour the figure background before the brain is copied into a subplot.
# This script applies exactly that change to an unpacked copy.
#
# Usage: tools/brainnet/patch_brainnet.sh /path/to/BrainNetViewer_20191031
set -euo pipefail
d=${1:?usage: patch_brainnet.sh /path/to/BrainNetViewer_20191031}
f="$d/BrainNet.m"
[ -f "$f" ] || { echo "no BrainNet.m in $d" >&2; exit 1; }
n=$(grep -c '^[[:space:]]*whitebg(gcf,EC.bak.color);' "$f" || true)
sed -i 's/^\([[:space:]]*\)whitebg(gcf,EC.bak.color);/\1%whitebg(gcf,EC.bak.color);/' "$f"
echo "commented out $n whitebg calls in $f (expected 14 on a fresh copy, 0 if already patched)"
