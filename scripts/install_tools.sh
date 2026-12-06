#!/usr/bin/env bash
# Usage:
#   scripts/install_tools.sh
#
# Installs the external evaluation tools into tools/ (not tracked in git):
#   tools/TMscore           TM-score (Zhang lab), compiled from source: RMSD, TM-score, GDT_TS
#   tools/ost/bin/ost       OpenStructure (bioconda) for lDDT
# Requires g++, wget and conda.
set -euo pipefail

cd "$(dirname "$0")/.."
mkdir -p tools

if [[ ! -x tools/TMscore ]]; then
    wget -nc -P tools https://zhanggroup.org/TM-score/TMscore.cpp
    # -static does not work on macOS
    g++ -O3 -ffast-math -o tools/TMscore tools/TMscore.cpp -lm
fi

if [[ ! -x tools/ost/bin/ost ]]; then
    conda create -y -p tools/ost -c conda-forge -c bioconda openstructure
fi

echo "TMscore: tools/TMscore"
echo "ost:     tools/ost/bin/ost"
