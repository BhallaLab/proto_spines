#!/bin/bash
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
#
# Make every figure of the paper from the data stored in the repository, and
# compare each with the committed copy (protospine_Figs/<Fig>/<Fig>.png).
# Needs only the packages in requirements.txt: no MOOSE, no simulations.
#
#   ./make_all_figures.sh             # all figures, into ./figures/
#   ./make_all_figures.sh SuppFig     # only those whose name contains "SuppFig"
#   PYTHON=/path/to/python3 ./make_all_figures.sh
#
# The committed figures are left alone. Side outputs (separate kymographs,
# panel tables) are written next to the figures in ./figures/ or, for a few
# tables, in the figure folder (git-ignored). Movies are not remade: see
# protospine_Figs/Movies/README.md.
set -u
ROOT="$(cd "$(dirname "$0")" && pwd)"
FIGS="$ROOT/protospine_Figs"
OUT="$ROOT/figures"
mkdir -p "$OUT"
export MPLBACKEND=Agg
PY="${PYTHON:-python3}"
NEEDED="import numpy, scipy, pandas, matplotlib, PIL"
if ! "$PY" -c "$NEEDED" 2> /dev/null; then
    echo "$PY lacks some of numpy, scipy, pandas, matplotlib, pillow:"
    echo "    pip install -r requirements.txt     (or PYTHON=/path/to/python3 $0)"
    exit 1
fi
echo "Using $(command -v "$PY") ($("$PY" --version 2>&1))"
FILTER="${1:-}"

#   name        folder      command (writes $OUT/<name>.png)
ENTRIES=(
    "Fig1       |Fig1      |plot_fig1.py"
    "Fig2       |Fig2      |plot_fig2.py"
    "Fig3       |Fig3      |plot_fig3.py"
    "Fig4       |Fig4      |plot_fig4.py"
    "Fig5       |Fig5      |make_fig5.py"
    "SuppFig1   |SuppFig1  |make_suppfig1.py"
    "SuppFig2   |SuppFig2  |make_suppfig2.py"
    "SuppFig3   |SuppFig3  |make_suppfig3.py"
    "SuppFig4   |SuppFig4  |make_suppfig4.py"
    "SuppFig5   |SuppFig5  |make_suppfig5.py"
    "SuppFig6   |SuppFig6  |make_suppfig6.py"
    "SuppFig7   |SuppFig7  |protrusion_figure.py --prevost input_U2OS_prevost_24s.png --mancinelli input_Neuron_mancinelli_SEM.png"
    "SuppFig8   |SuppFig8  |make_suppfig8.py"
)

# pixel comparison with the committed PNG: "same", or the largest difference
compare() {
    "$PY" - "$1" "$2" <<'EOF'
import sys
import numpy as np
from PIL import Image
a, b = (np.asarray(Image.open(f).convert("RGB"), dtype=int) for f in sys.argv[1:3])
if a.shape != b.shape:
    print(f"DIFFERENT size {a.shape[1]}x{a.shape[0]} vs {b.shape[1]}x{b.shape[0]}")
elif (a == b).all():
    print("same")
else:
    d = np.abs(a - b).max(axis=2)
    print(f"DIFFERENT: {(d > 0).mean():.2%} of pixels, largest difference {d.max()}/255")
EOF
}

trim() { local s="$1"; s="${s#"${s%%[![:space:]]*}"}"; echo "${s%"${s##*[![:space:]]}"}"; }
fail=0
for e in "${ENTRIES[@]}"; do
    IFS='|' read -r name dir cmd <<< "$e"
    name=$(trim "$name"); dir=$(trim "$dir"); cmd=$(trim "$cmd")
    [[ -n "$FILTER" && "$name" != *"$FILTER"* ]] && continue
    printf "%-10s ... " "$name"
    png="$OUT/$name.png"
    log="$OUT/$name.log"
    t0=$SECONDS
    # shellcheck disable=SC2086
    if (cd "$FIGS/$dir" && "$PY" $cmd --out "$png") > "$log" 2>&1 && [ -f "$png" ]; then
        printf "%3d s, %s\n" $((SECONDS - t0)) "$(compare "$png" "$FIGS/$dir/$name.png")"
    else
        echo "FAILED (see $log)"
        fail=1
    fi
done
[ $fail = 0 ] && echo "All done: figures in $OUT" || { echo "Some figures failed"; exit 1; }
