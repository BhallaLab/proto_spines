#!/bin/bash
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
#
# Build the files of the Zenodo record in zenodo_out/ (git-ignored):
#   proto_spines-<tag>.zip         the code, git archive of <tag> (default HEAD)
#   figs1-4_full_precision.tar.gz  full-precision data of Figs 1-4 (zenodo_staging/)
#   fig5_prod1.tar.gz              Fig 5 production screen (protospine_Figs/Fig5/runs/prod1)
#   fig5_pairA4.tar.gz             Fig 5 A pair screen (runs/pairA4)
#   supp_screens.tar.gz            Supp Fig screens (runs/suppS4, suppS5, suppS8, suppS8A)
#   README.md, LICENSE, md5sums.txt
# Every tarball holds paths from the repository root: unpack it there.
#
#   zenodo/make_zenodo.sh [tag]
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
TAG="${1:-HEAD}"
OUT="$ROOT/zenodo_out"
RUNS=protospine_Figs/Fig5/runs
rm -rf "$OUT"
mkdir -p "$OUT"

name=$( [ "$TAG" = HEAD ] && echo "proto_spines-$(git rev-parse --short HEAD)" || echo "proto_spines-$TAG")
[ "$TAG" = HEAD ] && echo "note: no tag given, archiving HEAD ($(git rev-parse --short HEAD))"
git archive --format=zip --prefix="$name/" -o "$OUT/$name.zip" "$TAG"
echo "$name.zip"

# Figs 1-4: zenodo_staging/FigN/data -> protospine_Figs/FigN/data
tar czf "$OUT/figs1-4_full_precision.tar.gz" \
    --transform 's|^zenodo_staging/|protospine_Figs/|' zenodo_staging/Fig1 zenodo_staging/Fig2 \
    zenodo_staging/Fig3 zenodo_staging/Fig4
echo "figs1-4_full_precision.tar.gz"

tar czf "$OUT/fig5_prod1.tar.gz" "$RUNS/prod1"
echo "fig5_prod1.tar.gz"
tar czf "$OUT/fig5_pairA4.tar.gz" "$RUNS/pairA4"
echo "fig5_pairA4.tar.gz"
tar czf "$OUT/supp_screens.tar.gz" --exclude='*.tgz' \
    "$RUNS/suppS4" "$RUNS/suppS5" "$RUNS/suppS8" "$RUNS/suppS8A"
echo "supp_screens.tar.gz"

cp zenodo/README.md LICENSE "$OUT/"
(cd "$OUT" && md5sum ./*.zip ./*.tar.gz | sed 's| \./| |' > md5sums.txt)
ls -la "$OUT"
