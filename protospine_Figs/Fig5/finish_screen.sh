#!/bin/bash
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
# After run_screen.sh: summarise and digest a screen into the tables that
# make_fig5.py and store_fig5_data.py read.
#
#   ./finish_screen.sh prod1      summary.csv/.txt, domes.csv.gz, traj.csv.gz,
#                                 runs.csv, zone_ts.csv.gz in runs/prod1
#   ./finish_screen.sh pairA4     pairA_summary.csv/.txt in runs/pairA4
#
# Then (both screens done):  python3 store_fig5_data.py   -> data/, ../Movies/data/
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
NAME=${1:?usage: finish_screen.sh <screen>}
cd "$HERE"
case "$NAME" in
    pairA*) python3 summarise_pairA.py "runs/$NAME" --times 55 85 150 > "runs/$NAME/pairA_summary.txt" ;;
    *)      python3 summarise_screen.py "runs/$NAME" > "runs/$NAME/summary.txt"
            python3 digest_runs.py "runs/$NAME" --ts ;;
esac
echo "done: runs/$NAME"
