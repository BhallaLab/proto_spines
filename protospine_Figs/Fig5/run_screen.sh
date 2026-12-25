#!/bin/bash
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
# Run every job of a screen (from make_screen.py), N at a time, with the
# consolidated heartbeat log.
#
#   ./run_screen.sh screen2 [N]       N defaults to the number of cores
#
# Writes in runs/<screen>/: each run's files, consolidated.log (one line per
# run every 5 s of simulated time), and screen.out (start and end times).
# Monitor with:   tail -f runs/<screen>/consolidated.log
# When it ends:   python3 summarise_screen.py runs/<screen>
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
NAME=${1:?usage: run_screen.sh <screen> [N]}
N=${2:-$(nproc)}
cd "$HERE" || exit 1                # jobs.txt paths are relative to this folder
DIR="$HERE/runs/$NAME"
JOBS="$DIR/jobs.txt"
[ -f "$JOBS" ] || { echo "no $JOBS: run make_screen.py --name $NAME first"; exit 1; }
NJOBS=$(grep -c . "$JOBS")

# one thread per run
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

python3 "$HERE/consolidate_logs.py" "$DIR" --expect "$NJOBS" --every 5 \
    > "$DIR/consolidate.err" 2>&1 &
CPID=$!
echo "$(date '+%F %T') start: $NJOBS jobs, $N at a time; consolidator PID $CPID" | tee -a "$DIR/screen.out"

# each job's stdout/stderr goes to its own file, numbered by line of jobs.txt
nl -ba -w4 -nrz "$JOBS" | xargs -P "$N" -L1 bash -c \
    'i=$0; "$@" > "'"$DIR"'/job_$i.out" 2>&1; rc=$?; echo "$(date "+%F %T") job $i exit $rc" >> "'"$DIR"'/screen.out"'

echo "$(date '+%F %T') all jobs finished" | tee -a "$DIR/screen.out"
sleep 20                            # let the consolidator take the last lines
kill $CPID 2>/dev/null
