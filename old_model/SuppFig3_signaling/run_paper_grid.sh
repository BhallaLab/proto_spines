#!/bin/bash
# Supp Fig S3, columns A (periodic) and B (40 Hz bursts) and profiles D, E, G, H (22 runs).
# This folder's code: bursts of 10 pulses (tag.py burst_num_pulse = 10), threshold 0.001,
# 15 s settling before the first pulse, runtime 200 s.
#   heatmaps A, B : ypos 0.25 um, --freq 1.0  (s: 60 single pulses; b: 6 bursts)
#   profiles D,E,G,H : 11 ypos values, --freq 1.0 (same runs; the 0.25 um runs serve both),
#                   max over time of total Ca / IRSp53. (Before 2026-12-07 the profiles used --freq 0.5.)
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
# (run_original.sh is the authors' last hand-edited run script, kept for reference.)
MAX_JOBS=${MAX_JOBS:-8}
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
run() {  # typeStim nb freq ypos
  throttle
  python3 makeNewSpine.py --ns 1 --kagg -45.0 --mu0 -4.5 --spacing 0.75 --cytD 0.4 --nb $2 --freq $3 --freq_ratio 1.0 --ypos $4 --bfreq 1.0 --bs 1.0 --s 8000.0 --CaTau 0.08 --typeStim $1 > log_$1_$3_$4.out 2>&1 &
}
for ypos in 0.1e-6 0.25e-6 0.5e-6 0.75e-6 1.5e-6 2.0e-6 3.0e-6 4.0e-6 5.0e-6 6.0e-6 7.0e-6; do
  run s 60 1.0 $ypos
  run b 6 1.0 $ypos
done
wait
