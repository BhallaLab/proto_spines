#!/bin/bash
# Supp Fig S3, column C and profiles F, I: 15 bursts of 4 pulses at 100 Hz, 0.2 s between bursts
# (--freq 5.0). This folder's code differs from the parent: burst_num_pulse = 4, threshold 0.0025.
#   heatmap C uses ypos 0.25 um; profiles use all 11 ypos values.
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
# (run_original.sh is the authors' last hand-edited run script, kept for reference.)
MAX_JOBS=${MAX_JOBS:-8}
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
for ypos in 0.1e-6 0.25e-6 0.5e-6 0.75e-6 1.5e-6 2.0e-6 3.0e-6 4.0e-6 5.0e-6 6.0e-6 7.0e-6; do
  throttle
  python3 makeNewSpine.py --ns 1 --kagg -45.0 --mu0 -4.5 --spacing 0.75 --cytD 0.4 --nb 15 --freq 5.0 --freq_ratio 1.0 --ypos $ypos --bfreq 1.0 --bs 1.0 --s 8000.0 --CaTau 0.08 --typeStim b > log_b_5.0_$ypos.out 2>&1 &
done
wait
