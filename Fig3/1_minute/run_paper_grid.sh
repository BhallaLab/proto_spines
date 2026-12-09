#!/bin/bash
# Fig 3 panels D-I: MOOSE simulations (runtime = spine_create_delay + 60 s, set in tag.py).
#  - N = 2 spines, k_agg = -100, every (delay, conc, spacing) below  -> panels D-G, I
#  - N = 1 spine, delay 0, spacing 0.5, conc 0.4/0.6/0.8 uM          -> panel H
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
MAX_JOBS=${MAX_JOBS:-8}
# Limit the number of simultaneous jobs (override: MAX_JOBS=4 ./this_script.sh)
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
for delay in 0.2 5.0 10.0 15.0 25.0; do
  for cyt_conc in 0.2e-3 0.4e-3 0.6e-3 0.8e-3; do
    for sp in 0.2 0.3 0.4 0.5 0.75 1.0 1.25 1.5; do
      throttle
      python3 makeNewSpine.py --ns 2 --kagg -100.0 --mu0 -4.5 --cytD 0.4 --dummy_spine_spacing $sp --cyt_conc $cyt_conc --spine_create_delay $delay > log_2_${cyt_conc}_${sp}_${delay}.out 2>&1 &
    done
  done
done
for cyt_conc in 0.4e-3 0.6e-3 0.8e-3; do
  throttle
  python3 makeNewSpine.py --ns 1 --kagg -100.0 --mu0 -4.5 --cytD 0.4 --dummy_spine_spacing 0.5 --cyt_conc $cyt_conc --spine_create_delay 0.0 > log_1_${cyt_conc}_0.5_0.0.out 2>&1 &
done
wait
