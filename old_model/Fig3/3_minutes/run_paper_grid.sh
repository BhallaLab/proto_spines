#!/bin/bash
# Fig 3 panel A: N = 4 spines, delay 2 s, runtime = delay + 180 s (set in this folder's tag.py).
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
MAX_JOBS=${MAX_JOBS:-8}
# Limit the number of simultaneous jobs (override: MAX_JOBS=4 ./this_script.sh)
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
for cyt_conc in 0.1e-3 0.2e-3 0.3e-3 0.4e-3 0.5e-3 0.6e-3 0.7e-3; do
  for sp in 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0; do
    throttle
    python3 makeNewSpine.py --ns 4 --kagg -100.0 --mu0 -4.5 --cytD 0.4 --dummy_spine_spacing $sp --cyt_conc $cyt_conc --spine_create_delay 2.0 > log_4_${cyt_conc}_${sp}.out 2>&1 &
  done
done
wait
