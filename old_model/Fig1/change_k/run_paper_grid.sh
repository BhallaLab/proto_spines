#!/bin/bash
# Fig 1 panels C, D, F (and the animation): energy landscapes over the (k_agg, khat) grid.
# Writes mu-4.5_probability_<kagg>_<phi_entire>_<khat>.csv in this directory.
# prob_comp.py already uses all CPU cores (multiprocessing.Pool), so run one at a time.
# NOTE: pass the values with a decimal point (-100.0, not -100): they are used verbatim in file names.
# Each run takes ~1-2 h. No MOOSE needed.
MAX_JOBS=${MAX_JOBS:-1}
# Limit the number of simultaneous jobs (override: MAX_JOBS=4 ./this_script.sh)
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
for kagg in -40.0 -50.0 -60.0 -70.0 -80.0 -100.0 -110.0 -120.0; do
  for khat in 40.0 50.0 60.0 70.0 80.0 100.0 110.0 120.0; do
    for phi_entire in 1000.0 5000.0; do
      throttle
      python3 prob_comp.py --k_agg1 $kagg --phi_entire $phi_entire --khat $khat > log_${kagg}_${phi_entire}_${khat}.out 2>&1 &
    done
  done
done
wait
