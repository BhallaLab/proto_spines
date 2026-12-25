#!/bin/bash
# Fig 3 panels B, C: analytical energy minimisation for N = 1, 2, 4 spines (no MOOSE).
# Writes N<N>_probability_-100.0_<conc>.csv. prob_comp.py uses all cores, so runs one at a time.
MAX_JOBS=${MAX_JOBS:-1}
# Limit the number of simultaneous jobs (override: MAX_JOBS=4 ./this_script.sh)
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
for N in 1 2 4; do
  for conc in 0.1 0.15 0.2 0.3 0.4; do
    throttle
    python3 prob_comp.py --k_agg1 -100.0 --conc $conc --N $N > log_${N}_${conc}.out 2>&1 &
  done
done
wait
