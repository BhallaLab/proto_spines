#!/bin/bash
# Energy landscapes (khat = 120) used by Fig 1 (G-J), Fig 2 (F) and Supp Fig 1 (A), and the
# spine-geometry tables (<phi_entire>_<kagg>geom_param.csv). No MOOSE needed.
# Step 1 writes mu-4.5_probability_<kagg>_<phi_entire>_5.0nm.csv (prob_comp.py, uses all cores).
# Step 2 runs ../Fig1/compute_geom.py, which reads the step-1 file and writes <phi_entire>_<kagg>geom_param.csv.
# Fig 1 reads the k_agg = -100 geom_param files: copy them to ../Fig1/ afterwards (see README).
MAX_JOBS=${MAX_JOBS:-1}
# Limit the number of simultaneous jobs (override: MAX_JOBS=4 ./this_script.sh)
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
for kagg in -70.0 -80.0 -100.0 -110.0; do
  for phi_entire in 1000.0 2000.0 3000.0 4000.0 4500.0 5000.0 7000.0 8000.0; do
    throttle
    python3 prob_comp.py --k_agg1 $kagg --phi_entire $phi_entire > log_prob_${kagg}_${phi_entire}.out 2>&1 &
  done
done
wait
for kagg in -100.0 -110.0; do
  for phi_entire in 1000.0 2000.0 3000.0 4000.0 4500.0 5000.0 7000.0 8000.0; do
    throttle
    python3 ../Fig1/compute_geom.py --k_agg1 $kagg --phi_entire $phi_entire > log_geom_${kagg}_${phi_entire}.out 2>&1 &
  done
done
wait
