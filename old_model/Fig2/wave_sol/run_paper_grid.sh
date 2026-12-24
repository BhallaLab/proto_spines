#!/bin/bash
# Fig 2 E/F and Supp Fig 1 A: wave-pinning solution energies (no MOOSE).
# wave_sol.py APPENDS one row per run to Ws_<phi_entire>.csv: delete old Ws_*.csv first.
# Then get_min_phitot.py writes minData_-100.0.csv (used by Fig 2 F).
MAX_JOBS=${MAX_JOBS:-4}
# Limit the number of simultaneous jobs (override: MAX_JOBS=4 ./this_script.sh)
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
for phi_entire in 2000.0 3000.0 4000.0 5000.0 7000.0 8000.0; do
  for kagg in -60.0 -70.0 -80.0 -100.0 -110.0; do
    throttle
    PHI_ENTIRE=$phi_entire python3 wave_sol.py --kagg $kagg --mu -4.5 > log_${phi_entire}_${kagg}.out 2>&1 &
  done
done
wait
python3 get_min_phitot.py
