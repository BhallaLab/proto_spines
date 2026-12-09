#!/bin/bash
# Fig 2 F-H: MOOSE simulations of a single spine on a 20 um dendrite (runtime 500 s, set in tag.py).
#   ./run_paper_grid.sh sim      -> run the 56 simulations (k_agg x phi_entire)
#   ./run_paper_grid.sh analyse  -> build sim.csv from them (needs all runs finished)
# Then copy sim.csv to ../fig2_data/sim.csv.
MAX_JOBS=${MAX_JOBS:-8}
# Limit the number of simultaneous jobs (override: MAX_JOBS=4 ./this_script.sh)
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
KAGG="-50.0 -55.0 -60.0 -65.0 -70.0 -80.0 -100.0"
PHI="1000.0 2000.0 3000.0 4000.0 4500.0 5000.0 7000.0 8000.0"
case "$1" in
  sim)
    for kagg in $KAGG; do for phi_entire in $PHI; do
      throttle
      python3 makeNewSpine.py --phi_entire $phi_entire --ns 1.0 --kagg $kagg --mu0 -4.5 --spacing 2.0 --dt 0.24 --cytD 0.4 > log_${phi_entire}_${kagg}.out 2>&1 &
    done; done; wait ;;
  analyse)
    rm -f sim.csv   # heatmap_sim.py appends to sim.csv
    for kagg in $KAGG; do python3 heatmap_sim.py --mu0 -4.5 --kagg $kagg; done ;;
  *) echo "usage: $0 sim|analyse"; exit 1 ;;
esac
