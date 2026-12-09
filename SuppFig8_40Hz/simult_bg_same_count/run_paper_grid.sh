#!/bin/bash
# Supp Fig S8 B: background-only control (independent Poisson input to C as well), 40 Hz bursts,
# kcat 50, trials 0-19.
#   ./run_paper_grid.sh sim       -> 20 simulations
#   ./run_paper_grid.sh analyse   -> track_life.py -> onlyBG.csv, copied to ../poisson_correlations_simult/
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
# (run_script.sh is the authors' last hand-edited run script, kept for reference.)
MAX_JOBS=${MAX_JOBS:-8}
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
case "$1" in
  sim)
    for trial in $(seq 0 19); do
      throttle
      python3 makeNewSpine.py --ns 2 --kagg -100.0 --mu0 -4.5 --spacing 1.0 --nb 1 --freq 0.1 --kcat_enz_tiam 50.0 --yposR 1.0 --ypos 0.25 --bfreq 1.0 --s 8000 --typeStim b --spine_create_delay 5.0 --NstimL 10.0 --cyt_conc 0.00005 --dummy_spine_spacing 30.0 --coactive 1.0 --trial $trial --mixed True --bgy 1 --post False > log_50_${trial}.out 2>&1 &
    done; wait ;;
  analyse)
    python3 track_life.py && cp onlyBG.csv ../poisson_correlations_simult/onlyBG.csv ;;
  *) echo "usage: $0 sim|analyse"; exit 1 ;;
esac
