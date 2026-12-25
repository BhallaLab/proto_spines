#!/bin/bash
# Supp Fig 4 (parameter sensitivity): Tiam x Rac x dimer concentrations (each 0.5, 1, 2, 4 uM), kcat 50.
#   ./run_paper_grid.sh sim       -> 64 simulations
#   ./run_paper_grid.sh analyse   -> scan_heatmap.py (recomputes data.csv from the runs, then plots)
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
MAX_JOBS=${MAX_JOBS:-8}
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
case "$1" in
  sim)
    for tiam in 0.0005 0.001 0.002 0.004; do for rac in 0.0005 0.001 0.002 0.004; do for dimer in 0.0005 0.001 0.002 0.004; do
      throttle
      python3 makeNewSpine.py --ns 1 --kagg -100.0 --mu0 -4.5 --spacing 0.0 --nb 6 --freq 0.5 --yposR 1.0 --ypos 0.75 --bfreq 1.0 --bs 1.0 --s 8000 --typeStim b --spine_create_delay 5.0 --NstimL 1 --cyt_conc 0.0002 --dummy_spine_spacing 0.0 --coactive 0.0 --tiam_conc $tiam --rac_conc $rac --enz_kcat 50.0 --dimer_conc $dimer > log_${tiam}_${rac}_${dimer}.out 2>&1 &
    done; done; done; wait ;;
  analyse)
    python3 scan_heatmap.py ;;
  *) echo "usage: $0 sim|analyse"; exit 1 ;;
esac
