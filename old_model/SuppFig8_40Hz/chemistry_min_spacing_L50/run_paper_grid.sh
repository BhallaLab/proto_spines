#!/bin/bash
# Supp Fig S8 A: two spines, 3 bursts of 10 pulses at 40 Hz (chemModel.py dt_b = 0.025 s),
# spine spacing x burst rate (--freq = bursts/s; inter-burst interval = 1/freq).
#   ./run_paper_grid.sh sim       -> 32 simulations
#   ./run_paper_grid.sh analyse   -> panelA.py: writes spacingVsIBI_3.csv (read by all_plot.py) and plots it
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
# (run.sh is the authors' last hand-edited run script; it also ran spacings 12, 16, 20 um.)
MAX_JOBS=${MAX_JOBS:-8}
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
case "$1" in
  sim)
    for sp in 0.25 0.3 0.4 0.5 1.0 2.0 4.0 8.0; do for freq in 0.5 1.0 2.0 3.0; do
      throttle
      python3 makeNewSpine.py --ns 2 --kagg -100.0 --mu0 -4.5 --spacing $sp --nb 3 --freq $freq --yposR 1.0 --ypos 0.75 --bfreq 1.0 --bs 1.0 --s 8000 --typeStim b --spine_create_delay 5.0 --NstimL 2 --cyt_conc 0.0002 --dummy_spine_spacing $sp --coactive 0.0 > log_3_${sp}_${freq}.out 2>&1 &
    done; done; wait ;;
  analyse)
    python3 panelA.py ;;
  *) echo "usage: $0 sim|analyse"; exit 1 ;;
esac
