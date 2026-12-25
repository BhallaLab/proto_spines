#!/bin/bash
# Fig 5 A and Supp Fig (nb = 3-8): two spines, burst stimulus, sweep of spine spacing x burst frequency.
#   ./run_paper_grid.sh sim       -> all simulations below
#   ./run_paper_grid.sh analyse   -> Supp_fig.py (writes spacingVsIBI_<nb>_supp.csv + Supp figure),
#                                    then panelA.py (writes spacingVsIBI_8.csv for Fig 5 A)
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
MAX_JOBS=${MAX_JOBS:-8}
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
declare -A SPACINGS=(
  [3]="0.25 0.3 0.4 0.5 1.0 2.0 4.0 8.0"
  [4]="1.0 2.0 4.0 8.0"
  [5]="1.0 2.0 4.0 8.0"
  [6]="0.25 0.5 0.75 1.0 2.0 4.0 8.0 12.0 16.0"
  [7]="0.25 0.5 0.75 1.0 2.0 4.0 8.0 10.0 12.0 14.0 16.0"
  [8]="0.25 0.5 0.75 1.0 2.0 4.0 8.0 10.0 12.0 14.0 16.0"
)
case "$1" in
  sim)
    for nb in 3 4 5 6 7 8; do for sp in ${SPACINGS[$nb]}; do for freq in 0.5 1.0 2.0 3.0 5.0; do
      throttle
      python3 makeNewSpine.py --ns 2 --kagg -100.0 --mu0 -4.5 --spacing $sp --nb $nb --freq $freq --yposR 1.0 --ypos 0.25 --bfreq 1.0 --bs 1.0 --s 8000 --typeStim b --spine_create_delay 5.0 --NstimL 2 --cyt_conc 0.0002 --dummy_spine_spacing $sp --coactive 0.0 > log_${nb}_${sp}_${freq}.out 2>&1 &
    done; done; done; wait ;;
  analyse)
    python3 Supp_fig.py && python3 panelA.py ;;
  *) echo "usage: $0 sim|analyse"; exit 1 ;;
esac
