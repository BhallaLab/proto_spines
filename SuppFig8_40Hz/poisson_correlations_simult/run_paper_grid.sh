#!/bin/bash
# Supp Fig S8 C-I (40 Hz version of Fig 5): correlated (C) + uncorrelated (NC) Poisson burst input,
# bursts of 10 pulses at 40 Hz (tag.py: burst_num_pulse = 10, dt_b = 0.025 s),
# kcat_enz_tiam = 20, 50, 200, trials 0-24 (calc_life.py uses 0-24; the figure and the
# other analyses use 0-19).
#   ./run_paper_grid.sh sim       -> 75 simulations
#   ./run_paper_grid.sh analyse   -> life_data.hdf5, density_data.hdf5, area_data.hdf5
# '--post False' = generate new random stimulus and simulate. Analysis scripts that import tag.py
# must be run with '--post True', otherwise they overwrite the saved stim.csv / bg.csv.
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
# (run_script.sh is the authors' last hand-edited run script, kept for reference.)
MAX_JOBS=${MAX_JOBS:-8}
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
case "$1" in
  sim)
    for kcat in 20 50 200; do for trial in $(seq 0 24); do
      throttle
      python3 makeNewSpine.py --ns 2 --kagg -100.0 --mu0 -4.5 --spacing 1.0 --nb 1 --freq 0.1 --kcat_enz_tiam $kcat --yposR 1.0 --ypos 0.25 --bfreq 1.0 --s 8000 --typeStim b --spine_create_delay 5.0 --NstimL 10.0 --cyt_conc 0.00005 --dummy_spine_spacing 30.0 --coactive 1.0 --trial $trial --mixed True --bgy 1 --post False > log_${kcat}_${trial}.out 2>&1 &
    done; done; wait ;;
  analyse)
    # these scripts append to the HDF5 files: remove the old ones first
    rm -f life_data.hdf5 density_data.hdf5 area_data.hdf5
    python3 calc_life.py && python3 calc_density.py && python3 calc_area.py ;;
  *) echo "usage: $0 sim|analyse"; exit 1 ;;
esac
