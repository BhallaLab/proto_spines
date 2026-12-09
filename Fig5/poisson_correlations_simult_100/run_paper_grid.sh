#!/bin/bash
# Fig 5 C-I: MOOSE simulations with correlated (C) + uncorrelated (NC) Poisson input,
# kcat_enz_tiam = 20, 50, 200, trials 0-19 (the violins G-I use trials 0-14).
#   ./run_paper_grid.sh sim       -> 60 simulations
#   ./run_paper_grid.sh analyse   -> life_data.hdf5, density_data.hdf5, area_data.hdf5 (+ dia/height)
# '--post False' = generate new random stimulus and simulate. Analysis scripts that import tag.py
# must be run with '--post True', otherwise they overwrite the saved stim.csv / bg.csv.
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
MAX_JOBS=${MAX_JOBS:-8}
# Limit the number of simultaneous jobs (override: MAX_JOBS=4 ./this_script.sh)
throttle() { while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do sleep 10; done; }
cd "$(dirname "$0")"
case "$1" in
  sim)
    for kcat in 20 50 200; do for trial in $(seq 0 19); do
      throttle
      python3 makeNewSpine.py --ns 2 --kagg -100.0 --mu0 -4.5 --spacing 1.0 --nb 1 --freq 0.1 --yposR 1.0 --ypos 0.25 --bfreq 1.0 --s 8000 --typeStim b --spine_create_delay 5.0 --NstimL 10.0 --cyt_conc 0.00005 --dummy_spine_spacing 30.0 --coactive 1.0 --mixed True --bgy 1 --kcat_enz_tiam $kcat --trial $trial --post False > log_${kcat}_${trial}.out 2>&1 &
    done; done; wait ;;
  analyse)
    # these scripts append to the HDF5 files with create_dataset: remove the old ones first
    rm -f life_data.hdf5 density_data.hdf5 area_data.hdf5 dia_data.hdf5 height_data.hdf5
    python3 calc_life.py && python3 calc_density.py && python3 calc_area.py ;;
  *) echo "usage: $0 sim|analyse"; exit 1 ;;
esac
