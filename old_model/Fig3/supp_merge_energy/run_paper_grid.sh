#!/bin/bash
# Supp Fig 2 (spine merging energy): one MOOSE run (N = 2, 0.8 uM, spacing 0.66 um, delay 0.2 s,
# runtime 500 s), then data_extract.py -> energy_0.66.csv, then compare_energy.py -> energy_comparison.png.
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
cd "$(dirname "$0")"
ARGS="--ns 2 --kagg -100.0 --mu0 -4.5 --cytD 0.4 --cyt_conc 0.8e-3 --dummy_spine_spacing 0.66 --spine_create_delay 0.2"
python3 makeNewSpine.py $ARGS > log_sim.out 2>&1
python3 data_extract.py $ARGS
python3 compare_energy.py
