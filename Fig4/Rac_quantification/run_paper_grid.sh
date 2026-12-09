#!/bin/bash
# Fig 4 E, F: Rac1-GTP and activated IRSp53 (cytosol) for 30 glutamate pulses at 0.5 Hz
# (source 32000 molecules at y = 0.5 um). Same tag.py / chemModel.py as CaMKII_quantification
# (runtime = 250 s, first pulse at 15 s).
# Outputs used by the figure: Source_32000.0_nb_30_ns_1_ypos_5e-07_spacing_7.5e-07_freq_0.5_CaTau_0.08_phi_entire_6000.0{Rac,cytosol}.xml
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
# (run_original.sh is the authors' last hand-edited run script, kept for reference; it ran sources 42000 and 52000.)
cd "$(dirname "$0")"
python3 makeNewSpine.py --ns 1 --kagg -45.0 --mu0 -4.5 --spacing 0.75 --cytD 0.75 --nb 30 --phi_entire 6000.0 --freq 0.5 --freq_ratio 1.0 --ypos 0.5e-6 --bfreq 1.0 --bs 1.0 --s 32000.0 --CaTau 0.08 > log_Rac.out 2>&1
