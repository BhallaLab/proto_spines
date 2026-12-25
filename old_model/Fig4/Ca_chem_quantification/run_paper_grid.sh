#!/bin/bash
# Fig 4 C: calcium after a single glutamate release (1 pulse, source 8000 molecules at y = 0.5 um,
# CaTau 0.08 s). This folder's tag.py sets runtime = 3 s, comptLen = 0.01, pulse at 0.5 s,
# and makeNewSpine.py uses shape_dt = 0.001 s.
# Output used by the figure: Source_8000.0_nb_1_ns_1_ypos_5e-07_spacing_7.5e-07_freq_1.0_CaTau_0.08_phi_entire_6000.0Ca.xml
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
# (run_original.sh is the authors' last hand-edited run script, kept for reference.)
cd "$(dirname "$0")"
python3 makeNewSpine.py --ns 1 --kagg -45.0 --mu0 -4.5 --spacing 0.75 --cytD 0.75 --nb 1 --phi_entire 6000.0 --freq 1.0 --freq_ratio 1.0 --ypos 0.5e-6 --bfreq 1.0 --bs 1.0 --s 8000.0 --CaTau 0.08 > log_Ca.out 2>&1
