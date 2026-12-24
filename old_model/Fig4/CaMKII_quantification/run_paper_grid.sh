#!/bin/bash
# Fig 4 D: CaMKII (thr286) for 45 glutamate pulses at 0.5 Hz (source 32000 molecules at y = 0.5 um).
# This folder's tag.py sets runtime = 250 s, comptLen = 0.1, first pulse at 0.5 s (was 15 s until 2026-12-08);
# its makeNewSpine.py writes CaMKII_thr286 to *thr286.xml (also tot_CaM_CaMKII and total active CaMKII, *tot_act_CaMKII.xml).
# Output used by the figure: Source_32000.0_nb_45_ns_1_ypos_5e-07_spacing_7.5e-07_freq_0.5_CaTau_0.08_phi_entire_6000.0thr286.xml
# NOTE: writeXML APPENDS to existing *.xml outputs - delete old outputs of a run before re-running it.
# (run_original.sh is the authors' last hand-edited run script, kept for reference; it also ran nb = 30.)
cd "$(dirname "$0")"
python3 makeNewSpine.py --ns 1 --kagg -45.0 --mu0 -4.5 --spacing 0.75 --cytD 0.75 --nb 45 --phi_entire 6000.0 --freq 0.5 --freq_ratio 1.0 --ypos 0.5e-6 --bfreq 1.0 --bs 1.0 --s 32000.0 --CaTau 0.08 > log_CaMKII.out 2>&1
