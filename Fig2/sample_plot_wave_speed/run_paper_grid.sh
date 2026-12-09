#!/bin/bash
# Fig 2 E: wave speed vs phi_tot for three concentrations. Writes <phi_entire>_-100.0.csv (no MOOSE).
cd "$(dirname "$0")"
for phi_entire in 1000.0 3000.0 5000.0; do
  PHI_ENTIRE=$phi_entire python3 wave_sol.py --kagg -100.0 --mu -4.5 > log_${phi_entire}.out 2>&1
done
