"""Parameter set of Figs 1-3 (the second-order model).

  v1  k-hat 40 kT, mu0 -4.5 kcal/mol: data/, Fig<N>.png (the default)
  v2  k-hat 80 kT, mu0 -6.0 kcal/mol: data_v2/, Fig<N>_v2.png

v2 doubles the curvature-mismatch rigidity, so domes curve at a few hundred
dimers instead of ~700 (Fig 5 needs this: there its domes hold 300-1000
dimers). k-hat also raises the cost of a flat patch by ~0.0625 k-hat kT per
dimer (the mismatch at the dendrite's curvature), which would raise the
nucleation threshold ~12-fold; mu0 1.5 kcal/mol (2.5 kT) stronger cancels
that. mu0 enters the energy as N mu0 only, so it does not change the shape at
a given N.

Selected by --v2 on the command line of a make_fig<N>_data.py or
plot_fig<N>.py; this sets PROTOSPINE_PARAMS=v2 in the environment, so worker
processes see it too.
"""
import os
import sys

if "--v2" in sys.argv:
    os.environ["PROTOSPINE_PARAMS"] = "v2"
V2 = os.environ.get("PROTOSPINE_PARAMS") == "v2"
NAME = "v2" if V2 else "v1"
KHAT = 80.0 if V2 else 40.0          # kT, Figs 2 and 3 (Fig 1 scans a grid)
MU0 = -6.0 if V2 else -4.5           # kcal/mol
SUFFIX = "_v2" if V2 else ""         # data<SUFFIX>/, Fig<N><SUFFIX>.png
