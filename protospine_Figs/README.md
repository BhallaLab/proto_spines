# protospine_Figs

Figure-generation scripts for the paper, rewritten to use the second-order
model in `../protospine_2nd_order`. The scripts are ported from the revised
paper code on `origin/main` (`Fig1` … `Fig5`, `SuppFig*`). The original figure
folders are not touched.

| Folder | Status |
|---|---|
| `Fig1/` | Panels C–J: scripts ported, quick test done |
| `Fig2/` | Panels D–H recomputed (A, B from stored data): scripts ported, full run done |
| `Fig3/` | Panels A–I recomputed: scripts ported, ready for the server run |
| `Fig4/` | Panels B–F recomputed with MOOSE and jardesigner (single voxel; D at spine Ca with Camui translocation): done |

Shared code:

* `landscape.py` computes the energy landscape of one dome in a closed dendrite
  (both shape branches against the number of bound dimers). It replaces
  `prob_comp.py` and `compute_geom.py`. Its docstring lists the differences
  from the paper code.

The scripts find `protospine_2nd_order` from their own location, so they can
be run from any directory. They need numpy, scipy, pandas and matplotlib
(seaborn is not needed). MOOSE is not needed for Figs 1–3. Fig 4 needs MOOSE
with jardesigner.
