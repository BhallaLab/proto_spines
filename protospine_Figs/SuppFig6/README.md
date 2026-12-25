# Supplementary Figure 6: proto-spine diameter and height, correlated vs non-correlated input

This figure just breaks up the contributions of dome diameter and height, to
the **area** term displayed in Figure 5. It uses the data 
from the Fig 5 production screen prod1 (`../Fig5`); no new simulations.
MOOSE is not needed to build the figure.

## What it shows

| Panel | Content |
|---|---|
| A | Largest base diameter of each dome over its life, 2 r_base (r_base = R_d sin θ), inside the correlated zone (C) vs outside it (NC), at Tiam kcat 20, 50 and 200 /s |
| B | Largest height of each dome over its life, same groups |

Domes are those of Fig 5 G–I: correlated-input runs, 20 seeds per kcat,
domes that lived ≥ 5 s and were born after 200 s, with dome records
stitched as in Fig 5. Each half-violin is one group (C left, blue; NC right,
orange). The horizontal bar is the median, the thick vertical bar the
interquartile range. Tests: Mann-Whitney per dome. Pink, above each kcat: C
vs NC. Brackets: neighbouring kcats, for C (blue) and NC (orange).

## Text for the legend

Domes inside the correlated zone are wider and taller than those outside at
every kcat (p < 10⁻¹⁰⁰ throughout). The difference is largest at low kcat,
where input outside the zone rarely raises a dome above a few nanometres.

| kcat (/s) | Diameter C / NC (µm, median) | Height C / NC (nm, median) | n domes C / NC |
|---|---|---|---|
| 20 | 0.252 / 0.154 | 60 / 4 | 869 / 504 |
| 50 | 0.294 / 0.272 | 174 / 86 | 1044 / 1289 |
| 200 | 0.307 / 0.294 | 205 / 155 | 1442 / 2034 |

## Build the figure (stored data)

```bash
cd protospine_Figs/SuppFig6
python3 make_suppfig6.py          # -> SuppFig6.png, ~2 s
```

It reads `data/dome_size.csv.gz` and the Fig 5 prod1 tables in
`../Fig5/data/prod1` (runs, domes, summary), and prints the medians, the
p values and n.

## Regenerate the data

```bash
python3 make_suppfig6.py --rebuild    # needs ../Fig5/runs/prod1/traj.csv.gz
```

`traj.csv.gz` is the per-dome trajectory table of the full prod1 screen
(written by `../Fig5/digest_runs.py`; part of the Zenodo archive, not of the
repository). Regenerating prod1 itself is described in `../Fig5/README.md`.

## Files

| File | What |
|---|---|
| `make_suppfig6.py` | Builds the per-dome size table from prod1's trajectories and draws the figure (statistics and violins from `../Fig5/make_fig5.py`) |
| `data/dome_size.csv.gz` | One row per dome record in prod1 (all runs, before selection): run_id, uid, largest diameter `dia` (µm), largest height `height` (nm). Sizes are taken from trajectory samples every 1 s |

## Differences from the first version

The first version's Supp Fig 6
(`old_model/Fig5/poisson_correlations_simult_100/dia_violin.py`) made the same
comparison, at the same kcat values (20, 50, 200 /s), from the earlier
model's Fig 5 runs. Here it uses the second-order model's prod1 screen, with
the same dome selection, stitching and tests as Fig 5 G–I. The old heights
were first computed from the saddle part only and later corrected (see
`old_model/Fig5/README.md`); here height is the full dome height.
