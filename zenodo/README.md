# Mechano-chemical simulations of proto_spines: code and simulation data

An early version of this study is on [bioRxiv](https://doi.org/10.64898/2026.01.09.697842)

Code and full simulation output for the figures and supplementary figures
of the proto-spine paper (Vinu Varghese and Upinder S. Bhalla, NCBS-TIFR).

This record: [10.5281/zenodo.25625732](https://doi.org/10.5281/zenodo.25625732).

The code is also at https://github.com/BhallaLab/proto_spines (tag
`v3-revision`). The repository already holds everything needed to make
every figure: the data each plot reads, rounded to 6 significant figures.
This record adds what the repository leaves out: the full-precision data of
Figs 1–4, and the full output of the Fig 5 and supplementary screens, from
which the stored data were made.

## Files

| File | Contents | Used to regenerate |
|---|---|---|
| `proto_spines-v3-revision.zip` | The code at the tagged release (as the GitHub repository) | — |
| `figs1-4_full_precision.tar.gz` | `protospine_Figs/Fig1..Fig4/data/` at full precision: the same files as the repository, not rounded | Figs 1–4 |
| `fig5_prod1.tar.gz` | `protospine_Figs/Fig5/runs/prod1/`: the Fig 5 production screen, 120 runs of 900 s (Tiam kcat 20, 50, 200 /s; correlated zone or Poisson input; 20 seeds). Per-run summary, per-dome table, dome trajectories every 1 s, logs, events, glutamate pulses, free active IRSp53 along the dendrite every 1 s (`slim/`), and the full fields of the 6 kymograph runs | Fig 5 B–I, Supp Fig 2 D, Supp Fig 6, Movie 4 |
| `fig5_pairA4.tar.gz` | `protospine_Figs/Fig5/runs/pairA4/`: the Fig 5 A pair screen, 182 runs of 150 s (14 spine spacings × 13 inter-burst intervals). Dome shape tables, events, pulses, logs, fields every 0.5 s (`slim/`) | Fig 5 A, Supp Fig 5 (8 bursts), Movies 2, 3 |
| `supp_screens.tar.gz` | `protospine_Figs/Fig5/runs/`: `suppS4` (48 runs), `suppS5` (910), `suppS8` (120 runs of 900 s, as prod1 at 40 Hz), `suppS8A` (182) | Supp Figs 4, 5, 8 |
| `md5sums.txt` | MD5 checksums of the files above | — |
| `LICENSE` | GNU GPL v3 | — |

Every tarball holds paths from the repository root. To use them, unpack
them in a clone of the repository (or in the unpacked code zip):

```bash
git clone https://github.com/BhallaLab/proto_spines.git
cd proto_spines
git checkout v3-revision
tar xzf /path/to/fig5_prod1.tar.gz        # etc.
```

`figs1-4_full_precision.tar.gz` replaces the rounded data of Figs 1–4 with
the full-precision files. Figures made from either agree: the printed numbers
differ only past the 6th significant figure, and the images in under 0.1% of
pixels.

## Regenerating the stored data from the screens

From the unpacked screens, these commands rewrite the data stored in the
repository (`protospine_Figs/<Fig>/data/`); `./make_all_figures.sh` then
checks every figure against its reference numbers.

| Stored data | Command (in `protospine_Figs/<folder>`) | Reads |
|---|---|---|
| Fig 5 (`Fig5/data/`), Movies 2–4 (`Movies/data/`) | `Fig5`: `python3 store_fig5_data.py` | `runs/prod1`, `runs/pairA4` |
| Supp Fig 2 D | `SuppFig2`: `python3 make_suppfig2.py --fig5 ../Fig5/runs/prod1` | `runs/prod1` |
| Supp Fig 4 | `SuppFig4`: `python3 make_suppfig4.py --runs ../Fig5/runs/suppS4` | `runs/suppS4` |
| Supp Fig 5 | `SuppFig5`: `python3 make_suppfig5.py --runs ../Fig5/runs/suppS5` | `runs/suppS5` |
| Supp Fig 6 | `SuppFig6`: `python3 make_suppfig6.py --rebuild` | `runs/prod1/traj.csv.gz` |
| Supp Fig 8 | `SuppFig8`: `python3 make_suppfig8.py --runs ../Fig5/runs` | `runs/suppS8`, `runs/suppS8A` |

Running the screens themselves (MOOSE 4.0.0.dev20261008 with jardesigner,
a server with ~128 cores) is described in each figure's README in the
repository.

## Software

Python 3.14 with numpy 2.3, scipy 1.16, pandas 2.3, matplotlib 3.10 and
pillow 12 (`requirements.txt`); the figures were also checked with numpy
2.5, pandas 3.1 and matplotlib 3.11. The simulations of Figs 4 and 5 and
Supp Figs 3, 4, 5 and 8 used MOOSE 4.0.0.dev20261008
(https://github.com/BhallaLab/moose-core).

## Licence

Code: GNU General Public License v3.0 or later (`LICENSE`). Data: Creative
Commons Attribution 4.0 International (CC BY 4.0).

Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code
assist.
