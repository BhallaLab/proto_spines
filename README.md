# Mechano-chemical simulations of proto_spines: code for figures.

An early version of this study is on [bioRxiv](https://doi.org/10.64898/2026.01.09.697842)

Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code
assist. This program is made freely available under the terms of the GNU GPL
3.0 or later (SPDX-License-Identifier: GPL-3.0-or-later), see the
[LICENSE](LICENSE) file for the full notice.

This repoisitory provides code and data for the figures and supplementary 
movies of the proto-spine
paper. The figures use the second-order proto-spine model in
`protospine_2nd_order/`; its `README.md` describes the model and how it
differs from the model of the previous version.

```
protospine_2nd_order/   the model: membrane energy, nucleation, dendrite simulation (+ tests)
protospine_Figs/
  paramset.py           the membrane parameters shared by the figures (k-hat 80 kT, mu0 -6.0 kcal/mol)
  landscape.py          energy landscape of one dome in a closed dendrite segment
  round_data.py         rounds stored data to 6 significant figures
  Fig1/ ... Fig5/       one folder per figure: scripts, stored data, README
  SuppFig1/ ... SuppFig8/  the same for the supplementary figures
  Movies/               supplementary movies 1-4
make_all_figures.sh     makes every figure from the stored data and checks it
requirements.txt        the Python packages
protospine_1st_order/   the first-submission model, repackaged (regression tests)
old_model/              figure code and data of the earlier model, for reference:
  first_submission/     as at the first submission (also tag v1-submission)
  Fig1/ ... SuppFig8/   as revised after review (also tag v2-review)
```

## Setup

```bash
git clone https://github.com/BhallaLab/proto_spines.git
cd proto_spines
pip install -r requirements.txt
./make_all_figures.sh
```

Python 3.10 or later, with numpy, scipy, pandas, matplotlib and pillow. That
is all that is needed to make every figure and movie from the stored data
(and ffmpeg for the movies). `make_all_figures.sh` makes all 13 figures
(Figs 1–5, Supp Figs 1–8) into `figures/` in about 30 s and checks each:
the numbers the script prints (medians, p values, counts, tables) against
`<Fig>_output.txt` in its folder, and the image pixel by pixel against the
committed PNG. `./make_all_figures.sh SuppFig` makes only those whose name
contains "SuppFig". With package versions other than those in
`requirements.txt` the numbers should still be the same, but small pixel
differences in text and heatmaps are expected (tested with numpy 2.5,
pandas 3.1, matplotlib 3.11 from a fresh clone). Regenerating the
data of Figs 4 and 5 and Supp Figs 3, 4, 5 and 8 also needs MOOSE
4.0.0.dev20261008 with jardesigner (https://github.com/BhallaLab/moose-core);
later MOOSE versions do not run the Fig 5 model (see
`protospine_Figs/Fig5/README.md`).

## Making the figures

Each figure folder has two steps:

1. **Data.** `make_figN_data.py` (Figs 1–4), the Fig 5 screens, or the
   supplementary scripts with `--runs` run the simulations and write
   `data/`. These take from seconds (Fig 4) to hours on a server (Fig 5).
2. **Plot.** `plot_figN.py` (Figs 1–4), `make_fig5.py` or `make_suppfigN.py`
   reads `data/` and writes the PNG in the folder, in seconds.

The `data/` folders in the repository hold what the plots read, so step 2
works straight after cloning. Their numbers are rounded to 6 significant
figures (`protospine_Figs/round_data.py`); figures made from them agree with
those made from full-precision data (the images differ in under 0.1% of
pixels). The full-precision data and the full output
of the Fig 5 and supplementary screens are on Zenodo:
[10.5281/zenodo.25625732](https://doi.org/10.5281/zenodo.25625732).

The scripts can be run from any directory. Panels that are schematics or
microscopy images are left empty by the scripts. For Figs 1, 2 and 4,
`protospine_Figs/merge_schematics.py` adds the schematics from the first
submission's Inkscape figures, writing `FigN_merge.png` (needs `inkscape`).

| Figure | Content | Plot (stored data) | Regenerate the data | Details |
|---|---|---|---|---|
| Fig 1 | Energy landscapes of a membrane dome: shallow and sharp branches, phase diagrams, energy terms, shapes (C–J) | `python3 plot_fig1.py` | `make_fig1_data.py`: ~10 CPU-hours, ~30 min on 32 cores | [Fig1](protospine_Figs/Fig1/README.md) |
| Fig 2 | Wave pinning vs energy minimisation: merging, wave speed, steady-state energies, where spines form (D–H; A, B stored) | `python3 plot_fig2.py` | `make_fig2_data.py`: ~1 CPU-hour, ~10 min on 16 cores | [Fig2](protospine_Figs/Fig2/README.md) |
| Fig 3 | Spine formation, competition and merging (A–I) | `python3 plot_fig3.py` | `make_fig3_data.py`: ~30 CPU-hours, 20–25 min on 120 cores | [Fig3](protospine_Figs/Fig3/README.md) |
| Fig 4 | Signalling model against experiments: glutamate, Ca, CaMKII (Camui-α), Rac1-GTP, active IRSp53 (B–F) | `python3 plot_fig4.py` | `make_fig4_data.py`: ~1 min; MOOSE | [Fig4](protospine_Figs/Fig4/README.md) |
| Fig 5 | Proto-spines driven by synaptic input: pair outcomes (A), correlated vs uncorrelated input (B–I) | `python3 make_fig5.py` | two server screens, ~4 h + ~2 h on 128 cores; MOOSE | [Fig5](protospine_Figs/Fig5/README.md) |
| Supp Fig 1 | Choice of mechanical parameters: simulated steady state vs landscape minimum over k_agg; landscapes at k_agg −40 and −60 | `python3 make_suppfig1.py` | `--runs`: ~10 min on 14 cores | [SuppFig1](protospine_Figs/SuppFig1/README.md) |
| Supp Fig 2 | Free energy of merging domes: ΔG against size, two simulated mergers, the mergers of Fig 5 | `python3 make_suppfig2.py` | `--runs`, `--energies`: ~4 min; `--fig5`: from the full Fig 5 screen | [SuppFig2](protospine_Figs/SuppFig2/README.md) |
| Supp Fig 3 | Signalling against glutamate release height: space–time maps, peak Ca and IRSp53 | `python3 make_suppfig3.py` | `--runs`: ~40 min on 14 cores; MOOSE | [SuppFig3](protospine_Figs/SuppFig3/README.md) |
| Supp Fig 4 | Sensitivity of dome size to Tiam, Rac and IRSp53 | `python3 make_suppfig4.py` | server screen suppS4, ~4 h on 12 cores; MOOSE | [SuppFig4](protospine_Figs/SuppFig4/README.md) |
| Supp Fig 5 | Fig 5A with 3–8 bursts: outcomes and spine 2 lifetime | `python3 make_suppfig5.py` | server screen suppS5, ~8 h on 104 cores; MOOSE | [SuppFig5](protospine_Figs/SuppFig5/README.md) |
| Supp Fig 6 | Dome diameter and height, correlated vs uncorrelated input | `python3 make_suppfig6.py` | from the full Fig 5 screen (Zenodo) | [SuppFig6](protospine_Figs/SuppFig6/README.md) |
| Supp Fig 7 | Size of membrane protrusions in published images | `python3 protrusion_figure.py --prevost … --mancinelli …` | — | [SuppFig7](protospine_Figs/SuppFig7/README.md) |
| Supp Fig 8 | Fig 5 with bursts of 10 pulses at 40 Hz | `python3 make_suppfig8.py` | server screens suppS8 (~5 h on 116 cores) and suppS8A (~2 h on 128); MOOSE | [SuppFig8](protospine_Figs/SuppFig8/README.md) |
| Movies 1–4 | Dome growth on the landscape; Fig 5A outcomes; a Fig 5 run | `python3 make_movie1.py` etc. | from stored data | [Movies](protospine_Figs/Movies/README.md) |

Each figure README says what every panel shows, how to build it, how to
regenerate its data (commands and measured run times), what each file holds,
and how the figure differs from the first submission.
