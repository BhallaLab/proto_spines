# proto_spines: figure code

Code that generates the figures of the proto-spine paper. Each figure has its
own folder under `protospine_Figs/`:

```
protospine_Figs/
  landscape.py        shared code: energy landscape of a membrane dome
  Fig1/  ...  Fig5/   one folder per figure
protospine_2nd_order/ the model (energy, dendrite simulation) used by all figures
protospine_1st_order/ the first-submission model, repackaged (regression tests)
old_model/            figure code and data of the earlier model, kept for reference:
  first_submission/   as at the first submission (also tag v1-submission)
  Fig1/ ... SuppFig8/ as revised after review (also tag v2-review)
```

The figures use the revised ("second-order") model in `protospine_2nd_order/`.
See its `README.md` for how it differs from the model of the first submission.

## Setup

```bash
git clone --depth 1 https://github.com/BhallaLab/proto_spines.git
cd proto_spines
pip install numpy scipy pandas matplotlib
```

Python 3.10 or later. Figs 1–3 need nothing else. Fig 4 needs MOOSE with
jardesigner (the development build). The requirements of Fig 5 will be listed
when its folder is added.

## How the scripts work

Each figure folder has two steps:

1. **`make_figN_data.py`** runs the calculations and writes CSV files to
   `data/` in the figure folder. It runs jobs in parallel, one per parameter
   set. Options:
   * `--jobs N` sets the number of processes (default: all cores).
   * `--quick` computes a coarse version, written to `data_quick/`, to test
     the setup quickly.
   * Files that already exist are skipped, so an interrupted run can be
     restarted with the same command. `--force` recomputes everything.
2. **`plot_figN.py`** reads `data/` and writes `FigN.png`. Plotting takes
   seconds, and the layout or the choice of example panels can be changed
   without recomputing. `--data data_quick` plots the coarse data.

The scripts can be run from any directory. The `data/` folders are not part of
the repository; regenerate them with step 1.

Panels that are schematics or microscopy images are left empty by the
scripts.

## Figures

| Figure | Content | Folder | Compute time | Details |
|---|---|---|---|---|
| **Fig 1** | Energy landscapes of a membrane bump: sharp and shallow branches, phase diagrams, energy terms, shapes (panels C–J) | `protospine_Figs/Fig1/` | about 10 CPU-hours: about 15 min on 64 cores, 1.5–2 h on an 8-core laptop | [Fig1/README.md](protospine_Figs/Fig1/README.md) |
| **Fig 2** | Wave pinning vs energy minimisation: wave speed, steady-state energies, spine merging, where spines form over k_agg × concentration (panels D–H; A, B from stored data) | `protospine_Figs/Fig2/` | about 1 CPU-hour: about 10 min on 16 cores | [Fig2/README.md](protospine_Figs/Fig2/README.md) |
| **Fig 3** | Spine formation, competition and merging: final spine number, N-spine energy minima, kymographs of competing and merging spines, depletion around a spine, minimum spacing (panels A–I) | `protospine_Figs/Fig3/` | about 30 CPU-hours: 30–40 min on 64 cores | [Fig3/README.md](protospine_Figs/Fig3/README.md) |
| **Fig 4** | Synaptic signalling model against experiments: glutamate vs release height, calcium, the Camui-α CaMKII signal, Rac1-GTP, activated IRSp53 (panels B–F) | `protospine_Figs/Fig4/` | about 10 s (4 runs in parallel) | [Fig4/README.md](protospine_Figs/Fig4/README.md) |
| Fig 5 | *to be added* | `protospine_Figs/Fig5/` | | |

### Fig 1

```bash
cd protospine_Figs/Fig1
python3 make_fig1_data.py --jobs 64     # about 15 min on 64 cores
python3 plot_fig1.py                    # -> Fig1.png
```

To run on a remote server and log out while it runs:

```bash
nohup python3 make_fig1_data.py --jobs 64 > fig1_run.log 2>&1 &
```

Fig 1 runs 100 jobs, so more than 100 processes give no gain. The slowest job
takes about 13 min, so about 64 processes already reach the shortest wall
time. A quick test run: `python3 make_fig1_data.py --quick`, then
`python3 plot_fig1.py --data data_quick` (about 15 min on an 8-core laptop).

The concentrations and example parameter points differ from the first
submission, because the revised model needs them to show the same
configurations. `Fig1/README.md` explains the choices.

### Fig 2

```bash
cd protospine_Figs/Fig2
python3 make_fig2_data.py --jobs 64     # about 10 min
python3 plot_fig2.py                    # -> Fig2.png
```

Fig 2 uses Fig 1's parameters (k̂ 40, k_agg −40). `Fig2/README.md` explains
how the simulated spines are started.

### Fig 3

```bash
cd protospine_Figs/Fig3
python3 make_fig3_data.py --jobs 64     # about 30-40 min
python3 plot_fig3.py                    # -> Fig3.png
```

Fig 3 uses k̂ 40 with k_agg −60, because its spines start from seeded nuclei,
which dissolve at Fig 1's k_agg −40 below about 0.6 µM. `Fig3/README.md`
explains the choice.

### Fig 4

```bash
cd protospine_Figs/Fig4
python3 make_fig4_data.py               # about 10 s; needs MOOSE with jardesigner
python3 plot_fig4.py                    # -> Fig4.png
```

Fig 4 has no dome or mechanics: it runs the signalling chemistry in MOOSE, in
one voxel under the glutamate release site. Panel D is a special case (spine
Ca, the Camui-α reporter, and translocation to the PSD); `Fig4/README.md`
explains it.
