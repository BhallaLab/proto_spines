# proto_spines

Code and processed data for the figures of the proto-spine paper.

The code as it was at the first submission is kept under the git tag **`v1-submission`**
(`git checkout v1-submission`).

---

## 1. Running the code

### Setup

```bash
git clone https://github.com/BhallaLab/proto_spines.git
cd proto_spines
pip install -r requirements.txt     # Python 3.10; see the file for the exact versions
```

This is all that is needed to make the figures from the stored data (section 3).
Running new simulations (section 2) also needs **MOOSE** (pymoose with rdesigneur; version
used: 4.0.0.dev20240228, https://github.com/BhallaLab/moose-core).

### How to run a script

* Run every script **from its own folder**: all paths are relative to it,
  e.g. `cd Fig3/1_minute && python3 fig3.py`.
* Plotting scripts show the figure in a matplotlib window and also save it as a PNG in the
  same folder. Set `MPLBACKEND=Agg` to save without opening a window.
* Each figure folder has a README that lists its scripts, the data they read, and the
  pipeline (simulation, then analysis, then plot).

There are two kinds of computation:

* **Energy-landscape / analytical calculations** (`prob_comp.py`, `compute_geom.py`,
  `wave_sol.py`): plain Python + SciPy, no MOOSE. `prob_comp.py` uses all CPU cores and takes
  1–2 h per run.
* **Reaction–diffusion + membrane simulations** (`makeNewSpine.py`, run through MOOSE). Each
  run is single-threaded and takes minutes to hours.
  * `tag.py` holds the command-line arguments and global settings (run time, stimulus, whether
    the signalling chemistry is on).
  * `chemModel.py` builds the signalling chemistry from the kinetic model
    `acc49_IR_v4_high_RT.g` (GENESIS kinetikit format), with molecular weights from
    `prot_wt.xml`.
  * `totalEnergy.py` and `dendShape.py` compute the membrane energy and optimise its shape.
  * `writeXML.py` / `readXML.py` write and read the `*.xml` outputs.

  Each simulation folder has its own copy of these files, and the copies differ between
  folders (run time, stimulus, reactions). Always run a simulation in the folder it belongs to.

## 2. Generating new data

Every folder that contains simulations has a **`run_paper_grid.sh`** that runs exactly the
parameter grid used in the paper:

```bash
cd <figure folder>
MAX_JOBS=16 ./run_paper_grid.sh      # MAX_JOBS runs in parallel
```

The default `MAX_JOBS` and any optional arguments (for example a stage such as `sim`) differ
between folders; they are described at the top of each `run_paper_grid.sh`.

The figure READMEs list which folders to run for each figure, in which order, and how long
the runs take. Other run scripts in the folders (`run.sh`, `run_original.sh`) do not
reproduce the paper's grid; use `run_paper_grid.sh`.

Before re-running simulations:

* `writeXML` **appends** to existing `*.xml` outputs. Delete the old output of a run before
  re-running it.
* Parameters are encoded in the output file names (`CytConc_0.0004_ns_2_...phi.csv`,
  `NstimL_10.0_kcat_enz_tiam_50.0_..._trial_3membrane.xml`, …). The plotting scripts find their
  input through these names, so keep the numeric formats exactly as in the run scripts
  (e.g. `-100.0`, not `-100`).
* Panels that need raw XML output (Fig 3 D–H, Fig 4 C–F, Supp Fig 3, Fig 5 D–F, Supp Fig 8 D–F)
  read small cached results from `xml_cache/`. After regenerating the simulations, delete
  `xml_cache/`; the next plot run rebuilds it from the new raw data.

The four supplementary movies are made as described in [SUPP_ANIMATIONS.md](SUPP_ANIMATIONS.md).

The full simulation output used for the paper (~470 GB) is not in this repository. It is on
the lab server in `paper_version_after_review1/physics/` and
`paper_version_after_review1/chemistry/`; the folder names are listed in section 3.

## 3. Generating the figures of the paper

From the processed data stored in this repository (about 1 minute; no MOOSE or raw data
needed):

```bash
./make_all_figures.sh               # all figures -> figures/*.png, logs in figures/<name>.log
./make_all_figures.sh Fig3          # only entries whose name contains "Fig3"
```

Compare the results with the reference images in [`expected_figures/`](expected_figures),
pixel for pixel. To look at one figure interactively, run its script from its folder (table
below) without `MPLBACKEND=Agg`.

> Panels that are schematics or microscopy images (e.g. Fig 1 A–B, Fig 2 C) are left
> empty by the scripts; they were added when the figures were assembled.

| Figure | Folder | Command | Details |
|---|---|---|---|
| **Fig 1** | `Fig1/` | `python3 plot_essentials.py` | [Fig1/README.md](Fig1/README.md) |
| **Fig 2** | `Fig2/fig2_data/` | `python3 fig2.py` | [Fig2/README.md](Fig2/README.md) |
| **Fig 3** | `Fig3/1_minute/` | `python3 fig3.py` | [Fig3/README.md](Fig3/README.md) |
| **Fig 4** | `Fig4/Ca_chem_quantification/` | `python3 heatmap_sim.py` | [Fig4/README.md](Fig4/README.md) |
| **Fig 5** | `Fig5/poisson_correlations_simult_100/` | `python3 all_plot.py` | [Fig5/README.md](Fig5/README.md) |
| Fig 6 | — | schematic, no code | |
| Supp Fig 1 (mechanical parameters) | `SuppFig1_params/` | `python3 supp_fig1.py` | [SuppFig1_params/README.md](SuppFig1_params/README.md) |
| Supp Fig 2 (spine-merging energy) | `Fig3/supp_merge_energy/` | `python3 compare_energy.py` | [Fig3/README.md](Fig3/README.md) |
| Supp Fig 3 (periodic vs burst signalling) | `SuppFig3_signaling/` | `python3 heatmap_time_trace_heatmap.py` | [SuppFig3_signaling/README.md](SuppFig3_signaling/README.md) |
| Supp Fig 4 (parameter sensitivity) | `SuppFig4_param_sensitivity/` | `python3 scan_heatmap.py` | [SuppFig4_param_sensitivity/README.md](SuppFig4_param_sensitivity/README.md) |
| Supp Fig 5 (number of bursts 3–8) | `Fig5/chemistry_min_spacing_L50_100Hz/` | `python3 Supp_fig.py` | [Fig5/README.md](Fig5/README.md) |
| Supp Fig 6 (proto-spine diameter and height, C vs NC) | `Fig5/poisson_correlations_simult_100/` | `python3 dia_violin.py` | [Fig5/README.md](Fig5/README.md) |
| Supp Fig 7 (protrusions in experiments) | `SuppFig7_exp_protrusions/` | see its README | [SuppFig7_exp_protrusions/README.md](SuppFig7_exp_protrusions/README.md) |
| Supp Fig 8 (Fig 5 with 40 Hz bursts) | `SuppFig8_40Hz/poisson_correlations_simult/` | `python3 all_plot.py` | [SuppFig8_40Hz/README.md](SuppFig8_40Hz/README.md) |

`make_all_figures.sh` also makes three additional plots (`figures/extra_*.png`) from
`Fig2/fig2_data/energy_compare.py`, `Fig2/fig2_data/spine_shapes.py` and
`Fig5/poisson_correlations_simult_100/plot_panelB.py`.

To make the figures from newly generated data, first run the simulations and analyses
(section 2), delete the `xml_cache/` folders, then run `./make_all_figures.sh`.

### Repository layout

Folder names mirror the folders of the raw data on the lab server (in brackets).

```
make_all_figures.sh        make all figures from the stored data
expected_figures/          reference output of make_all_figures.sh
requirements.txt
Fig1/                      energy landscapes, Fig 1           (physics/Fig1)
SuppFig1_params/           Supp Fig 1                         (physics/supp_fig_param)
Fig2/                      wave pinning vs energy minimum     (physics/Fig2)
Fig3/                      IRSp53 spine competition/merging   (physics/Fig3)
Fig4/                      signalling model vs experiments    (chemistry/chem_exp_sim)
Fig5/                      Poisson / burst input, chemistry   (chemistry/fig6)
SuppFig3_signaling/        periodic vs burst signalling       (chemistry/singleVsBurst_small_dt_high_thresholf)
SuppFig4_param_sensitivity/                                   (chemistry/param_scan_2)
SuppFig7_exp_protrusions/                                     (exp_protrusions)
SuppFig8_40Hz/             Fig 5 with 40 Hz bursts            (chemistry/fig6/poisson_correlations_simult, ...)
```
