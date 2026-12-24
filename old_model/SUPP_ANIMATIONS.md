# Supplementary movies (Supp_mov_1 – Supp_mov_4)

How to regenerate the four supplementary animations. Every movie is made in two steps:
(1) a script in this repository writes one or more `.mp4` files, (2) `ffmpeg` combines them
and converts the result to a GIF. Step 2 was done by hand for the paper and was not kept as a
script, so the commands are given here.

| Movie | Shows | Panels | GIF |
|---|---|---|---|
| 1 | Fig 1: membrane shape grows along the energy landscape, low vs high branch | Low (φ 1200, k_agg −60, k̂ 40) and High (φ 5000, k_agg −100, k̂ 120) | 2400×800, 36 frames, 10 fps |
| 2 | Fig 5A / Supp Fig: two spines, burst stimulus, spacing 0.5 µm vs 2.0 µm, 5 Hz | 2 runs | 1600×650, 122 frames, 25 fps |
| 3 | Same, spacing 2.0 µm at 1 Hz vs spacing 16.0 µm at 0.25 Hz | 2 runs | 1600×650, 150 frames, 25 fps |
| 4 | Fig 5 C–I: correlated + uncorrelated Poisson input, kcat_enz_tiam 50, trial 0 | 1 run | 800×600, 402 frames, 5 fps |

## Requirements

* `ffmpeg` and `ffprobe` on PATH (not installed by `requirements.txt`; `sudo apt install ffmpeg`, or `pip install --user imageio-ffmpeg` and link the binary it installs as `ffmpeg` on PATH; that build has no `ffprobe`, which only `Fig1/side_by_side.py` needs).
  Check with `ffmpeg -version`. Without it matplotlib cannot write `.mp4` and the scripts stop at the save call.
* Plotting scripts: `/usr/bin/python3`, `MPLBACKEND=Agg`. Movies 2–4 need the raw XML output of
  the simulations, which are **not** in this repository (see below), so they need MOOSE
  (`PYTHONPATH=/home/bhalla/vinuvarghese/moose-latest/moose-core/python`, `/usr/bin/python3`) unless you work in the
  lab working folders, where the raw output of all these runs exists.
* All commands run from the folder named in the step, with that folder's own copy of `tag.py`,
  `makeNewSpine.py`, … Never mix modules across folders.

## What you need if you only have this repository

| Movie | Available in the repo | Missing |
|---|---|---|
| 1 | Scripts and inputs for the High movie (`Fig1/plot_shapes_patch.py`, `5000.0_-100.0geom_param.csv`, `change_k/..._-100.0_5000.0_120.0.csv`); the finished `Low_1200.0_shape.mp4` | Inputs to remake the Low movie (see below). `ffmpeg` and `ffprobe` |
| 2, 3 | Scripts (`makeNewSpine.py`, `data_extract.py`, `read_xyc_anim.py`, `tag.py`, …), the kinetikit model, `prot_wt.xml` | All simulation output: no raw `.xml`, no `chemTimes.csv`, `shapeTimes.csv`, `stimD.csv`. Re-simulate the 4 runs with MOOSE |
| 4 | Same scripts, plus `chemTimes.csv`, `stim.csv` and `bg.csv` for kcat 50, trial 0 | Raw `.xml` output. Re-simulate with MOOSE |

Movies 2–4 therefore need either:

* **the raw output of the runs from the lab server** (about 50–100 MB per run for movies 2 and 3, about 400 MB
  for movie 4, in `chemistry/fig6/chemistry_min_spacing_L50_100Hz/` and
  `chemistry/fig6/poisson_correlations_simult_100/`): copy the files of the run whose names start with `<tag>`
  next to the scripts and skip the simulation step; or
* **MOOSE** (4.0.0.dev20240228, `/usr/bin/python3`, `PYTHONPATH=.../moose-core/python`) to re-run the
  simulations (the `makeNewSpine.py` lines below). The simulation step was **not** re-run when this guide was
  written, so a re-simulated run may differ in detail from the stored one.

For movie 4 the stimulus is random. The repo has the saved `stim.csv` and `bg.csv` of kcat 50, trial 0. To reuse
them, simulate with `--post True` (not `--post False`, which draws a new stimulus and overwrites the saved files).
The burst runs of movies 2 and 3 are deterministic.

The scripts in the repo are identical to the ones used to test this guide.

## Movie 1 (Fig 1)

In `Fig1/`:

```bash
python3 plot_shapes_patch.py          # High_5000.0_shape.mp4 (script is set to High, 5000, -100, k̂ 120)
python3 side_by_side.py               # Low_1200.0_High_5000.0_side_by_side.mp4 (reads the two files below)
ffmpeg -i Low_1200.0_High_5000.0_side_by_side.mp4 -r 10 Low_High.gif
```

* `side_by_side.py` expects `Low_1200.0_shape.mp4` and `High_5000.0_shape.mp4` in the folder
  and draws the parameter text on each panel.
* `Low_1200.0_shape.mp4` is stored as is. `plot_shapes_patch.py` cannot remake it from this repository:
  it reads `change_k/mu-4.5_probability_-60.0_1200.0_40.0.csv`, which was never saved. To make a new one,
  first create that file with `cd change_k && python3 prob_comp.py --k_agg1 -60.0 --phi_entire 1200.0 --khat 40`
  (1–2 hours, all cores) and make sure `1200.0_-60.0geom_param.csv` is in `Fig1/`
  (`compute_geom.py`). Then edit the top of `plot_shapes_patch.py`:
  `phi_entire = 1200.0`, `branch = "Low"`, `k_agg = -60.0`, `select_khat = 40.0`.
  The stored Low movie came from an earlier parameter set, so a new one can differ slightly.

## Movies 2 and 3 (two burst-stimulus runs side by side)

Folder: `Fig5/chemistry_min_spacing_L50_100Hz/` (working folder `chemistry/fig6/chemistry_min_spacing_L50_100Hz/`).
Each panel is one run. The runs are 2 spines, 8 bursts (`--nb 8`):

| Panel | `--spacing` = `--dummy_spine_spacing` | `--freq` |
|---|---|---|
| Movie 2 left | 0.5 | 5.0 |
| Movie 2 right | 2.0 | 5.0 |
| Movie 3 left | 2.0 | 1.0 |
| Movie 3 right | 16.0 | 0.25 |

(Movie 3 right also works with `--nb 7`; only its first 150 frames are used. 0.25 Hz is not in
`run_paper_grid.sh`; those runs came from `run.sh`.)

**Shortcut:** `Fig5/chemistry_min_spacing_L50_100Hz/make_movie.sh` does the steps below for any
spacing, frequency and `--nb`. `./make_movie.sh` alone prints the values used in the paper and the
stored outcome of each (spacing, frequency) pair. `./make_movie.sh [--nb N] SP F` makes one movie,
`SP1 F1 SP2 F2` also makes the side-by-side GIF with titles. It never simulates unless you add
`--simulate`; without it, it needs the raw output of the run next to the scripts and stops with a
message if that is missing. `--help` lists the other options.

For each of the four runs, with `SP` and `F` from the table:

```bash
cd Fig5/chemistry_min_spacing_L50_100Hz
ARGS="--ns 2 --kagg -100.0 --mu0 -4.5 --spacing $SP --nb 8 --freq $F --yposR 1.0 --ypos 0.25 \
      --bfreq 1.0 --bs 1.0 --s 8000 --typeStim b --spine_create_delay 5.0 --NstimL 2 \
      --cyt_conc 0.0002 --dummy_spine_spacing $SP --coactive 0.0"
# 1. simulate (skip if the raw output of this run already exists; delete old output first: writeXML appends)
python3 makeNewSpine.py $ARGS
# 2. extract shape time series -> <tag>X.xml, <tag>Y.xml   (delete old X.xml / Y.xml first)
python3 data_extract.py $ARGS
# 3. render the frames -> <tag>shapeN3.mp4 (800x600, 25 fps)
MPLBACKEND=Agg python3 read_xyc_anim.py $ARGS
```

`<tag>` is `NstimL_2.0_nb_8_spine_spacing_$SP_spacing_$SP_freq_${F}_ypos_0.25_coactive_0.0`, so
use `SP`/`F` formatted as in the table (`0.5`, `2.0`, `5.0`, `0.25`).
`data_extract.py` also opens plots; set `MPLBACKEND=Agg` for it too.

Then combine two movies. This adds a 50 px white title strip above each panel, stacks the
panels, stops at the shorter one and writes the GIF at 25 fps (default GIF palette, no extra options):

```bash
L=<left tag>shapeN3.mp4 ; R=<right tag>shapeN3.mp4
T1="spacing = 0.5 um, freq = 5.0 Hz" ; T2="spacing = 2.0 um, freq = 5.0 Hz"
ffmpeg -i "$L" -i "$R" -filter_complex "
 [0:v]pad=iw:ih+50:0:50:white,drawtext=text='$T1':fontsize=26:fontcolor=black:x=(w-text_w)/2:y=10[l];
 [1:v]pad=iw:ih+50:0:50:white,drawtext=text='$T2':fontsize=26:fontcolor=black:x=(w-text_w)/2:y=10[r];
 [l][r]hstack=inputs=2:shortest=1" -r 25 Supp_mov_2.gif
```

Movie 3: `T1="spacing = 2.0 um, freq = 1.0 Hz"`, `T2="spacing = 16.0 um, freq = 0.25 Hz"`.
Titles in the stored GIFs read `spacing = X um, freq = Y Hz`.
(`merge_gifs.py` in the folder does the side-by-side step for two GIFs, but it adds no titles
and its file names are hard-coded.)

Check: the stored GIFs have 122 and 150 frames. Frame 61 of movie 2 shows `t = 30.2` in both
panels; frame 75 of movie 3 shows `t = 27.0` (left) and `t = 17.8` (right).

## Movie 4 (Fig 5, correlated + uncorrelated Poisson input)

Folder: `Fig5/poisson_correlations_simult_100/` (working folder `chemistry/fig6/poisson_correlations_simult_100/`).
The run is kcat_enz_tiam 50, trial 0 (the other two GIFs in the working folder's `animations/` are kcat 20 and 200).

```bash
cd Fig5/poisson_correlations_simult_100
ARGS="--ns 2 --kagg -100.0 --mu0 -4.5 --spacing 1.0 --nb 1 --freq 0.1 --yposR 1.0 --ypos 0.25 \
      --bfreq 1.0 --s 8000 --typeStim b --spine_create_delay 5.0 --NstimL 10.0 --cyt_conc 0.00005 \
      --dummy_spine_spacing 30.0 --coactive 1.0 --mixed True --bgy 1 --kcat_enz_tiam 50 --trial 0"
# 1. simulate (same as run_paper_grid.sh sim, trial 0, kcat 50). To reuse the saved stimulus use --post True:
#    python3 makeNewSpine.py $ARGS --post True
# 2.-3. analysis scripts must use --post True: it re-reads the saved stim.csv/bg.csv. --post False would overwrite them.
python3 data_extract.py $ARGS --post True
```

Before step 3 edit `read_xyc_anim.py`. The stored GIF was made with the playback speed
increasing from 5 to 30 fps in steps of 5 (frame times in the GIF show this), but the script
as stored has 4 and 2:

```python
start_rate = 5      # was 4
rate_shift = 5      # was 2
```

```bash
MPLBACKEND=Agg python3 read_xyc_anim.py $ARGS --post True   # -> animations/<tag>_part_0..5.mp4 and <tag>.mp4
ffmpeg -i "animations/<tag>.mp4" -r 5 animations/50_t0.gif
```

`<tag>` = `NstimL_10.0_kcat_enz_tiam_50.0_spine_spacing_30.0_spacing_1.0_bfreq_1.0_coactive_1.0_mixed_True_trial_0`.
`combine_parts.py` only re-joins the six part files if the join inside `read_xyc_anim.py` fails.

Check: the GIF has about 400 frames at 200 ms (the stored one has 402; a test run gave 401). Frame 0 shows `t = 0.0`, frame 100 `t = 20.0`,
the last frame `t` is about 199 (the speed-up is what matters: `t` about 47 at frame 200 and about 98 at frame 300).

## How this was worked out and tested

The four stored GIFs are byte-identical to GIFs in the working folders (`physics/Fig1/Low_High.gif`,
`chemistry/fig6/chemistry_min_spacing_L50_100Hz/s05_2_5_5.gif` and `s2_16_f1_025.gif`,
`chemistry/fig6/poisson_correlations_simult_100/animations/50_t0.gif`). The parameters were read
from the titles and `t =` labels in the frames and matched against the number of frames in each
run's `chemTimes.csv`.

The pipeline was then re-run from the stored raw data (in a scratch copy) with ffmpeg 9.0.2 from
`pip install --user imageio-ffmpeg`, and compared with the stored GIFs:

* Movie 1: converting the stored side-by-side mp4 with `-r 10` gives pixel-identical frames.
* Movies 2, 3: same size (1600x650), frame count (122, 150) and frame duration (40 ms); the plots
  and `t` labels are identical. Only the title typeface differs (ffmpeg's default font).
* Movie 4: same size and frame duration, 401 vs 402 frames, same speed-up profile, same plots.
  With the stored speeds (4, 2) the playback would be different; use 5, 5.

Timing: `data_extract.py` about 8 min and `read_xyc_anim.py` about 8 min for movie 4 (single core);
the four movie 2/3 runs took a few minutes each when run in parallel.
