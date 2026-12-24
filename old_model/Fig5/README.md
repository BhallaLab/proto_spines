# Figure 5: spine formation under correlated and uncorrelated synaptic input

(The working folder is `chemistry/fig6`, which is why some names say fig6. In the `v1-submission` version this was also Figure 5,
`source_codes_Fig5`.)

## Make the figure (from the stored data)

```bash
cd Fig5/poisson_correlations_simult_100
python3 all_plot.py               # shows the figure and saves Fig5.png (~15 s)
```

`all_plot.py` also imports `../chemistry_min_spacing_L50_100Hz/panelA.py`, so keep the folders
side by side.

| Panel | What | Data read |
|---|---|---|
| A | Outcome for two spines over spacing × inter-burst interval (8 bursts of 4 pulses at 100 Hz) | `../chemistry_min_spacing_L50_100Hz/spacingVsIBI_8.csv` |
| B | Spine lifetime, background-only input, inside (C) vs outside (NC) the stimulated zone | `onlyBG.csv` |
| C | Displacement of new spines relative to the input | `NstimL_10.0_kcat_enz_tiam_50.0_..._trial_<0-19>{stim,bg}.csv` |
| D–F | Membrane IRSp53 vs position and time for kcat 20 / 50 / 200 | `xml_cache/` (from `*membrane.xml`) + `*chemTimes.csv` |
| G–I | Lifetime, density, area of spines, C vs NC, kcat 20/50/200 (trials 0–14) | `life_data.hdf5`, `density_data.hdf5`, `area_data.hdf5` |

Code: `all_plot.py` imports `heatPanel.py` (D–F), `violin_script.py` (B, G–I), `corr.py` (C),
`readXML.py` and `panelA.py`.
Other plots in this folder: `plot_panelB.py` (panel B alone → `panelB.png`) and `dia_violin.py`
(spine diameter/height violins from `dia_data.hdf5`, `height_data.hdf5` → `dia_violin.png`;
this is Supp Fig S6).

**`xml_cache/`:** as in Fig 3, the three raw `*membrane.xml` files (15 MB each) are replaced by
cached results (`xml_cache/*.pkl.gz`). Delete `xml_cache/` to recompute from raw output.

## Supplementary Figure S5: number of bursts (nb = 3–8)

```bash
cd Fig5/chemistry_min_spacing_L50_100Hz
python3 Supp_fig.py               # -> Supp_heatmap_nb_3to8_spacing_upto8.png
```

With the raw runs present it recomputes `spacingVsIBI_<nb>_supp.csv` (spacings ≤ 8 µm); without
them it plots the stored CSVs.

## Regenerate the data (MOOSE)

The three folders have their own simulation code. `makeNewSpine.py` (with `chemModel.py`,
`tag.py`, `poisson_time.py`, `totalEnergy.py`, `dendShape.py`, `magicD.py`, `writeXML.py`,
`acc49_IR_v4_high_RT.g`, `prot_wt.xml`) is a 50 µm dendrite with IRSp53/Tiam/Rac chemistry and
synaptic input. `tag.py` parses the command line *when imported*. With `--post False` it draws
new random stimulus times (simulation). Analysis scripts that import it (`data_extract.py`,
`read_xyc_anim.py`) must be run with `--post True`, otherwise they overwrite the saved
`stim.csv` / `bg.csv`.

Run in this order:

1. **Background-only control** (panel B):
   ```bash
   cd Fig5/simult_bg_same_count_100Hz
   ./run_paper_grid.sh sim        # kcat 50, trials 0-19
   ./run_paper_grid.sh analyse    # track_life_converged.py -> onlyBG.csv, copied to ../poisson_correlations_simult_100/
   ```
2. **Main runs** (panels C–I):
   ```bash
   cd Fig5/poisson_correlations_simult_100
   ./run_paper_grid.sh sim        # kcat_enz_tiam 20, 50, 200 x trials 0-19
   ./run_paper_grid.sh analyse    # calc_life.py, calc_density.py, calc_area.py -> *.hdf5
   rm -rf xml_cache               # rebuilt by the next all_plot.py run
   ```
   The `calc_*.py` scripts add datasets with `create_dataset`, so `analyse` deletes the old
   `.hdf5` files first.
3. **Panel A and Supp Fig S5 (nb = 3–8)**:
   ```bash
   cd Fig5/chemistry_min_spacing_L50_100Hz
   ./run_paper_grid.sh sim        # nb 3-8 x spacing x burst frequency (grid in the script)
   ./run_paper_grid.sh analyse    # Supp_fig.py, then panelA.py (-> spacingVsIBI_8.csv for panel A)
   ```

### Movies

The supplementary movies 2–4 are made as described in [../SUPP_ANIMATIONS.md](../SUPP_ANIMATIONS.md).

For one run (e.g. kcat 50, trial 0), in `poisson_correlations_simult_100/`:
`python3 data_extract.py <same arguments as the simulation> --post True`, then
`python3 read_xyc_anim.py <same arguments> --post True`. This writes `animations/<tag>_part_N.mp4`
and joins them. `combine_parts.py` joins the parts again if needed. The movies need the `X.xml`,
`Y.xml`, `Ca.xml`, `cytosol.xml`, `marker.xml` output of that run, and `ffmpeg`.
In `chemistry_min_spacing_L50_100Hz/`, `merge_gifs.py` puts two GIFs side by side; edit the file
names at the top of the script.

## Notes for whoever continues this work

* `tag.py` and `chemModel.py` in `poisson_correlations_simult_100/` and
  `simult_bg_same_count_100Hz/` start with "Source Generated with Decompyle++": they were
  recovered from `.pyc` files. They are the code that produced the data, but they may differ
  cosmetically from the lost original source.
* In `onlyBG.csv`, `sync_life` equals `out_sync_life` in 19 of 20 trials. The docstring of
  `track_life_converged.py` explains that in these runs spines are rarely born or removed after
  convergence. Keep this in mind when interpreting panel B.
* `calc_area.py` (`get_height`) used to pass `rm` where `shape.get_shape` expects the mean
  curvature, so the "height" was only the saddle part rp·(1−cos θ) (median ≈ 63 nm). Fixed on
  2026-11-30 (passes `1/rm`) and `height_data.hdf5` regenerated from the raw runs: median ≈ 222 nm.
  `area_data.hdf5` and `dia_data.hdf5` came out byte-identical. Only `dia_violin.py`
  (Supp Fig S6) uses the heights; the Supp Fig S4 caption ("height of ≈ 0.06 µm") needs updating.
