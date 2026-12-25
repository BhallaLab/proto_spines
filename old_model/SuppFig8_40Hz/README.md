# Supplementary Figure S8: Fig 5 repeated with 40 Hz bursts

Same analysis as the main Fig 5 (folder `Fig5/` in this repository), but every burst is
10 pulses at 40 Hz instead of 4 pulses at 100 Hz.

## Make the figure (from the stored data)

```bash
cd SuppFig8_40Hz/poisson_correlations_simult
python3 all_plot.py               # shows the figure and saves SuppFig8_40Hz.png (~10 s)
```

`all_plot.py` imports `../chemistry_min_spacing_L50/panelA.py`, so keep the folders side by side.
It writes `histX_50.0_1.0.csv` / `histV_50.0_1.0.csv` (panel C data, git-ignored).

| Panel | What | Data read |
|---|---|---|
| A | Outcome for two spines over spacing × inter-burst interval, 3 bursts | `../chemistry_min_spacing_L50/spacingVsIBI_3.csv` |
| B | Spine lifetime, background-only input, C vs NC zone | `onlyBG.csv` (from `../simult_bg_same_count/`) |
| C | Distance between successive inputs, C vs NC | `NstimL_10.0_kcat_enz_tiam_50.0_..._trial_<0-19>{stim,bg}.csv` |
| D–F | Membrane IRSp53 vs position and time, kcat 20 (trial 1) / 50 (trial 0) / 200 (trial 0) | `xml_cache/` (from `*membrane.xml`) |
| G–I | Lifetime, density, area, C vs NC, kcat 20/50/200, trials 0–19 | `life_data.hdf5`, `density_data.hdf5`, `area_data.hdf5` |

Code: `all_plot.py` imports `heatPanel.py` (D–F), `violin_script.py` (B, G–I), `corr.py` (C),
`readXML.py` and `panelA.py`.

**`xml_cache/`:** as in Fig 3 and Fig 5, the three raw `*membrane.xml` files (15 MB each) are
replaced by cached results (`xml_cache/*.pkl.gz`, 1.3 MB). Delete `xml_cache/` to recompute from
raw output.

## Regenerate the data (MOOSE)

Each folder has its own copy of the simulation code (`makeNewSpine.py`, `chemModel.py`, `tag.py`,
`totalEnergy.py`, `dendShape.py`, `magicD.py`, `writeXML.py`, `acc49_IR_v4_high_RT.g`,
`prot_wt.xml`). Bursts are 10 pulses 25 ms apart (`burst_num_pulse`, `dt_b` in `tag.py` /
`chemModel.py`); the main-figure (100 Hz) copies in `Fig5/` use 4 pulses 10 ms apart.

1. **Panels C–I** (75 runs): `cd poisson_correlations_simult && ./run_paper_grid.sh sim`, then
   `./run_paper_grid.sh analyse` (`calc_life.py`, `calc_density.py`, `calc_area.py` → the three
   `.hdf5` files). Then delete `xml_cache/` and run `all_plot.py` once.
   `calc_life.py` imports `heatPanel.py`, so it also fills `xml_cache/` with every trial; those
   extra cache files can be deleted afterwards.
2. **Panel B** (20 runs): `cd simult_bg_same_count && ./run_paper_grid.sh sim`, then
   `./run_paper_grid.sh analyse` (`track_life.py` → `onlyBG.csv`, copied to
   `../poisson_correlations_simult/`).
3. **Panel A** (32 runs): `cd chemistry_min_spacing_L50 && ./run_paper_grid.sh sim`, then
   `./run_paper_grid.sh analyse` (`panelA.py` → `spacingVsIBI_3.csv`).

`writeXML` appends to existing `*.xml` files: delete old outputs before re-running.

## Notes

* `tag.py` in `poisson_correlations_simult/` and `simult_bg_same_count/` were recovered from `.pyc`
  files ("Source Generated with Decompyle++").
* These are the analysis scripts that made the published S8. The 100 Hz folder in `Fig5/`
  has later fixes that were **not** applied here: a rewritten `calc_life.py` (frame-to-frame
  domain tracking), `track_life_converged.py` instead of `track_life.py` for `onlyBG.csv`, and a
  guard in `violin_script.py` for the Wilcoxon test when all paired differences are zero. If S8
  is regenerated with the fixed scripts, its lifetime panels (B, G) and p-values may change.

Raw data: `paper_version_after_review1/chemistry/fig6/{poisson_correlations_simult,
chemistry_min_spacing_L50, simult_bg_same_count}` on the lab server (~50 GB). The figure was
checked pixel-for-pixel against the original `all_plot.py` run on that raw data, and
`spacingVsIBI_3.csv` was reproduced exactly from the raw panel A runs.
