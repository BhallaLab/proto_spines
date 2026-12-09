# Supplementary Figure S3: signalling response to periodic vs burst glutamate input

## Make the figure (from the stored data)

```bash
cd SuppFig3_signaling
python3 heatmap_time_trace_heatmap.py   # shows the figure and saves SuppFig3_signaling.png (~20 s)
```

The script also reads `burst_100Hz/`, so keep both folders. It writes two scratch files,
`delete_<t>.csv` and `deleteB_<t>.csv` (git-ignored; safe to delete).

| Panel | What | Runs read |
|---|---|---|
| A (column 1) | Space–time heatmaps of Ca, CaMKII_act, Tiam, Rac, IRSp53_act; periodic input, 60 single pulses | `Source_8000.0_nb_60_..._ypos_2.5e-07_..._freq_1.0_..._typeStim_s*` |
| B (column 2) | Same, 6 bursts of 10 pulses at 40 Hz | `Source_8000.0_nb_6_..._ypos_2.5e-07_..._freq_1.0_..._typeStim_b*` |
| C (column 3) | Same, 15 bursts of 4 pulses at 100 Hz, 0.2 s between bursts | `burst_100Hz/Source_8000.0_nb_15_..._ypos_2.5e-07_..._freq_5.0_..._typeStim_b*` |
| D, G | Peak total calcium / IRSp53_act vs release height y, periodic | `..._nb_60_..._ypos_<y>_..._freq_1.0_..._typeStim_s{Ca,cytosol}.xml` |
| E, H | Same, 40 Hz bursts | `..._nb_6_..._ypos_<y>_..._freq_1.0_..._typeStim_b{Ca,cytosol}.xml` |
| F, I | Same, 100 Hz bursts | `burst_100Hz/..._nb_15_..._ypos_<y>_..._freq_5.0_..._typeStim_b{Ca,cytosol}.xml` |

y = 0.1, 0.25, 0.5, 0.75, 1.5, 2, 3, 4, 5, 6, 7 µm. The `*chemTimes.csv` files (time of each
saved step) are stored here; the XML data come from `xml_cache/`.

All panels for columns A and B use the `--freq 1.0` runs (one pulse or burst per second), as the
titles say. Until 2026-12-07 the profiles D, E, G, H read the `--freq 0.5` runs (one every 2 s);
switching to 1 Hz raised the profile peaks by 4–26 % without changing their shape.

**`xml_cache/`:** the figure reads 79 raw MOOSE XML files (~1.0 GB), which are not in the
repository. The script keeps only what it plots (the time rows used for the heatmaps, the
voxels used for the calcium heatmaps, and the totals for the profiles) in `xml_cache/*.pkl.gz`
(5 MB) and reads them from there. If the raw XML files are in the folders and `xml_cache/` is
deleted, the cache is rebuilt from the raw data.

## Regenerate the data

Both folders have their own copy of the simulation code (`makeNewSpine.py`, `chemModel.py`,
`tag.py`, `totalEnergy.py`, `dendShape.py`, `magicD.py`, `Gauss_stim.py`, `writeXML.py`,
kinetic model `acc49_IR_v4_high_RT.g`, `prot_wt.xml`). They differ in the burst pattern:

| Folder | Pulses per burst (`tag.py`) | Interval within a burst (`chemModel.py`) | Threshold (`makeNewSpine.py`) |
|---|---|---|---|
| `./` | 10 | 25 ms (40 Hz) | 0.001 |
| `burst_100Hz/` | 4 | 10 ms (100 Hz) | 0.0025 |

In both, `tag.py` sets runtime = 200 s with 15 s of settling before the first pulse, and
`--freq` is the rate of single pulses (`--typeStim s`) or of bursts (`--typeStim b`).

```bash
./run_paper_grid.sh               # 22 runs: A, B heatmaps + D, E, G, H profiles
burst_100Hz/run_paper_grid.sh     # 11 runs: C heatmap + F, I profiles
```

Runs need MOOSE and start `MAX_JOBS` (default 8) in parallel. `writeXML` appends to existing
`*.xml` files, so delete old outputs before re-running. Then delete `xml_cache/` and run the
plotting script once to rebuild it. `run_original.sh` in each folder is the authors' last
hand-edited run script.

Raw data: `paper_version_after_review1/chemistry/singleVsBurst_small_dt_high_thresholf/` on the
lab server (this folder also contains other runs, e.g. nb 3/9/30/90 and --freq 2.0, that are
not in the figure).
