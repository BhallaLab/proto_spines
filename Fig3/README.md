# Figure 3: IRSp53-driven spine formation, competition and merging

## Make the figure (from the stored data)

```bash
cd Fig3/1_minute
python3 fig3.py                   # shows the figure and saves Fig3.png (~10 s)
```

The script reads `../3_minutes/` as well, so keep both folders.

| Panel | What | Data read |
|---|---|---|
| A | Final number of spines (N = 4 initial, delay 2 s) over spacing × IRSp53 conc. | `../3_minutes/CytConc_<c>_ns_4_spine_create_delay_2.0_spine_spacing_<s>{shapeTimes,phi,hmean,theta,sstart,cConc,rp}.csv` (c 0.1–0.7 µM, s 0.2–1.0 µm); state at t ≈ 122 s |
| B, C | Analytical minimum-energy shapes for N = 4, 2, 1 | `analytical_refined/N{1,2,4}_probability_-100.0_{0.1,0.15,0.2,0.3,0.4}.csv` (via `NVsConc_energy.py`) |
| D–F | Membrane IRSp53 vs time for 2 spines, 0.4 µM, spacing 0.3 / 0.5 / 1.0 µm, delay 25 s | `xml_cache/` + `CytConc_0.0004_ns_2_spine_create_delay_25.0_*` csv |
| G | Merging: 0.8 µM, spacing 0.5 µm, delay 5 s | `xml_cache/` + `CytConc_0.0008_ns_2_spine_create_delay_5.0_spine_spacing_0.5*` csv |
| H | Cytosolic IRSp53 profile around one spine (N = 1) at t = 50 s, 0.4/0.6/0.8 µM | `xml_cache/` + `CytConc_<c>_ns_1_spine_create_delay_0.0_spine_spacing_0.5*` csv |
| I | Minimum spacing at which 2 spines survive, over conc. × delay | `CytConc_<c>_ns_2_spine_create_delay_<d>_spine_spacing_<s>phi.csv` |

**`xml_cache/`:** panels D–H need the raw `*membrane.xml` / `*cytosol.xml` simulation output
(~700 MB), which is not in the repository. `fig3.py` stores the extracted results in
`xml_cache/*.pkl.gz` (336 kB) and reads them from there. If the raw XML files are in this folder
and `xml_cache/` is deleted, the cache is rebuilt from the raw data.

## Regenerate the data

All simulations use `makeNewSpine.py` (MOOSE). It loads the kinetic model `acc49_IR_v4_high_RT.g`
and `prot_wt.xml`, and uses `chemModel.py`, `totalEnergy.py`, `dendShape.py`, `tag.py`
(command-line parameters, run time), `writeXML.py` and `magicD.py`. Command pattern:

```bash
python3 makeNewSpine.py --ns <N> --kagg -100.0 --mu0 -4.5 --cytD 0.4 \
        --dummy_spine_spacing <um> --cyt_conc <mM> --spine_create_delay <s>
```

Delete old outputs before re-running a parameter set: XML outputs are appended to.

1. **Panel A** (63 runs, 180 s simulated each):
   `cd Fig3/3_minutes && ./run_paper_grid.sh`. The `tag.py` here sets runtime = delay + 180 s.
2. **Panels D–I** (163 runs, 60 s simulated each):
   `cd Fig3/1_minute && ./run_paper_grid.sh`, i.e. N = 2 for delay {0.2, 5, 10, 15, 25} s ×
   conc. {0.2, 0.4, 0.6, 0.8} µM × spacing {0.2 … 1.5} µm, and N = 1 at 0.4/0.6/0.8 µM.
   Then delete `xml_cache/` and run `fig3.py` once to rebuild it.
3. **Panels B, C** (no MOOSE; 15 runs, each uses all cores):
   `cd Fig3/1_minute/analytical_refined && ./run_paper_grid.sh`
   (`prob_comp.py --k_agg1 -100.0 --conc <µM> --N <N>` → `N<N>_probability_-100.0_<conc>.csv`).

The original run scripts (`run_delay*.sh`, `3_minutes/run_ph.sh`) were edited in place between
batches; `run_paper_grid.sh` reproduces the complete grid found in the original output.

---

# Supplementary Figure 2: energy of two merging spines (`supp_merge_energy/`)

```bash
cd Fig3/supp_merge_energy
python3 compare_energy.py         # reads energy_0.66.csv -> energy_comparison.png
```

To regenerate `energy_0.66.csv`: `./run_paper_grid.sh`. It runs one MOOSE simulation (N = 2,
0.8 µM, spacing 0.66 µm, delay 0.2 s, 500 s), then
`data_extract.py --ns 2 --kagg -100.0 --mu0 -4.5 --cytD 0.4 --cyt_conc 0.8e-3 --dummy_spine_spacing 0.66 --spine_create_delay 0.2`
(→ `energy_0.66.csv`), then `compare_energy.py`. `data_extract.py` needs these arguments because
it imports `tag.py`. It also opens diagnostic plot windows.
(The original sweep, `run_ph.sh`, ran spacings 0.64–0.76 µm; only 0.66 µm is used.)
