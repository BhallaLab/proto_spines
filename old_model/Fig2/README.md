# Figure 2: wave pinning vs energy minimisation

## Make the figure (from the stored data)

```bash
cd Fig2/fig2_data
python3 fig2.py                   # shows the figure, saves Fig2.png (and writes df_heatmap.csv)
```

Panel C is left empty by the script (schematic).

| Panels | Data read (paths relative to `Fig2/`) | Made by (step below) |
|---|---|---|
| A, B: Turing vs wave-pinning patterns | `abstract_plots_fig2/Turing_50_6e-05_1_1_5000.0.csv`, `abstract_plots_fig2/wave_50_6e-05_{1_1,3_1,3_2,3_3}.csv` | 5 |
| D: two spines merging | `sample_shapes_merging/CytConc_0.0014_ns_2_spine_create_delay_25.0_spine_spacing_0.8{X.xml,Y.xml,sstart.csv}` | frozen data (see below) |
| E: wave speed W_s vs φ_tot | `sample_plot_wave_speed/{1000,3000,5000}.0_-100.0.csv` | 3 |
| F: energy vs concentration (simulation / E_min / W_s analysis) | `fig2_data/sim.csv`, `mu-4.5_probability_-100.0_<pe>_5.0nm.csv` (pe 2000–7000), `wave_sol/minData_-100.0.csv` | 4, 1, 2 |
| G, H: φ_tot and dome size heatmaps over (k_agg, conc.) | `fig2_data/sim.csv` | 4 |

Additional plots (probably for the reply to reviewers), also in `fig2_data/`:
* `python3 energy_compare.py`: error vs k_agg and base diameter vs concentration
  (reads `mu-4.5_probability_*`, `wave_sol/Ws_*.csv`, `*geom_param.csv`).
* `python3 spine_shapes.py`: spine shapes for k_agg −100 / −110 (reads `*geom_param.csv`).

## Regenerate the data

Steps 1–3 are plain Python (no MOOSE). Steps 4 and 5 need MOOSE.

1. **Energy landscapes and geometry tables** (also used by Fig 1 and Supp Fig 1):
   ```bash
   cd Fig2 && ./run_paper_grid.sh
   ```
   This runs `prob_comp.py --k_agg1 K --phi_entire P` (k̂ = 120, → `mu-4.5_probability_K_P_5.0nm.csv`)
   for K ∈ {−70, −80, −100, −110} and P ∈ {1000 … 8000}, then
   `python3 ../Fig1/compute_geom.py --k_agg1 K --phi_entire P` (→ `P_Kgeom_param.csv`) for
   K ∈ {−100, −110}. Copy the k_agg = −100 geometry tables to `../Fig1/` (see Fig1/README.md).

2. **Wave-pinning solution energies** (panel F, Supp Fig 1 A):
   ```bash
   cd Fig2/wave_sol && rm -f Ws_*.csv && ./run_paper_grid.sh
   ```
   This runs `PHI_ENTIRE=P python3 wave_sol.py --kagg K --mu -4.5`, which appends one row to
   `Ws_P.csv`, for P ∈ {2000 … 8000} and K ∈ {−60 … −110}, then `get_min_phitot.py`
   (→ `minData_-100.0.csv`).

3. **Wave-speed curves** (panel E): `cd Fig2/sample_plot_wave_speed && ./run_paper_grid.sh`
   (→ `<P>_-100.0.csv` for P = 1000, 3000, 5000).

4. **Single-spine MOOSE simulations** (panels F–H). 20 µm dendrite, 500 s each (`tag.py`):
   ```bash
   cd Fig2/stability_comparison_L20
   ./run_paper_grid.sh sim        # 56 runs: k_agg {-50,-55,-60,-65,-70,-80,-100} x phi_entire {1000 ... 8000}
   ./run_paper_grid.sh analyse    # heatmap_sim.py --kagg K for every K -> sim.csv
   cp sim.csv ../fig2_data/sim.csv
   ```
   `makeNewSpine.py` runs the simulation. It uses `chemModel.py` (reaction–diffusion model),
   `totalEnergy.py`/`dendShape.py` (membrane energy and shape), `tag.py` (command-line parameters
   and run settings), `writeXML.py`, `Gauss_stim.py` and `magicD.py`. `heatmap_sim.py` reads the
   `*{phi,theta,sstart,hmean,rp,mConc,cConc}.csv` output of each run at t = 299 s.

5. **Panels A, B**: `abstract_plots_fig2/pattern_maker.py` (MOOSE/rdesigneur), e.g.
   ```bash
   python3 pattern_maker.py --s 50 --model wave --position 60e-6 --numStim 3 --vary_stim 1 --time 1000
   python3 pattern_maker.py --s 50 --model Turing --position 60e-6 --numStim 1 --vary_stim 1 --time 5000
   ```
   The current script appends `_<time>` to the output name; the stored `wave_*.csv` files have no
   such suffix (they were renamed, or made with an earlier version of the script).

**Frozen data:** `sample_shapes_merging/` holds one example run of two merging spines. It was made
with the Fig 3 merging simulation code (`makeNewSpine.py --ns 2 --cyt_conc 0.0014
--dummy_spine_spacing 0.8 --spine_create_delay 25.0`), but no run script with these exact values
survives.
