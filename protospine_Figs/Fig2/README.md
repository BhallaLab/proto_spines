# Figure 2: wave pinning vs energy minimisation (second-order model)

Port of `Fig2` on `origin/main`. Panels D–H are recomputed with the
second-order model in `protospine_2nd_order`. Panels A and B are plotted from
stored data, and C is a schematic. MOOSE is not needed.

## Run

```bash
python3 make_fig2_data.py            # all data -> data/
python3 plot_fig2.py                 # -> Fig2.png, panelF_energies.csv, df_heatmap.csv
```

Options:

* `make_fig2_data.py`:
  * `--jobs N`: number of processes (default: all cores).
  * `--only landscape|sims|merge`: run only one kind of job.
  * `--quick`: a coarse landscape, and a 5 ms time step in the simulations,
    written to `data_quick/`.
  * `--force`: recompute files that already exist. Without it, existing
    files are skipped, so an interrupted run can be restarted.
* `plot_fig2.py`:
  * `--data DIR`: read the data from another folder.
  * `--show`: show the figure as well as saving it.

**Run time.** There are 63 jobs:

* one landscape job: the sharp branch at about 500 values of φ_tot, about
  8 min;
* one merge run (panel D), 600 s simulated, about 2 min;
* 61 single-spine simulations, 300 s each: about 65 s on an idle core for a
  spine that grows, a few seconds where no spine forms.

That is about 1 CPU-hour in all: about 10 min on 16 or more real cores, or
15–20 min on an 8-core laptop. The `--quick` run took about 6 min on the
laptop.

## Panels and data

| Panel | Content | Source |
|---|---|---|
| A, B | Turing vs wave-pinning patterns | `stored/`: output of the paper's `pattern_maker.py` (MOOSE, generic reaction–diffusion systems); not recomputed |
| C | Schematic | left empty; added when the figure was assembled |
| D | Two spines merging. Top: the last shape update with two domes, with the saddle between them. Bottom: the merged dome right after the merge, then every 10 s until φ_tot changes by less than 0.5% in 10 s (about 275 s). Drawn with the midpoint of the two domes at x = 10 µm | `data/merge_*.csv` |
| E | Wave speed W_s against φ_tot at 0.1, 0.3, 0.5 µM. The zero crossing (the stable dome) is marked | `data/wavespeed_*.csv` |
| F | Energy of the steady state against concentration: a simulation started from a pre-formed dome (t = 299 s), the landscape minimum (E_min), and W_s = 0 | `data/simpre_*.csv`, `data/landscape_*.csv`, `data/wavespeed_*.csv` |
| G, H | φ_tot and dome size (2 R_d sin θ) at t = 299 s of a spine started from a critical nucleus, over k_agg × concentration. White: no spine formed | `data/sim_*.csv` |

The settings are at the top of `make_fig2_data.py`:

| | Paper | Here |
|---|---|---|
| k̂ | 120 | 40 (`KHAT`), as in Fig 1 |
| k_agg for D, E, F | −100 | −40 (`SELECT_KAGG`), Fig 1's selected point |
| Concentrations, E | 1000, 3000, 5000 dimers (0.11, 0.32, 0.53 µM) | 0.1, 0.3, 0.5 µM |
| Concentrations, F | 2000 … 7000 dimers (0.21 … 0.74 µM) | 0.2, 0.3, 0.4, 0.5, 0.7 µM |
| Simulations, G, H | k_agg −50 … −100 × 1000 … 8000 dimers, at k̂ 120 | k_agg −20 … −80 × 0.1 … 0.8 µM |
| Panel D | 1.4 µM, spacing 0.8 µm, second spine after 25 s; first-submission model | 0.8 µM, spacing 0.5 µm, second spine after 5 s, 600 s run (`MERGE`; the revised paper's Fig 3 merger). The domes merge at about 26 s |

## How spines start in the simulations

The second-order driver normally creates a spine as a critical nucleus,
ceil(N*) + 3 dimers taken from the nearby bulk (`../../protospine_2nd_order/NUCLEATION.md`).

* **Panels G, H use critical nuclei**, so they show where a spine can form.
  At weak aggregation or low concentration the nucleus is large (453 dimers
  at k̂ 40, k_agg −40, 0.3 µM, out of 2838 in the segment). Taking it from the
  nearby bulk depletes that region, the critical size rises above the
  nucleus, and the existence rule dissolves it. Those cells are white, even
  where the landscape has a sharp minimum: the dome is favoured but cannot be
  reached by nucleation.
* **Panel F uses a pre-formed dome** holding half of all the IRSp53, taken
  evenly from the whole bulk, as the paper did (`initial_phitot = 0.5 ×
  phi_entire`). The simulation then tests whether the dome settles at the
  energy minimum.
  * From 0.3 µM up, the simulation's energy matches E_min to within 1 kT.
  * At 0.2 µM the dome shrinks to a flat patch and is dissolved. The landscape
    minimum there is a flat patch of about 240 dimers, only 14 kT deep, below
    the critical size of the edge-energy rule. So there is no simulation point
    at 0.2 µM.
  * Pre-formed domes are `SpineSeed(n=...)` / `run_one(seed_n=...)` in the
    driver.

## What changed from the paper code

| Paper code | Here |
|---|---|
| `sample_plot_wave_speed/wave_sol.py`, `wave_sol/wave_sol.py`, `get_min_phitot.py` | the landscape job of `make_fig2_data.py` (`wave_speed()`) |
| `prob_comp.py` (k̂ 120 landscapes) | `../landscape.py`, sharp branch only |
| `stability_comparison_L20/makeNewSpine.py` (MOOSE) + `heatmap_sim.py` | the simulation jobs: `protospine_2nd_order` `Dendrite`, numpy backend |
| `sample_shapes_merging/` (stored run of the Fig 3 code) | the merge job |
| `fig2_data/fig2.py` | `plot_fig2.py` (same layout, no seaborn) |

1. **Wave speed.** The paper's expression is kept:
   W_s = coeff · (K_f n_under − K_b N) / (V_under N_A), with the same geometric
   coefficient. Only the binding rate changes: K_f = K_b (v_mem / V_under)
   exp(−μ_modifier / kT), the rate of the second-order model. Then W_s = 0
   exactly where dG/dN = 0, so in panel F the W_s analysis coincides with
   E_min (to within 0.4 kT in the quick run). In the paper the two used
   different rate laws and differed.
2. **Energy.** All energies, including that of the simulated state, are the
   closed-system free energy G(N) of `../landscape.py`, in kT.
3. **Simulations.** They run for 300 s, and the state at 299 s is used, as in
   the paper (whose runs lasted 500 s).
4. **Panels A, B** are unchanged. They come from generic Turing and
   wave-pinning models, not from the proto-spine model.
