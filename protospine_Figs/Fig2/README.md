# Figure 2: wave pinning vs energy minimisation

Panels D–H compare the energy landscape of one dome (`../landscape.py`) with
reaction–diffusion simulations of the second-order model
(`protospine_2nd_order` `Dendrite`, numpy backend) on a 20 µm dendrite.
Panels A and B are drawn from stored output of the first version (generic
Turing and wave-pinning systems, not the proto-spine model); C is a schematic,
added by `../merge_schematics.py`. MOOSE is not needed.

## What it shows

| Panel | Content |
|---|---|
| A, B | Turing vs wave-pinning patterns (`stored/`) |
| C | Schematic (empty in Fig2.png; added in Fig2_merge.png) |
| D | Two spines merging (0.8 µM, 0.5 µm apart, second seed 5 s after the first). Top: the last update with two domes (35.15 s), with the saddle between them. Bottom: the merged dome after the merge, then every 10 s until φ_tot changes by less than 0.5% in 10 s. Drawn with the midpoint of the two domes at x = 10 µm |
| E | Wave speed W_s against φ_tot at 0.1, 0.3 and 0.5 µM; the zero crossing (the stable dome) is marked |
| F | Energy of the steady state against concentration (0.2–0.7 µM): a simulation started from a preformed dome (state at 299 s), the landscape minimum E_min, and W_s = 0. They agree to within 2 kT |
| G, H | φ_tot (G) and dome size 2 R_d sin θ (H) at 299 s of a spine started from a critical nucleus, over k_agg (−20 … −80) × concentration (0.1–0.8 µM). White: no spine formed |

Parameters: k̂ 80 kT, μ0 −6.0 kcal/mol (`../paramset.py`); k_agg −40 for
D, E and F (Fig 1's selected point). All settings are at the top of
`make_fig2_data.py`.

How spines start:

* **G, H** start from a critical nucleus (ceil(N*) + 3 dimers taken from the
  nearby bulk), so they show where a spine can form. Where the nucleus is large
  (weak aggregation, low concentration), taking it depletes the bulk nearby,
  the critical size rises above the nucleus and it dissolves: those cells are
  white even where the landscape has a sharp minimum.
* **F** starts from a preformed dome holding half of all the IRSp53, taken
  evenly from the bulk, as in the first version, and tests whether the
  dome settles at the energy minimum.

## Build the figure from the stored data

```bash
python3 plot_fig2.py          # data/, stored/ -> Fig2.png, panelF_energies.csv, df_heatmap.csv
python3 ../merge_schematics.py Fig2   # Fig2.png + schematic C -> Fig2_merge.png
```

The schematic comes from the first submission's Inkscape figure
(`old_model/Figures/Figure_2.svg`), rendered with Inkscape, so
`merge_schematics.py` needs `inkscape` on the path.

A few seconds; no MOOSE. `--show` also opens a window.

## Regenerate the data

```bash
python3 make_fig2_data.py     # -> data/
```

63 jobs, about 1 CPU-hour: one landscape (sharp branch at ~500 values of
φ_tot, ~8 min), one 600 s merge run (~2 min) and 61 single-spine runs of
300 s (~1 min each where a spine grows). About 10 min on 16 cores, 15–20 min
on an 8-core laptop. Options: `--jobs N`, `--only landscape|sims|merge`,
`--quick` (coarse landscape, 5 ms time step, into `data_quick/`), `--force`.

## Files

| File | What |
|---|---|
| `make_fig2_data.py` | Landscape, wave speed and simulations. Writes `data/landscape_*.csv` (energy minima), `data/wavespeed_*.csv` (W_s against φ_tot), `data/sim_*.csv` and `data/simpre_*.csv` (each shape update of the G/H and F runs), `data/merge_*.csv` (panel D) |
| `plot_fig2.py` | Draws the figure; writes `panelF_energies.csv` and `df_heatmap.csv` (panels F, G, H as tables) |
| `stored/` | Panels A, B: output of the first version's `pattern_maker.py` (MOOSE) |
| `data/` | The stored data (numbers rounded to 6 significant figures; full precision on Zenodo) |

## Differences from the first version

* **Wave speed.** The expression is kept, W_s = coeff · (K_f n_under −
  K_b N) / (V_under N_A), with the same geometric coefficient; only the
  binding rate is that of the second-order model, K_f = K_b (v_mem / V_under)
  exp(−μ_modifier / kT). Then W_s = 0 exactly where dG/dN = 0, so in F the
  wave-speed analysis coincides with E_min. In the first version the two
  used different rate laws and differed.
* **Energies** are the closed-system free energy G(N) of `../landscape.py`
  (see `../Fig1/README.md`), in kT, for the simulated states too.
* **Simulations** use the second-order driver instead of the MOOSE
  `makeNewSpine.py`; they run 300 s and use the state at 299 s. The first
  version used 500 s runs.
* **Parameters.** k̂ 80 and k_agg −40 instead of 120 and −100 (see Fig 1);
  concentrations in µM instead of dimer counts; panel D at 0.8 µM, 0.5 µm,
  5 s (the merger of Fig 3) instead of 1.4 µM, 0.8 µm, 25 s.
