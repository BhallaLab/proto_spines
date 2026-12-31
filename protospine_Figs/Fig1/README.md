# Figure 1: energy landscapes of a membrane dome

The free energy of one dome on a closed 20 µm dendrite segment, against the
number of IRSp53 dimers it holds, on its two shape branches: shallow
(φ < 0.1) and sharp (φ > 0.1). The energy is that of the second-order model
(`protospine_2nd_order.energy`), computed by `../landscape.py`. Panels A and B
are schematics: the script leaves them empty, and
`../merge_schematics.py` adds them (see below).

## What it shows

| Panel | Content |
|---|---|
| C | Energy against φ_tot on both branches at 0.2 µM, at three grid points (insets): one with only a shallow minimum (k̂ 70, k_agg −20), one with both (70, −40), one with only a sharp minimum (110, −80) |
| D, F | Phase diagrams over k_agg (−20 … −120) × k̂ (20 … 120) at 0.2 µM (D) and 0.8 µM (F): dark = only the sharp branch has a minimum, grey = both, yellow = only the shallow branch, white = neither |
| E | Both branches at the selected point (k̂ 80, k_agg −40), 0.8 µM |
| G, H | Energy terms at the shallow (G) and sharp (H) minimum against concentration (0.2–0.8 µM), at the selected point |
| I, J | Dome shapes at the minima at 0.2 µM (I) and 0.8 µM (J), at the selected point. The sharp minimum at 0.2 µM is a protrusion (905 dimers, θ 1.11) |

Parameters: k̂ 80 kT is the curvature-mismatch rigidity and μ0 −6.0 kcal/mol
the binding free energy used throughout (`../paramset.py`, which explains the
choice). The selected point (k̂ 80, k_agg −40) has both minima at 0.2 and
0.8 µM. Concentrations, grid and selected points are set at the top of
`make_fig1_data.py` (`CONC_*`, `KAGG`, `KHAT`, `SELECT`, `SELECT_I`).

## Build the figure from the stored data

```bash
python3 plot_fig1.py          # data/ -> Fig1.png, phase_0.20uM.csv, phase_0.80uM.csv
python3 ../merge_schematics.py Fig1   # Fig1.png + schematics A, B -> Fig1_merge.png
```

The schematics come from the first submission's Inkscape figure
(`old_model/Figures/Figure_1.svg`), rendered with Inkscape, so
`merge_schematics.py` needs `inkscape` on the path. They are drawn at 85% of
their original size to fit above panel C.

A few seconds; no MOOSE. `--show` also opens a window. `--energy cN` plots
the first submission's definition of the energy (partition term at the current
bulk concentration), for comparison.

## Regenerate the data

```bash
python3 make_fig1_data.py     # -> data/landscape_*.csv
```

100 jobs, one per (k_agg, k̂) grid point; each scans about 660 values of φ_tot
on both branches. About 10 CPU-hours: 5–11 min per job on an idle core,
1.5–2 h on an 8-core laptop, about 30 min on 32 cores. Options: `--jobs N`
(default all cores), `--only k_agg,khat` (one point), `--quick` (every 8th
φ_tot, into `data_quick/`, ~15 min on a laptop), `--force` (recompute existing
files; without it an interrupted run restarts where it stopped).

## Files

| File | What |
|---|---|
| `make_fig1_data.py` | Computes the landscapes. Writes `data/landscape_kagg<k_agg>_khat<k̂>_ntot<n_tot>.csv`: one row per φ_tot (`kind` = scan) with every energy term and the shape (r_m, θ, r_p, φ) on each branch, plus rows `min_low`, `min_high` with each branch's minimum refined in N. n_tot is the number of dimers in the segment (9460 per µM) |
| `plot_fig1.py` | Draws the figure; writes the phase tables `phase_<conc>uM.csv` |
| `dendShape.py` | Dome profile for panels I, J (from the first submission, unchanged) |
| `../landscape.py` | The energy landscape of one dome in a closed segment |
| `data/` | The stored landscapes (numbers rounded to 6 significant figures; full precision on Zenodo) |

## Differences from the first version

* **Energy.** The second-order model counts the energy per dimer and drops a
  double-counted N kT ln φ term; RT = kT at 300 K. See
  `../../protospine_2nd_order/README.md`.
* **Closed-system free energy.** The bulk is an ideal solution:
  G(N) = E_dome(N; c0) + kT [n_b ln(n_b/n_tot) + N], with n_b = n_tot − N, so
  dG/dN = 0 is the binding steady state of the dendrite model. The first
  version evaluated the partition term at the current bulk c(N), which adds
  a spurious N kT/(n_tot − N) to dG/dN (kept in the `*_cN` columns).
* **Shapes.** Deterministic multi-start L-BFGS-B in (ln φ, θ, r_p), continued
  along N, instead of 50–100 random trust-constr starts. Energies are the
  lowest minimum found, so no smoothing is needed.
* **Branch minima** are refined in N instead of taken from a 25-point grid. A
  branch exists at N only if it has an interior minimum in φ; a sharp-branch
  minimum within the last grid interval before n_tot counts as a minimum.
* **Parameters.** The first version used k̂ 120, k_agg −100 and 0.11/0.53 µM.
  With the second-order energy that point has no shallow minimum at any
  concentration (the removed N kT ln φ favoured low φ), so the grid was
  extended to weaker aggregation and softer mismatch, and the concentrations
  raised to 0.2 and 0.8 µM.
* White (neither minimum) is drawn separately; the first version drew it
  as grey.
