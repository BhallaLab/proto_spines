# Figure 1, panels C–J: energy landscapes of a membrane bump (second-order model)

Port of `Fig1` on `origin/main`. It uses the energy of `protospine_2nd_order`.
Panels A and B are schematics and are left empty, as before. MOOSE is not
needed.

## Run

```bash
python3 make_fig1_data.py            # all data -> data/   (about 6 CPU-hours; see below)
python3 plot_fig1.py                 # -> Fig1.png, phase_ntot1000.csv, phase_ntot5000.csv
```

Options:

* `make_fig1_data.py`:
  * `--jobs N`: number of processes (default: all cores).
  * `--only -100,120`: compute one (k_agg, k̂) point.
  * `--quick`: every 8th φ_tot, written to `data_quick/`, for a smoke test.
  * `--force`: recompute files that already exist. Without it, existing
    files are skipped, so an interrupted run can be restarted.
* `plot_fig1.py`:
  * `--data DIR`: read the data from another folder.
  * `--energy cN`: plot the paper's definition of the energy, for comparison.
  * `--show`: show the figure as well as saving it.

**Run time.** There are 100 jobs, one per (k_agg, k̂). Each scans about 660
φ_tot values at 0.48 s per value on an idle core, i.e. 5–11 min per job and
about 9–10 CPU-hours in all. The selected-point job, (40, −40), is the longest: it also writes
the four n_tot used in G and H. Refining the minima takes seconds.

Measured with `--quick` (1/8 of the φ_tot points) on this laptop (Ryzen 7
6800HS, 8 cores / 16 threads): 8.5 min for the original 64 jobs, about 14.5 min
for all 100. Under full load each
job runs about 3× slower than on an idle core. Expect:

* about 1.5–2 h for the full run on this laptop;
* about 25–30 min on a server with 32 real cores (less with more). The (40, −40)
  job, about 11 min on an idle core, sets the lower limit.

## Panels and data

All the data files are `data/landscape_kagg<k_agg>_khat<k̂>_ntot<n_tot>.csv`.
n_tot is the number of dimers in the 20 µm segment (`phi_entire` in the paper
code); there are 9460 dimers per µM.

The concentrations and the selected point are set at the top of
`make_fig1_data.py` (`CONC_CD`, `CONC_EF`, `CONC_GH`, `SELECT`). They were
shifted from the paper's values so that the second-order model shows the same
set of configurations:

| | Paper | Here |
|---|---|---|
| Panels C, D, I | 0.11 µM (1000 dimers) | 0.2 µM (1892) |
| Panels E, F, J | 0.53 µM (5000 dimers) | 0.8 µM (7568) |
| Panels G, H | 0.42–0.85 µM | 0.2, 0.35, 0.5, 0.65, 0.8 µM |
| Grid (k_agg × k̂) | −40 … −120 × 40 … 120 (8 × 8) | −20 … −120 × 20 … 120 (10 × 10) |
| Selected (k̂, k_agg), panels E, G, H, J | (120, −100) | (40, −40); `--select k_agg,khat` |
| Selected (k̂, k_agg), panel I | (120, −100) | (40, −50); `--select-i k_agg,khat` |
| Panel C insets | (40, −100), (70, −80), (80, −40) | (30, −20) yellow, (30, −40) grey, (70, −80) dark; `--insets` |

Why these choices:

* **Grid.** The shallow-only (yellow) region lies at weak aggregation and soft
  mismatch, below the paper's grid.
* **(40, −40) for E, G, H, J.** Both minima exist at every concentration from
  0.2 to 0.8 µM, so it is grey in F and G has a shallow minimum at all five
  concentrations. J shows a 220 nm sharp dome.
* **(40, −50) for I.** At (40, −40) and 0.2 µM the high-φ minimum is a dense
  flat patch (θ at its 0.01 bound, 0.5 nm tall), not a protrusion. This is
  true of every grey cell with k_agg ≥ −40 at 0.2 µM. A real sharp dome next
  to the shallow one needs k_agg ≤ −50: (40, −50) gives a 41 nm dome and a
  1 nm shallow one, with 1434 and 6 dimers.

At (120, −100) the second-order model has no shallow minimum at any of these
concentrations.

| Panel | Content |
|---|---|
| C (insets) | Energy against φ_tot on both branches at 0.2 µM, at the three inset points |
| D, F | Phase diagrams over the 10 × 10 grid at 0.2 µM (D) and 0.8 µM (F) |
| E | Both branches at (40, −40), 0.8 µM |
| G, H | Energy terms at the shallow (G) and sharp (H) minimum against concentration |
| I, J | Dome shapes at the minima, 0.2 µM (I) and 0.8 µM (J) |

Phase colours follow the paper's legend: dark = only the high-φ branch has a
minimum, grey = both, yellow = only the low-φ branch. White = neither (no
protrusion forms); the paper code drew this the same as grey. A sharp-branch
minimum lying within the last grid interval before n_tot counts as a minimum.
There the dome takes up nearly all the IRSp53 and G rises steeply as the bulk
empties, so only the test at the left end applies.

The phase tables are written to `phase_<conc>uM.csv`.

## What changed from the paper code

| Paper code | Here |
|---|---|
| `change_k/prob_comp.py`, `run_paper_grid.sh` | `make_fig1_data.py` + `../landscape.py` |
| `compute_geom.py`, run from `Fig2` | the same tables: one job per (k_agg, k̂) writes every n_tot |
| `plot_essentials.py`, `plot_heat_kagg_khat.py` | `plot_fig1.py` (same layout and selections) |
| `dendShape.py` | copied unchanged |
| `extract_Emin.py`, `kf_calc.py` | dropped: imported but not used by the figure; `kf_calc` is the first-order rate |
| `plot_shapes_patch.py`, `side_by_side.py` (movies) | not ported (not panels C–J) |

Physics and numerics:

1. **Energy.** The terms of `protospine_2nd_order.energy` are used: counting
   per dimer, no double-counted N kT ln φ, and RT = kT at 300 K.
2. **Closed-system free energy.** The paper code evaluated the partition term
   at the current bulk concentration c(N). That adds a spurious N kT/(n_tot − N)
   to dE/dN. Here the bulk is an ideal solution:
   G(N) = E_dome(N; c0) + kT [n_b ln(n_b/n_tot) + N], with n_b = n_tot − N.
   Then dG/dN = 0 is the binding steady state of the dendrite model.
   The paper's definition is kept in the `*_cN` columns (`--energy cN`).
3. **Shapes.** Deterministic multi-start L-BFGS-B in (ln φ, θ, r_p), continued
   along N. The paper code used 50–100 random trust-constr starts. The
   energies are the lowest minimum found, not the average over starts, so the
   smoothing in the plots is no longer needed.
4. **Branches.** These are defined as in the paper code: shallow if φ < 0.1,
   sharp if φ > 0.1. A branch exists at N only if it has an interior minimum
   in φ there.
5. **Branch minima.** Each minimum is refined in N (rows with `kind` =
   `min_low` / `min_high`), instead of being taken from a 25-point grid.

## Why the parameters were shifted: the shallow branch

At the paper's parameters (k̂ 120, k_agg −100), the second-order model has
**no shallow minimum**. The energy falls monotonically from φ ≈ 0.002 up to
the sharp branch. Its gradient at φ ≈ 0.009 for N = 50 is −1.4 kT per unit
ln φ, and there is a nearly flat shoulder of about 0.01 kT per dimer.

The first-order energy, run through the same code, does give the paper's
shallow minimum for N up to about 100–150 (φ ≈ 0.001–0.01, θ at its 0.01
bound). The difference is the removed N kT ln φ, which favoured low φ.

In the second-order model a shallow minimum survives only with a soft
mismatch (low k̂) or weak aggregation. Hence the shift to (40, −50), and to
higher concentrations, which deepen the sharp minimum.

The plotting script marks missing branches instead of failing.

**Smoke test** (`--quick`, 1/8 of the φ_tot points), at the settings above:

* All four phases appear in D and F. Yellow (shallow minimum only) is at
  k̂ 20–40, k_agg −20 … −30 (0.2 µM) and k̂ 30–60, k_agg −20 … −30 (0.8 µM).
  Grey (both) lies between yellow and dark. White (neither) is at weak
  aggregation and high k̂; it shrinks as the concentration rises.
* "High-φ minimum" (dark, grey) includes dense flat patches at weak
  aggregation, not only protrusions.
* Shallow minima hold 6–70 dimers.
* Run time: 64 jobs on the 8 × 8 grid took 8.5 min; the 36 new jobs took
  6 min.

## Why the parameters were shifted: the shallow branch

At the paper's parameters (k̂ 120, k_agg −100), the second-order model has
**no shallow minimum**. The energy falls monotonically from φ ≈ 0.002 up to
the sharp branch. Its gradient at φ ≈ 0.009 for N = 50 is −1.4 kT per unit
ln φ, and there is a nearly flat shoulder of about 0.01 kT per dimer.

The first-order energy, run through the same code, does give the paper's
shallow minimum for N up to about 100–150 (φ ≈ 0.001–0.01, θ at its 0.01
bound). The difference is the removed N kT ln φ, which favoured low φ.

In the second-order model a shallow minimum survives only with a soft
mismatch (low k̂) or weak aggregation. Hence the shift to (40, −50), and to
higher concentrations, which deepen the sharp minimum.

The plotting script marks missing branches instead of failing.

**Smoke test** (`--quick`, 1/8 of the φ_tot points), at the settings above:

* At 0.2 µM, both minima exist only at k̂ 40, k_agg −40 … −60. At 0.8 µM they
  also exist at k̂ 50–60, k_agg −40 … −60. There is no yellow region.
* The shallow domes are small: about 6 dimers at 0.2 µM, rising to 30 at
  0.5 µM (at (40, −50)). The sharp dome takes up most of the IRSp53.
