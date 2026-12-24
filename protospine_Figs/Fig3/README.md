# Figure 3: spine formation, competition and merging

Simulations of seeded spines on a 20 µm dendrite with a fixed bulk of active
IRSp53 (`protospine_2nd_order` `Dendrite`, numpy backend), and the analytical
minimum-energy arrangements of 1, 2 and 4 domes (`../landscape.py`). MOOSE is
not needed.

## What it shows

| Panel | Content |
|---|---|
| A | Final number of spines from 4 seeds 2 s apart, over seed spacing (0.1–2.0 µm) × concentration (0.1–1.0 µM), at the end of the run (187 s). All 4 survive above a diagonal from 2 µm at 0.2–0.3 µM to 0.7 µm at 1 µM, 2 below it |
| B | Minimum-energy shapes of 4, 2 and 1 domes on the 20 µm dendrite, overlaid, with their total energies. At 0.4 µM two domes have the lowest energy |
| C | Bound IRSp53 along the dendrite against time (white: none): two seeds 25 s apart at 0.4 µM, 1.0 µm apart, both survive. Dome shapes when the second seed is created and 25 s later |
| D | The same at 0.3 µm: the second seed fails |
| E | Two spines that merge (0.8 µM, 0.5 µm, 5 s): shapes just before and 5 s after |
| F | How a dome is lost: two preformed domes 1 µm apart at 0.6 µM (k_agg −30) settle; at 150 s half of the bulk IRSp53 is removed, as halving IRSp53 activation would. Both shrink to ~500 dimers, one is lost at ~270 s and the other regrows. Shapes every 50 s and just before the loss |
| G | One of two spines competed out: at 0.1 µM, 0.75 µm apart, the first spine (~300 dimers) is lost at ~176 s to the second, seeded 25 s later, which grows to ~840 dimers (122 nm). Shapes every 50 s and just before the loss |
| H | Cytosolic IRSp53 against distance from a single spine at 50 s, at 0.4, 0.6 and 0.8 µM |
| I | The smallest spacing (of 0.2–1.5 µm) at which both of 2 seeds survive, over concentration (0.2–1.0 µM) × delay between the seeds (0.2–50 s) |

Parameters: k̂ 80 kT, μ0 −6.0 kcal/mol (`../paramset.py`), k_agg −60 for
every panel but F. A seed is a critical nucleus, ceil(N*) + 3 dimers taken
from the nearby bulk, so a seed can fail and the outcome of competition
depends on the nucleation barrier. Figs 1 and 2 use k_agg −40; Fig 3 needs
stronger aggregation because at −40 the critical nucleus below ~0.6 µM is so
large that taking it depletes the bulk nearby and the seed dissolves. With
these parameters most domes above ~1100 dimers reach the θ 1.5 bound
(200–340 nm tall). All settings are at the top of `make_fig3_data.py`.

Panel F needs weaker aggregation: two domes sharing the bulk both settle at
their preferred size and stop drawing IRSp53, so a neighbour cannot starve a
dome; a dome is lost only when the supply falls. At k_agg −60 the domes hold
96–99% of the IRSp53, so halving the bulk removes almost nothing; at −30 they
hold about half.

## Build the figure from the stored data

```bash
python3 plot_fig3.py          # data/ -> Fig3.png, panelA_counts.csv, panelI_min_spacing.csv
```

A few seconds; no MOOSE. `--show` also opens a window.

## Regenerate the data

```bash
python3 make_fig3_data.py --jobs 120     # -> data/
```

445 jobs, about 30 CPU-hours: 200 four-seed runs of 187 s (~7 min each;
panel A, three quarters of the total), 240 two-seed runs of 61–161 s (2–3 min
each; C, D, E, I), the F and G runs (2–3 min each), 3 single-spine runs (H)
and one analytical job (~5 min; B). About 20–25 min with `--jobs 120` on the
server; 2–4 h on an 8-core laptop. Options: `--jobs N`,
`--only count|pair|compete|predome|single|analytic`, `--quick` (5 ms time step,
coarse landscape, into `data_quick/`), `--force`.

## Files

| File | What |
|---|---|
| `make_fig3_data.py` | The runs and the analytical job |
| `plot_fig3.py` | Draws the figure; writes `panelA_counts.csv` and `panelI_min_spacing.csv` |
| `data/sim_ns<n>_conc<c>_delay<d>_spacing<s>.csv` | Every shape update, one row per spine: location, φ_tot, φ, θ, mean curvature, r_p, saddle start, height |
| `data/kymo_*.npz` | Bound IRSp53 (membrane plus GDP form) per 20 nm voxel, every 0.05 s, within 1.5 µm of the centre (C–G) |
| `data/profile_ns1_conc<c>.csv` | Cytosolic IRSp53 along the dendrite at 50 s (H) |
| `data/analytic_*.csv` | Landscapes and minima of 1, 2 and 4 domes (B) |

The stored numbers are rounded to 6 significant figures (kymographs float32);
full precision is on Zenodo.

## Differences from the first submission

* **Seeds.** The first submission seeded each spine as a flat patch of one
  dimer, which grew because its model had no nucleation barrier. Here a seed
  is a critical nucleus of the second-order model.
* **Energies** (B) are the closed-system free energy G(N) of `../landscape.py`
  (see `../Fig1/README.md`), in kT.
* **Merging.** The driver keeps the bound dimers of both domes when they merge.
* **Simulations** use the second-order driver instead of the MOOSE
  `makeNewSpine.py`. Panel A is read at the end of a 187 s run (the first
  submission read its runs at about 122 s).
* **Panel G.** The first submission showed a second spine lost before it
  formed a dome; with these parameters no setting tried gives that, so G
  shows a first spine competed out by a later one.
* **Parameters.** k̂ 80 and k_agg −60 instead of 120 and −100.
