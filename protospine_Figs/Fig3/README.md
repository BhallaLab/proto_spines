# Figure 3: spine formation, competition and merging (second-order model)

Port of `Fig3` on `origin/main`. Every panel is recomputed with the
second-order model in `protospine_2nd_order`, so MOOSE is not needed.

## Run

```bash
python3 make_fig3_data.py            # all data -> data/
python3 plot_fig3.py                 # -> Fig3.png, panelA_counts.csv, panelI_min_spacing.csv
```

Options:

* `make_fig3_data.py`:
  * `--jobs N`: number of processes (default: all cores).
  * `--only count|pair|compete|predome|single|analytic`: run only one kind of job
    (`compete` is the panel F run, `predome` the panel G run).
  * `--quick`: a 5 ms time step in the simulations (instead of 1 ms) and a
    coarse landscape, written to `data_quick/`.
  * `--force`: recompute files that already exist. Without it, existing
    files are skipped, so an interrupted run can be restarted.
* `plot_fig3.py`:
  * `--data DIR`: read the data from another folder.
  * `--show`: show the figure as well as saving it.

**Run time.** There are 445 jobs, about 30 CPU-hours in all (measured per
job on a loaded 8-core laptop; an idle core is about twice as fast):

* 200 runs with 4 seeds, 187 s simulated each, about 7 min each (panel A,
  three quarters of the total);
* 240 runs with 2 seeds, 61–161 s simulated each, about 2–3 min each
  (panels C, D, E, I);
* one run with 2 pre-formed domes, 400 s simulated, about 2 min (panel F);
* one run with 2 seeds, 231 s simulated, about 2–3 min (panel G);
* 3 runs with 1 seed, 61 s simulated each (panel H);
* one analytical job, about 5 min (panel B).

That is about 30–40 min with `--jobs 64` on a server, or about 20–25 min
with `--jobs 120`. The longest single job takes about 7 min. On an 8-core
laptop it would take 2–4 hours.

## Parameters

k̂ 40 and k_agg −60 for every panel (`KHAT`, `KAGG` in `make_fig3_data.py`).
The paper used k̂ 120 and k_agg −100.

Figs 1 and 2 use k_agg −40. Fig 3 needs stronger aggregation because its
spines start from seeds. A seed is a critical nucleus, ceil(N*) + 3 dimers
taken from the nearby bulk. At k_agg −40 the critical nucleus is so large
below about 0.6 µM that taking it depletes the bulk nearby, and the seed
dissolves (see `../Fig2/README.md`). Most of Fig 3 is at 0.1–0.4 µM.

At k_agg −60 seeds survive from 0.1 µM. At 0.4 µM with a 25 s delay, the
second of two seeds 0.3 µm apart is lost, while at 0.5 and 1.0 µm both
survive, as in the paper. At k_agg −50 one is lost even at 1.0 µm.

**Panel F uses k_agg −35 and pre-formed domes.** A dome has a preferred
size: an energy minimum. Two domes sharing the bulk both settle there, stop
drawing IRSp53, and coexist. So a neighbour cannot starve a dome. In about 50
two-seed probe runs at k_agg −50 to −60, every second spine that became a dome
survived or merged; only flat patches were lost. A dome is lost when the
IRSp53 supply falls. At k_agg −60, though, the domes hold 96–99% of the
IRSp53, so halving the bulk removes almost nothing. The bound fraction is
about 1 − (equilibrium bulk level / total), and the equilibrium bulk level is
set by k̂ and k_agg: about 0.01 µM at k_agg −60 but 0.31 µM at −35. At −35
and 0.6 µM two domes hold 49%, and halving the bulk leaves enough IRSp53 for
one dome but not two. Seeds do not nucleate reliably there, so the domes are
pre-formed (`seed_n`). Without the halving both domes stay at about 1400
dimers.

## Panels and data

| Panel | Content | Source |
|---|---|---|
| A | Final number of spines from 4 seeds 2 s apart, over seed spacing (0.1–2.0 µm) × concentration (0.1–1.0 µM), at the end of the run (187 s; the paper read its runs at about 122 s). Grey: not run | `data/sim_ns4_*.csv` |
| B | Minimum-energy shapes of 4, 2 and 1 spines on the 20 µm dendrite at 0.4 µM, overlaid; the legend gives the total energy of each arrangement | `data/analytic_minima.csv` |
| C | Bound IRSp53 along the dendrite against time (white: none), two seeds 25 s apart at 0.4 µM, 1.0 µm apart: both survive. Dome shapes when the second seed is created and 25 s later, on one height scale | `data/kymo_ns2_*.npz`, `data/sim_ns2_*.csv` |
| D | The same at 0.3 µm spacing: the second seed fails at once | as C |
| E | Two spines that merge (0.8 µM, 0.5 µm, 5 s): the shapes just before the merge and 5 s after it | as C |
| F | How a dome is lost: two pre-formed domes of 1400 dimers, 1 µm apart, at 0.6 µM and k_agg −35, settle at the two-dome equilibrium (each about 1400 dimers, θ 0.31; 49% of the IRSp53 bound). At 150 s half of the bulk IRSp53 is removed, as halving IRSp53 activation would; that is about a quarter of the total. Both domes shrink and flatten; at about 257 s the smaller reaches 760 dimers (θ 0.10), becomes a subcritical flat patch and is lost, and the other regrows to about 1300 dimers. Shapes every 50 s and just before the loss, each on its time line | `data/*_halve.*` |
| G | A second spine competed out before it forms a dome: 0.2 µM, 0.75 µm, second seed 15 s after the first, 231 s run. The second spine nucleates and grows to about 560 dimers but stays a flat patch (θ ≤ 0.03); at about 198 s the first spine's depletion of the bulk makes it subcritical and it is lost. Shapes every 50 s and just before the loss | `data/*_long.*` |
| H | Cytosolic IRSp53 against distance from a single spine at t = 50 s, at 0.4, 0.6 and 0.8 µM | `data/profile_ns1_*.csv` |
| I | The smallest spacing (of 0.2–1.5 µm) at which both of 2 seeds survive, over concentration (0.2–1.0 µM) × delay (0.2–50 s). White: no spacing tested gives two spines. Grey: not run | `data/sim_ns2_*.csv` |

The data files:

* `data/sim_ns<n>_conc<c>_delay<d>_spacing<s>.csv`: every shape update, one
  row per spine, with location, φ_tot, φ, θ, mean curvature, R_p, saddle
  start and height.
* `data/kymo_*.npz`: the bound IRSp53 (membrane plus GDP form) per 20 nm
  voxel, every 0.05 s, within 1.5 µm of the centre.
* `data/profile_ns1_conc<c>.csv`: the cytosolic concentration along the
  dendrite at 50 s.
* `data/analytic_N<n>_conc<c>.csv`: the full landscapes.

## What changed from the paper code

| Paper code | Here |
|---|---|
| `3_minutes/makeNewSpine.py`, `1_minute/makeNewSpine.py` (MOOSE) | the simulation jobs: `protospine_2nd_order` `Dendrite`, numpy backend |
| `1_minute/analytical_refined/prob_comp.py`, `NVsConc_energy.py` | the analytic job: `../landscape.py`, sharp branch, one spine per 20/N µm closed segment |
| `1_minute/fig3.py` (and its `xml_cache/`) | `plot_fig3.py` (same 3 × 3 layout, no seaborn) |

1. **Seeds.** The paper seeded each spine as a flat dummy patch holding one
   dimer, which grew because its model had no nucleation barrier. Here a seed
   is a critical nucleus of the second-order model, so a seed can fail, and
   the outcome of competition depends on the nucleation barrier.
2. **Energies (B, C)** are the closed-system free energy G(N) of
   `../landscape.py`, in kT. One spine always has a lower total energy than
   two or four, at every concentration where all three have minima.
3. **Merging.** The driver keeps the bound dimers of both domes when they
   merge (fixed after Fig 2; see `../Fig2/README.md`).
4. **Supplementary Figure 2** (`supp_merge_energy/`, energy of two merging
   spines) is not ported yet.

## Parameter set v2 (k-hat 80, mu0 -6.0 kcal/mol)

`make_fig3_data.py --v2` and `plot_fig3.py --v2` use `../paramset.py` v2 and
write `data_v2/`, `Fig3_v2.png` and `*_v2.csv`. 445 jobs, run on the server
(`--jobs 120`). Differences from v1:

* Domes curve within a few hundred dimers, and most domes above ~1100 dimers
  reach the theta 1.5 bound (200-340 nm tall, near-vertical walls).
* A: more seeds survive: all 4 above a diagonal from 2 um at 0.2-0.3 uM to
  0.7 um at 1 uM, and 2 below it (v1: mostly 2, with 3-4 only from 0.6 uM).
  B: at 0.4 uM two domes have the lowest energy (v1: one).
* F: k_agg -30 (v1 -35). At -35 the two domes (1780 dimers each) both survive
  the halving; at -30 (1210 each) they shrink together to ~500 dimers, one is
  lost at ~270 s and the other regrows (~530 dimers at 400 s). At -25 they are
  lost before the cut; keeping 25% of the bulk loses both.
* G: 0.1 uM, 0.75 um, delay 25 s (v1 0.2 uM, delay 15 s). No setting tried
  (0.1-0.2 uM, 0.4-1.0 um, 15-50 s) gives a second spine that stays flat and
  dissolves: once nucleated, a v2 patch curves and holds. G instead shows the
  reverse loss: the first spine (~300 dimers) is competed out at ~176 s by the
  second, which grows to ~840 dimers (122 nm).
