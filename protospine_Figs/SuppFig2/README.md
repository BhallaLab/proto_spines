# Supplementary Figure 2: free energy of merging domes

Second-order model (`protospine_2nd_order`), 20 µm closed dendrite, k̂ 80 kT,
μ0 −6.0 kcal/mol. MOOSE is not needed.

## What it shows

The closed-system free energy of a set of domes is the sum of each dome's
energy terms at the initial bulk concentration c0, plus one ideal-bulk term in
the total bound N: G = Σ E_dome + n_b ln(n_b/n_tot) + N, with n_b = n_tot − N
(the landscape's G of `../landscape.py`, summed over domes; the partition term
is linear in N, so one bulk term covers them all). At fixed N the bulk and
partition terms cancel: the energy change of a merger at fixed N depends only
on the dome shapes, not on the concentration.

| Panel | Content |
|---|---|
| A | ΔG of merging at fixed N: one dome of M dimers minus two of M/2, each at its lowest-energy shape, against the merged content M. Merging lowers G below ~2700 dimers and raises it above: crossover 2674 dimers (k_agg −40, θ ≤ 1.5), 3013 (k_agg −40, θ ≤ 2.2), 2615 (k_agg −60, θ ≤ 1.5). Inset: the best 3409-dimer dome under each θ limit. Points: the mergers of B and C at their own sizes |
| B | Small domes merge (0.8 µM, k_agg −40; seeds 0.3 µm apart, placed together) |
| C | A late merger (Fig 3's 4-seed run at 1.0 µM, k_agg −60, seeds 0.3 µm and 2 s apart, run to 600 s): two large domes merge at 148.55 s, when G is within 5% of its value at 600 s |
| D | Mergers in Fig 5 (prod1, kcat 50, correlated input; the 20 runs of panel H), by merged content |

B, C: the energy of each dome (its own terms) up to the merger (dotted
line), and the total G, from runs with shape updates every 0.01 s in a
window around the merger (0.2 s elsewhere). Inset: G over the first 400 s.

## Panel information from the figure legend

**B.** 410 + 403 dimers (θ 0.50, 0.49) merge into one dome of 821 dimers
(θ 1.01). G drops 133 kT; the fixed-N ΔG is −118 kT (the rest is binding in
the same update).

**C.** 4529 + 3410 dimers (θ 1.50, 1.50, at the limit) merge into one dome
of 7940 dimers (θ 1.50). G rises 798 kT; the fixed-N ΔG is +800 kT.

**D.** The Fig 5 driver logs no merges; a dome that vanishes into a
neighbour's bound region ("absorbed") is one. All 1431 mergers pair a dome
with a fresh nucleus (smaller partner 8–21 dimers, 5–95%): either the nucleus
is absorbed into the dome (438), or the dome is folded into the newborn
nucleus's record (993; the cases `make_fig5.py` stitches). Merged content
16–1650 dimers (median 608). The fixed-N ΔG at Fig 5's k_agg −60 runs from
−167 to −3 kT (median −8): every merger is downhill. Two equal domes stop
gaining by merging at ~2615 dimers (k_agg −60). Seven cases with a partner of
under 5 dimers (a nucleus re-identified, not a merger) are left out.

**Why the sign changes.** Energy per bound dimer is lowest at an intermediate
dome size. Small domes gain by pooling their dimers. For large domes, the
merged dome's wider cap is further from the protein's preferred curvature,
and the extra mismatch outweighs the saddle and dome bending saved (for Fig
2 D's merger of 1633 + 1777 dimers, not shown: rm 0.25 µm against
0.17–0.18 µm; mismatch +1032 kT, saddle −645 kT, dome −175 kT; net +131 kT).
Merging in the model is a rule (domes whose footprints overlap are combined,
and the merged dome takes its best shape at once), not a step down the energy
gradient, so C merges although it costs energy.

**The θ limit.** The shape search caps θ (`landscape.THETA_BOUNDS`, 1.5).
The best shapes of large domes sit on the cap at every value tried (1.5, π/2,
1.7, 1.9, 2.2): there is no free minimum. Past θ ≈ π/2 the dome overhangs
(inset of A) and the saddle formulas no longer describe a real shape; with θ
up to 3.1 the energy runs off to about −10⁹ kT. The cap moves the crossover
in A but not the sign of a large merger's cost (Fig 2 D's: +80 to +131 kT
over the caps tried).

**D's table.** For each absorbed dome, the neighbour that took it is the
nearest dome alive at that time (within 1 µm). Its size is its birth size if
it was born within 0.5 s (a fresh nucleus), less the absorbed dome's dimers
when its record was born already holding them; otherwise its last trajectory
sample (every 1 s).

## Build the figure (stored data)

```bash
cd protospine_Figs/SuppFig2
python3 make_suppfig2.py          # -> SuppFig2.png, ~10 s
```

## Regenerate the data

```bash
python3 make_suppfig2.py --runs                       # B, C: two 600 s runs, ~3 min on 2 cores
python3 make_suppfig2.py --energies                   # E(N) tables for A and the ΔG values, ~40 s
python3 make_suppfig2.py --fig5 ../Fig5/runs/prod1    # D's merger table, from the full prod1 screen
```

## Files

| File | What |
|---|---|
| `make_suppfig2.py` | Runs B and C, computes the E(N) tables and D's merger table, draws the figure |
| `data/merge_B.csv`, `merge_C.csv` | The runs of B and C: the shape of every dome at every update (time, uid, n_spines, location, phitot, phi, theta, hmean, rp, sstart, height) |
| `data/E_best.csv` | Lowest dome energy (kT, without the bulk term) against N: k_agg, θ limit, N, both branches and their minimum |
| `data/fig5_mergers_kcat50.csv` | D: one row per merger (run_id, time, position, N of the absorbed dome, N of the neighbour that took it, whether that was a newborn nucleus, merged content M) |

## Differences from the first version

The first version's Supp Fig 2 used a different energy model (k_agg −100,
k̂ 120 kT, μ0 −4.5 kcal/mol) and one merger of two converged spines (0.8 µM,
0.66 µm, 0.2 s apart), where the merge lowered the energy by 1.2%. Here the
sign depends on dome size (A): small domes, and every merger in the Fig 5
runs, go downhill; large-dome mergers (C) go uphill.
