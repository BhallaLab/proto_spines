# Supplementary Figure 1: choice of the mechanical parameters

Second-order model (`protospine_2nd_order`), 20 µm closed dendrite, k̂ 80 kT,
μ0 −6.0 kcal/mol (`../paramset.py`). MOOSE is not needed.

## What it shows

| Panel | Content |
|---|---|
| A | Error between the simulated steady state and the landscape minimum, against k_agg (−20 … −80). For each k_agg and each concentration (0.2, 0.3, 0.4, 0.5, 0.7 µM, as Fig 2 F), a single-dome simulation started from a preformed dome holding half of all the IRSp53 is read at 299 s and compared with the minimum E_min of the sharp branch of the landscape: error = 100/n Σ\|E_sim − E_min\|/\|E_min\| over the n concentrations where both exist |
| B, C | Free energy G against the number of bound dimers φ_tot on the sharp branch at 0.2 µM, for k_agg −40 (Figs 1–3; B) and −60 (Fig 5; C). Inset: the shallow branch |

## Details from the figure legend

**A.** The simulations settle at the landscape minimum for every k_agg: the
error is under 0.6% throughout, smallest at k_agg −40 (0.03%) and growing
with stronger aggregation (0.16% at −60, 0.51% at −80). At k_agg −20 there is
no sharp minimum at these concentrations and the preformed dome dissolves; at
−30 there is one only at 0.5 and 0.7 µM (2/5).

**B, C.** At 0.2 µM the sharp minimum lies at 904 dimers, −165 kT (k_agg −40),
and at 1801 dimers, −3951 kT (k_agg −60). The shallow branch has a minimum at
about 6 dimers, within 0.1 kT of zero (+0.05 and −0.06 kT): a flat patch
gains nothing over the bulk.

## Build the figure (stored data)

```bash
cd protospine_Figs/SuppFig1
python3 make_suppfig1.py          # -> SuppFig1.png, panelA_errors.csv; a few seconds
```

B and C read Fig 1's stored landscapes (`../Fig1/data/landscape_kagg{-40,-60}.0_khat80.0_ntot1892.0.csv`).

## Regenerate the data

```bash
python3 make_suppfig1.py --runs   # A: 7 landscapes and 35 simulations, ~10 min on 14 cores
```

The simulations take 1.5–4 min each; 2 CPU-hours in all.
The functions are those of Fig 2 (`../Fig2/make_fig2_data.py`: `run_sim`, and
the landscape job, here at each k_agg); the stored data were rounded to 6
significant figures with `../round_data.py`.

## Files

| File | What |
|---|---|
| `make_suppfig1.py` | Runs A's landscapes and simulations, draws the figure |
| `data/landscape_kagg<k>_khat80.0_ntot<n>.csv` | Sharp-branch landscape at each k_agg and concentration (n = dimers in the segment; columns as Fig 1's); the row `kind = min_high` is E_min |
| `data/simpre_kagg<k>_khat80.0_conc<c>.csv` | The preformed-dome simulations: shape and energy at every shape update |
| `panelA_errors.csv` | A as a table: E_sim, E_min, N at each, and the error, per k_agg and concentration |

## Differences from the first version

The first version's panel A compared the wave-pinning solution (W_s = 0)
with the landscape minimum, at k_agg −70 … −110 (k̂ 120, μ0 −4.5 kcal/mol):
the error was 1% at −100 and −110 and 21–50% at −80 and −70, which picked
k_agg −100. In the second-order model W_s = 0 exactly where dG/dN = 0 (Fig 2
README), so that comparison is zero by construction; A instead compares the
simulated steady state with the landscape minimum. B and C were at k_agg −80
and −100 with 1000 dimers in the segment; here they are at the values the
figures use, at 0.2 µM.
