# Supplementary Figure 1: choice of mechanical parameters

```bash
cd SuppFig1_params
python3 supp_fig1.py              # shows the figure and saves SuppFig1_params.png
```

| Panel | What | Data read |
|---|---|---|
| A | Error (%) between the wave-pinning solution energy and the energy-landscape minimum, vs k_agg | `../Fig2/mu-4.5_probability_<kagg>_<pe>_5.0nm.csv` (kagg −70, −80, −100, −110; pe 3000–8000) and `../Fig2/wave_sol/Ws_<pe>.csv` |
| B, C | E_sharp vs φ_tot at φ_entire = 1000 for k_agg −80 (B) and −100 (C), with E_shallow insets | `mu-4.5_probability_-80.0_1000.0_5.0nm.csv`, `mu-4.5_probability_-100.0_1000.0_5.0nm.csv` (this folder) |

The script reads files from `../Fig2`, so keep the two folders next to each other.

## Regenerate the data (no MOOSE)

* Panels B, C, from this folder (each run takes 1–2 h and uses all cores):
  ```bash
  python3 prob_comp.py --k_agg1 -80.0  --phi_entire 1000.0
  python3 prob_comp.py --k_agg1 -100.0 --phi_entire 1000.0
  ```
* Panel A: see [../Fig2/README.md](../Fig2/README.md), steps 1 and 2.
