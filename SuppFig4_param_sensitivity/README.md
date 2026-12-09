# Supplementary Figure 4: sensitivity to Tiam, Rac and dimer concentrations

```bash
cd SuppFig4_param_sensitivity
python3 scan_heatmap.py           # -> size_heatmap_by_dimer.png
```

Without the raw simulation output (as in the repository), the script plots the stored `data.csv`.
This holds one row per (Tiam, Rac, dimer) with spine size, area and height at t = 120 s, and the
peak active Rac and Tiam.

## Regenerate the data (MOOSE)

```bash
./run_paper_grid.sh sim       # 64 runs: Tiam, Rac, dimer each in {0.5, 1, 2, 4} uM; kcat 50; 6 bursts at 0.5 Hz
./run_paper_grid.sh analyse   # scan_heatmap.py recomputes data.csv from the runs and plots
```

The analysis reads `*{hmean,theta,rp}.csv` and `*{Rac,Tiam}.xml` of every run (~1.7 GB).
(Working folder: `chemistry/param_scan_2`. The earlier `chemistry/param_scan` used a lower
IRSp53 concentration and is superseded.)
