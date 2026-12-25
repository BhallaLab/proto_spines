# Figure 1: energy landscapes of a membrane bump

No MOOSE is needed anywhere in this figure.

## Make the figure (from the stored data)

```bash
cd Fig1
python3 plot_essentials.py        # shows the figure and saves Fig1.png
```

Panels A and B are left empty by the script (schematics).

| Panels | Data read | Made by |
|---|---|---|
| C (insets), D, F: phase diagrams over (k̂, k_agg) at φ_entire = 1000 and 5000 | `change_k/mu-4.5_probability_<kagg>_<phi_entire>_<khat>.csv` (128 files: kagg −40…−120 × khat 40…120 × φ_entire 1000, 5000) | `change_k/prob_comp.py` |
| E: energy vs φ_tot at k_agg −100, k̂ 120, φ_entire 5000 | `change_k/mu-4.5_probability_-100.0_5000.0_120.0.csv` | `change_k/prob_comp.py` |
| G, H: energy terms vs concentration | `<phi_entire>_-100.0geom_param.csv`, φ_entire 4000–8000 | `compute_geom.py` |
| I, J: bump shapes | `1000.0_-100.0geom_param.csv`, `5000.0_-100.0geom_param.csv` | `compute_geom.py` |

Code: `plot_essentials.py` imports `plot_heat_kagg_khat.py` (heatmaps D, F), `dendShape.py`
(shape of a bump), and `extract_Emin.py` + `kf_calc.py` (helpers).

## Regenerate the data

1. **Phase-diagram grid** (128 runs of 1–2 h each; every run uses all CPU cores):
   ```bash
   cd Fig1/change_k
   ./run_paper_grid.sh        # = python3 prob_comp.py --k_agg1 <kagg> --phi_entire <pe> --khat <khat>
   ```
   Pass numbers with a decimal point (`-100.0`): they are copied verbatim into the file names.
   The initial guesses are random (unseeded), so re-runs are close to the stored files but not
   bit-identical.
   Note: `prob_comp.py` currently samples φ_tot at 300 points (`np.linspace(1, phi_entire, 300)`).
   Most of the stored files were made with an earlier setting (500 points for φ_entire = 1000;
   100 points for φ_entire = 5000). Only `-100.0_5000.0_120.0` has 300 points. The phase
   diagrams depend only on which branch has the lower minimum, so this should not change them.

2. **Geometry tables** `<phi_entire>_-100.0geom_param.csv`: these are made in `../Fig2`
   (`Fig2/run_paper_grid.sh`, which runs `Fig2/prob_comp.py` and then `Fig1/compute_geom.py` there)
   and copied here:
   ```bash
   cp ../Fig2/{1000.0,4000.0,4500.0,5000.0,7000.0,8000.0}_-100.0geom_param.csv .
   ```
   The last two rows of each table are the low- and high-energy minima used in G–J.

## Animations (supplementary movies)

* `python3 plot_shapes_patch.py` → `High_5000.0_shape.mp4` (high-energy branch, φ_entire 5000,
  k_agg −100, k̂ 120). Needs `ffmpeg`.
* `Low_1200.0_shape.mp4` is stored as is. It was made with an earlier parameter set (k̂ 40,
  k_agg −60), because the low-energy branch exists only there, and it cannot be regenerated from
  this folder.
* `python3 side_by_side.py` puts the two movies side by side
  (`Low_1200.0_High_5000.0_side_by_side.mp4`). Needs `ffmpeg`/`ffprobe`.
