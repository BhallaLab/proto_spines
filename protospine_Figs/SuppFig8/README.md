# Supplementary Figure 8: Fig 5 with 40 Hz bursts

In the previous version we used (40Hz x 10 pulse) bursts for our Figure 5.
To make the comparison with commonly used LTP protocols more explicit, we
have redone Figure 5 with (100Hz x 4 pulse) bursts. This supplementary figure
provides the original 40 Hz burst pattern, which also serves to show that the 
outcome is mostly independent of the details of the burst stimulus. We reuse
Fig 5's model (`../Fig5`), with every burst 10 pulses at 40 Hz (25 ms apart)
instead of 4 pulses at 100 Hz. Screens suppS8A (`../Fig5/make_pairA_screen.py`)
and suppS8 (`../Fig5/make_screen.py`). The figure is drawn by
`../Fig5/make_fig5.py`; panels as in Fig 5.

## What it shows

| Panel | Content |
|---|---|
| A | Pair protocol of Fig 5 A with 3 bursts at site 2 (30 pulses, about Fig 5 A's 8 × 4 = 32), outcome at 85 s over spine spacing × inter-burst interval |
| B | Dome lifetime with Poisson input everywhere, inside vs outside the zone, kcat 50 /s (control) |
| C | Intervals between burst onsets inside (C) and outside (NC) the correlated zone |
| D–F | Kymographs of one run (seed 5) at Tiam kcat 20, 50, 200 /s, 200–500 s |
| G–I | Dome lifetime, density and area, C vs NC, over kcat |

Panels B–I: Tiam kcat 20, 50 and 200 /s; correlated zone or Poisson input;
20 seeds each; 900 s per run; statistics and dome selection as Fig 5. The
burst rate is Fig 5's (0.05 bursts/s per µm), so each synapse gets 2.5 times
Fig 5's pulses, as in the first version's S8.

## Figure details.

**A.** With about the same number of pulses as Fig 5 A (30 vs 32), as 3 bursts of
10 at 40 Hz, both spines survive in 135 of 182 runs (Fig 5 A: 82), spine 2
alone in 34 (87), and they merge in 13 (2), all at 0.4 µm
spacing; spine 1 never survives alone (Fig 5 A: 11).

**G–I.** Medians, C / NC (Fig 5's 100 Hz values in brackets):

| kcat (/s) | Lifetime (s) | Density (/µm) | Area (µm²) |
|---|---|---|---|
| 20 | 102 / 97 (84 / 51) | 0.79 / 0.53 (0.50 / 0.11) | 0.157 / 0.091 (0.061 / 0.019) |
| 50 | 101 / 103 (106 / 97) | 0.93 / 0.74 (0.74 / 0.48) | 0.198 / 0.136 (0.161 / 0.081) |
| 200 | 95 / 98 (102 / 102) | 1.05 / 0.97 (0.98 / 0.79) | 0.197 / 0.174 (0.206 / 0.143) |

The stronger bursts raise dome density and area everywhere, most outside the
zone at low kcat. Correlated input still gives more and larger domes at every
kcat (density p ≤ 10⁻⁴, area p < 10⁻⁵⁸), but no longer longer-lived ones.

## Build the figure (stored data)

```bash
cd protospine_Figs/SuppFig8
python3 make_suppfig8.py          # -> SuppFig8.png (and SuppFig8_kymo_kcat*.png), ~15 s
```

## Regenerate the data

```bash
cd ../Fig5
python3 make_pairA_screen.py --name suppS8A
python3 make_screen.py --name suppS8
./run_screen.sh suppS8 116        # 120 runs of 900 s; ~4.7 h each run
./run_screen.sh suppS8A 128       # 182 runs of 150 s, ~50 min each
cd ../SuppFig8
python3 make_suppfig8.py --runs ../Fig5/runs    # -> data/suppS8, data/suppS8A
```

`--runs` needs the full suppS8 folder (`traj.csv.gz` from `../Fig5/digest_runs.py`,
on Zenodo).

## Files

| File | What |
|---|---|
| `make_suppfig8.py` | Copies what `make_fig5.py` reads from the full runs into `data/`, then runs it |
| `data/suppS8/` | As `../Fig5/data/prod1`: per-run summary, per-dome tables (`domes.csv.gz`, `dome_area.csv.gz`), trajectories of the three kymograph runs, pulses of the panel C and kymograph runs |
| `data/suppS8A/` | As `../Fig5/data/pairA4`: `params.csv` and `pair_lifetimes.csv` |

## Differences from the first version

The first version's Supp Fig 8 ran the earlier model at 40 Hz, with the
same design: panel A with 3 bursts of 10 pulses, and B–I at the main
figure's burst rate. Here B–I repeat the full Fig 5 production screen
(prod1) at 40 Hz.
