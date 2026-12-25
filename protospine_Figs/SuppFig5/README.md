# Supplementary Figure 5: Fig 5 A with 3 to 8 bursts

This figure explores what happens to spine competition when the second spine
on a dendrite is given different numbers of burst inputs. It uses
Fig 5's model and pair protocol (`../Fig5`). Screen suppS5
(`../Fig5/make_pairA_screen.py`) for 3–7 bursts; the 8-burst panels are Fig 5
A's own runs (`../Fig5/data/pairA4`).

## What it shows

Spine 1 is a preformed 1000-dimer dome with no input. Site 2, at a given
spacing (0.4–4 µm), gets bursts of 4 pulses at 100 Hz at a given interval
(0.2–4 s) from 25 s, an infusion of active IRSp53 and a 15-dimer nucleus at
30 s; background Kb 0.005 /s; 150 s per run.

| Panel | Content |
|---|---|
| A | Outcome 60 s after site 2's input starts (85 s), for 3–8 bursts. Left: the outcome key |
| B | Spine 2 lifetime from its nucleation (s), same runs |

## Text for the legend

Outcomes at 85 s (of 182 runs per burst count):

| Bursts | Spine 1 only | Spine 2 only | Both | Merged | None |
|---|---|---|---|---|---|
| 3 | 89 | 69 | 1 | 0 | 23 |
| 4 | 71 | 108 | 3 | 0 | 0 |
| 5 | 42 | 130 | 10 | 0 | 0 |
| 6 | 25 | 138 | 19 | 0 | 0 |
| 7 | 15 | 116 | 50 | 1 | 0 |
| 8 | 11 | 87 | 82 | 2 | 0 |

Spine 2 forms at every burst count, since the infusion and the nucleus at
site 2 do not depend on it; more bursts make it last longer (B) and let
spine 1 survive beside it at more spacings and intervals (A, "both"). The
"none" cells (3 bursts, 1.2–1.4 µm) are domes that both aged out between 74
and 85 s, just before the read-out.

## Build the figure (stored data)

```bash
cd protospine_Figs/SuppFig5
python3 make_suppfig5.py          # -> SuppFig5.png, ~5 s
```

## Regenerate the data

```bash
cd ../Fig5
python3 make_pairA_screen.py --name suppS5
./run_screen.sh suppS5 104        # 910 runs of 150 s; ~8 h on 104 cores
cd ../SuppFig5
python3 make_suppfig5.py --runs ../Fig5/runs/suppS5   # -> data/suppS5
```

## Files

| File | What |
|---|---|
| `make_suppfig5.py` | Stores the run table, draws the figure (cartoons and heatmap style from `../Fig5/make_fig5A.py`) |
| `data/suppS5/params.csv` | One row per run: tag, spacing, number of bursts, burst rate, and the other screen settings |
| `data/suppS5/pair_lifetimes.csv` | One row per run: spine 2's birth, the end of the run, and when and how each spine ended |

## Differences from the first version

The first version's Supp Fig 5 showed outcome maps only, for 3–8 bursts,
on a coarser grid (spacing 0.25–8 µm, interval 0.2–2 s), with the earlier
model: spine 2 survived only with 6 or more bursts at short intervals. Here
the protocol is Fig 5 A's, and panel B adds spine 2's lifetime.
