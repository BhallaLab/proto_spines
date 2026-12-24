# Supplementary movies

All four movies are made from stored data, without simulation: movie 1 from
the Fig 1 landscapes, movies 2–4 from runs of Fig 5 (`data/`, written by
`../Fig5/store_fig5_data.py`). Each script writes an MP4 (H.264) and a GIF
here. Needs ffmpeg, numpy, pandas and matplotlib; MOOSE is not needed.

```bash
python3 make_movie1.py        # -> Supp_mov_1.mp4, .gif   (~5 s)
python3 make_movie23.py 2     # -> Supp_mov_2.mp4, .gif   (~25 s)
python3 make_movie23.py 3     # -> Supp_mov_3.mp4, .gif   (~25 s)
python3 make_movie4.py        # -> Supp_mov_4.mp4, .gif   (~1 min)
```

## Movie 1: a dome grows along the energy landscape (Fig 1)

At Fig 1's selected point (k_agg −40, k̂ 80 kT, μ0 −6.0 kcal/mol, 0.2 µM on
20 µm). Left: the shallow branch, from 1 dimer to its end. Right: the sharp
branch, from 1 dimer to 1.2 × its minimum (904 dimers, θ 1.11). Each frame
shows the shape at that number of dimers (true scale, and a copy with the
height stretched), the branch energy with the current point marked, and the
bulk IRSp53 left. The shorter branch holds its last frame. 2400 × 800, 10 fps.

Reads `../Fig1/data/`. Options: `--kagg`, `--khat`, `--conc` (another point
of the Fig 1 grid), `--frames`.

## Movies 2 and 3: the outcomes of Fig 5A

Each shows two runs of the Fig 5A pair screen (pairA4), one above the other.
Spine 1 is a preformed 1000-dimer dome with no input; site 2 gets 8 bursts,
then an infusion of 150 active IRSp53 and a 15-dimer nucleus 5 s after its
first burst (background Kb 0.005 /s; see `../Fig5/make_pairA_screen.py`).

| Movie | Run | What happens | Fig 5A outcome at 85 s |
|---|---|---|---|
| 2 | 0.4 µm, bursts 0.2 s apart | spine 2 is absorbed by spine 1 at 59 s; the merged dome lasts to 100 s | merged |
| 2 | 0.4 µm, bursts 1 s apart | spine 2 fades at 72 s; spine 1 lasts to 97 s | spine 1 only |
| 3 | 0.6 µm, bursts 1 s apart | spine 1 ages out at 82 s; spine 2 lasts to 135 s | spine 2 only |
| 3 | 2 µm, bursts 0.2 s apart | both alive at 85 s; spine 1 ends at 89 s, spine 2 at 126 s | both |

Every run ends with no spine by 150 s, so the movies also show the "none"
outcome. At 0.4 µm spine 2 never forms a real dome (at most ~300 dimers and
22 nm high); the dimer count of each spine is shown.

For each run: top, the domes as spherical caps (base radius r_m sin θ, the
saddle left out), coloured by their aged (GDP) fraction, the dimer count of
each spine, and the outcome so far in the Fig 5A colours; bottom, Ca and free
active IRSp53 along the dendrite, with a tick for every burst since the last
frame. 18–150 s in 0.5 s frames, 10 fps; 1600 × 1200.

Reads `data/pairA4/` (the four runs). `--folder runs/pairA4` reads a full
screen folder instead.

## Movie 4: spines under correlated and uncorrelated input (Fig 5 B–I)

One prod1 run: Tiam kcat 50 /s, correlated zone, seed 5 (the run of Fig 5E).
Top: every dome on the 50 µm dendrite as a spherical cap, coloured by its
aged fraction, over the correlated zone (C, 20–30 µm) and the two control
stretches (NC, 5–14 and 36–45 µm). Bottom: Ca and free active IRSp53 along
the dendrite, with a tick for every burst since the last frame (blue in the
zone, orange elsewhere). 0–900 s; the time step per frame grows (0.5 s to
60 s, 1 s to 200 s, then 3 s). 1600 × 800, 10 fps.

Reads `data/prod1/`. `--folder ../Fig5/runs/prod1` with `--kcat`,
`--pattern corr|pois` and `--seed` makes the movie of another run of a full
prod1 folder.

## Data

| Folder | What | Written by |
|---|---|---|
| `data/pairA4/` | The four runs of movies 2 and 3: dome shape tables, events, pulses, Ca and active IRSp53 every 0.5 s (`slim/`), and `pair_lifetimes.csv` | `../Fig5/store_fig5_data.py` |
| `data/prod1/` | The run of movie 4: its dome trajectories (`traj.csv.gz`), pulses, and Ca and active IRSp53 every 0.5 s (float32) | `../Fig5/store_fig5_data.py` |

## Differences from the first submission

Movie 1 follows the second-order landscape at the new parameters (Fig 1).
Movies 2 and 3 used to show two simultaneously stimulated sites (0.5 vs 2 µm
at 5 Hz; 2 µm at 1 Hz vs 16 µm at 0.25 Hz); they now show the four outcomes
of the new Fig 5A. Movie 4 shows a run of the new Fig 5 model.
