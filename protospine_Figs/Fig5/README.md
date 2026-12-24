# Figure 5: proto-spines on a dendrite driven by synaptic input

`fig5_model.py` couples three models in MOOSE: the electrical cell
(jardesigner, `cell_model.json`: a 50 µm × 1 µm dendrite with glutamate and
NMDA receptors), the signalling chemistry of Fig 4 (`IRSp53_activation.g`)
in every 0.2 µm voxel, and the proto-spine membrane mechanics of
`protospine_2nd_order` (domes nucleate, grow, merge, compete through the
shared bulk of active IRSp53, age and are lost). Glutamate released 0.25 µm
above the dendrite reaches it with the analytical 3-D diffusion profile of
Fig 4.

## What it shows

| Panel | Content |
|---|---|
| A | Two spines (screen pairA4). Spine 1 is a preformed 1000-dimer dome with no input; site 2, at a given spacing, gets 8 bursts at a given inter-burst interval, then a small infusion of active IRSp53 and a 15-dimer nucleus. Outcome 60 s after site 2's input starts (85 s): spine 1 only, spine 2 only, both, or merged, over spacing (0.4–4 µm) × interval (0.2–4 s). Left: the outcome key |
| B | Lifetime of domes with Poisson input everywhere, inside the zone (C, 20–30 µm) vs outside (NC, 5–14 and 36–45 µm), Tiam kcat 50 /s: no difference (control) |
| C | Intervals between successive burst onsets inside the correlated zone (C) and outside (NC): the input statistics |
| D–F | Kymographs of one run with a correlated zone at Tiam kcat 20, 50 and 200 /s, 200–500 s: dome size (dimers) along the dendrite |
| G–I | Dome lifetime, density and area, C vs NC, over kcat. At kcat 50: lifetime 106 vs 97 s, density 0.74 vs 0.48 /µm, area 0.161 vs 0.081 µm² |

Panels B–I come from the production screen prod1: Tiam kcat 20, 50 and
200 /s; a correlated zone (each synapse joins each shared event with
probability 0.7, jitter 100 ms) or Poisson input everywhere (control); 20
seeds each; 900 s per run. Statistics use domes that lived ≥ 5 s; lifetimes,
domes born after 200 s (the warm-up of active IRSp53) and at least 150 s
before the end. Tests: Mann-Whitney per dome (lifetime, area), Wilcoxon
signed-rank over seeds (density).

Dome records are stitched before the statistics. The driver re-identifies
domes from the bound-membrane profile at each shape update, and when a
stochastic nucleus appears next to an old dome, the old dome can be folded
into the nucleus's new uid: the new record starts with the old dome's dimers
and age and dies soon after, so one dome is counted as two, the second
short-lived. A record born with more than 100 dimers within 0.5 s and 0.6 µm
of a dome that was just absorbed is joined to it (`stitch` in
`plot_kymo_digest.py`). In prod1 this joins 3383 of 40070 records; without
it, 8% of the domes in the lifetime panels live under 30 s (a bulge near
zero), with it 3%.

`make_fig5.py` also writes the D–F kymographs as separate 2:1 images
(`Fig5_kymo_kcat<k>.png`, 200 s to the end of the run, with the zone's input
events and the birth and end of each dome marked). `make_fig5A.py` draws
panel A on its own, with the spine 2 lifetimes.

## The model

Membrane energy as Figs 1–3: k̂ 80 kT, k_agg −60, μ0 −6.0 kcal/mol
(`../paramset.py`). The differences from Figs 3 and 4:

| | Figs 3 / 4 | Fig 5 |
|---|---|---|
| Active IRSp53 | Fig 3: a fixed bulk, 0.1–1 µM | made by the chemistry from 2 µM inactive IRSp53: glutamate → NMDA Ca → CaMKII → Tiam1 → Rac-GTP, which binds IRSp53; ~0.02–0.06 µM active |
| Nucleation | Fig 3: placed seeds, edge 5.75 kT | stochastic along the dendrite (rate from the nucleation barrier), edge 2 kT |
| Membrane (un)binding rate | Fig 3: 40 /s | 0.4 /s (equilibria unchanged) |
| Dome turnover | none | ageing domes (below) |
| Dendrite | Fig 3: 20 µm, 20 nm voxels, numpy backend; Fig 4: one voxel | 50 µm, 0.2 µm voxels, MOOSE, with the electrical cell |
| Input | Fig 4: one release site | bursts of 4 pulses at 100 Hz (8000 glutamate molecules each) at 0.05 bursts/s per µm of dendrite |

**Ageing domes.** Each dome ages through Rac-GTP hydrolysis:

1. bound Rac-GTP·IRSp53 (the dome's GTP core) becomes Rac-GDP·IRSp53 at
   `--khydro` (0.04 /s); the GDP form stays in the dome and counts toward its
   shape, an ageing rim;
2. the rim is released slowly (`--krel`, 0.01 /s) to inactive IRSp53 + Rac-GDP;
3. recruitment needs Rac-GTP: each dome's binding rate is multiplied by
   (1 − f)^`gate_h` (2), f its GDP fraction;
4. a dome whose GTP core falls below max(10 dimers, the critical nucleus N*)
   is dissolved: the core goes back to active IRSp53, the rim to inactive
   IRSp53 + Rac-GDP.

**The kinetic model** `IRSp53_activation.g` is Fig 4's (see
`../Fig4/README.md`): the first submission's `acc49_IR_v4_high_RT.g` with its
run-time settings written in, faster CaMKII inactivation (PP1
dephosphorylation and CaM off-rates ×5; active CaMKII decays with τ ~15 s),
and active and inactive IRSp53 named `IRSp53_active` / `IRSp53_inactive`.

**Numerics.** 0.2 µm voxels and 1 ms steps: 1 ms against 0.1 ms differs by
< 0.1%, 0.2 µm against 0.1 µm by 1.8% in dome size. Panel A runs at 0.1 µm,
with the two sites on the voxel grid. A 900 s production run takes
3.4–4.2 h on one core and about 420 MB of memory.

**MOOSE version.** Use MOOSE 4.0.0.dev20261008 with jardesigner. Under MOOSE
5.0.0 the functions the driver adds crash the solver build (Stoich), and
reading the SBML version of the model drops its three sum functions.

## Build the figure from the stored data

```bash
python3 make_fig5.py         # data/prod1, data/pairA4 -> Fig5.png, Fig5_kymo_kcat*.png
python3 make_fig5A.py        # optional: panel A alone with lifetimes -> Fig5A.png
```

About a minute; MOOSE is not needed to plot. The figure built from the stored
data is identical to one built from the full run folders
(`python3 make_fig5.py runs/prod1 --pair runs/pairA4`).

## Regenerate the data

The two screens run on a server, one run per core:

```bash
python3 make_screen.py --name prod1          # 120 jobs -> runs/prod1/jobs.txt
python3 make_pairA_screen.py --name pairA4   # 182 jobs -> runs/pairA4/jobs.txt
nohup ./run_screen.sh prod1 128 > runs/prod1/nohup.out 2>&1 &
#   tcsh:  nohup ./run_screen.sh prod1 128 >& runs/prod1/nohup.out &
# when it ends (runs/prod1/screen.out: "all jobs finished"), the same for pairA4
./finish_screen.sh prod1                     # summary.csv, domes.csv.gz, traj.csv.gz, ...
./finish_screen.sh pairA4                    # pairA_summary.csv
python3 store_fig5_data.py                   # -> data/ and ../Movies/data/
```

Measured on the lab server (128 cores): prod1 is one wave of 120 runs of
3.4–4.2 h each, so about 4.2 h; pairA4 is 182 runs of 45–57 min, two waves,
about 2 h. `tail -f runs/<screen>/consolidated.log` shows every run's state
every 5 s of simulated time. A run stops early (a `# stopped` line in its log)
if it has more than 150 domes or reaches its wall-time limit.

A quick check of an installation: `python3 run_fig5.py --runtime 30 --out
runs/test` (about 6 min; see `runs/test/*.log`).

## Files

| File | What |
|---|---|
| `fig5_model.py` | The model: JarRD (MOOSE backend of the driver), glutamate input, stimulus patterns, ageing domes, heartbeat |
| `cell_model.json`, `IRSp53_activation.g` | The jardesigner cell and the kinetic model |
| `run_fig5.py` | One run. Writes `<tag>.log` (a line per simulated second), `<tag>events.csv` (nucleations, losses, merges), `<tag>pulses.csv` (every glutamate pulse), the dome shape tables (`shapeTimes`, `phitot`, `theta`, `height`, `rp`, `locations`, `uid`, `gdpfrac`) and `<tag>_fields.npz` (active IRSp53, Ca, bound forms along the dendrite every 0.5 s) |
| `make_screen.py` | Job list of the production screen prod1 (B–I) |
| `make_pairA_screen.py` | Job list of the pair screen pairA4 (A); documents the protocol |
| `run_screen.sh` | Runs a job list N at a time, with `consolidate_logs.py` merging the run logs |
| `finish_screen.sh` | Summarises a finished screen: `summarise_screen.py` and `digest_runs.py` (prod1: one row per run, one per dome, dome trajectories every 1 s), or `summarise_pairA.py` (pairA4) |
| `store_fig5_data.py` | Copies what the figure and movies 2–4 read into `data/` and `../Movies/data/` |
| `make_fig5.py`, `make_fig5A.py`, `plot_kymo_digest.py` | The figure, panel A alone, the kymographs |
| `data/prod1/` | Per-run summary, per-dome table (`domes.csv.gz`, `dome_area.csv.gz`), dome trajectories of the three kymograph runs, and the pulses of the panel C and kymograph runs |
| `data/pairA4/` | `params.csv` and `pair_lifetimes.csv`: when each spine of each pair run ended, and how |

The full output of both screens (about 400 MB) is on Zenodo.

## Differences from the first submission

* The first submission ran Fig 5 with the first-order spine driver
  (`makeNewSpine.py`), in which domes did not age. Here the second-order
  driver nucleates domes stochastically along the whole dendrite, and domes
  age and are lost, so dome lifetime and density are read from long (900 s)
  runs.
* Input: correlated-with-jitter input in a 10 µm zone (20–30 µm) and
  independent Poisson input at the same rate per µm elsewhere, instead of
  correlated and uncorrelated bursts cut to equal numbers.
* Panel A: a preformed spine without input and an input-driven second
  spine, over spacing × inter-burst interval.
* Kinetic model: faster CaMKII inactivation (see `../Fig4/README.md`); Tiam
  kcat 20–200 /s.
