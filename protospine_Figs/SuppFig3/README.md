# Supplementary Figure 3: signalling response to single pulses and bursts, against release height

This figure explores the chemistry of Fig 5 alone, with no domes and no 
membrane binding:
- the jardesigner/MOOSE cell of `../Fig5/fig5_model.py` (`JarRD`);
- the kinetic model `IRSp53_activation.g` (Fig 4) in every 0.2 µm voxel;
- a 10 µm dendrite.

Glutamate is released above the middle of the dendrite (x = 5 µm) at height y.
It reaches each compartment through the analytical 3-D diffusion kernel with
clearance (Eq. S36, glu_tau 10 ms). The chemical settings are those of the
Fig 5 production runs: Tiam kcat 50, IRSp53_inactive 2 µM.

## What it shows

| Panel | Content |
|---|---|
| A, B, C | Space–time maps of Ca, total active CaMKII, active Tiam (Tiam1), Rac-GTP and IRSp53_active, for a release at y = 0.25 µm (Fig 5's height). A: 60 single pulses at 1 Hz. B: 6 bursts of 10 pulses at 40 Hz, one burst per second. C: 15 bursts of 4 pulses at 100 Hz, 5 bursts per second (Fig 5's burst). Position x along the dendrite runs across, time up. The Ca maps show the largest value in each 0.1 s bin, up to 70 s (A) or 12 s (B, C); the other maps run to 180 s, as in the first version |
| D, E, F | Peak of the dendrite-mean Ca against release height y (0.1–7 µm), for the three patterns |
| G, H, I | Peak of the dendrite-mean IRSp53_active against y |

Input starts after 15 s of settling (times in the maps are from the first
pulse). Each run lasts 200 s. Peaks are taken after the input starts. Ca is
sampled every 1 ms; the other fields every 0.1 s.

## Information about the figure

Bursts drive the pathway far more strongly than the same number of single
pulses. At y = 0.25 µm, the peak dendrite-mean IRSp53_active is:
- 0.0068 µM for single pulses (60 pulses);
- 0.076 µM for 40 Hz bursts (60 pulses);
- 0.065 µM for 100 Hz bursts (60 pulses).

Resting IRSp53_active is 0.003 µM. The IRSp53_active peak comes 13–14 s
after the first burst, and 64 s after the first single pulse, at the end of
the train.

The IRSp53 response is local in height. It falls to half by y ≈ 0.5–0.75 µm
and to the resting level by y ≈ 2 µm. Ca falls off more slowly: the peak Ca
for bursts halves by y ≈ 2 µm.

## Build the figure (stored data)

```bash
cd protospine_Figs/SuppFig3
python3 make_suppfig3.py          # -> SuppFig3.png, peaks.csv; a few seconds
```

## Regenerate the data

```bash
python3 make_suppfig3.py --runs   # 3 patterns x 11 heights: 33 runs of 6-8 min, ~40 min on 14 cores
python3 make_suppfig3.py --maps   # only the three y = 0.25 um runs of A-C (~7 min)
python3 make_suppfig3.py --test   # one 20 s run into data_test/ (~35 s), for timing
```

You need MOOSE 4.0.0.dev20261008 with jardesigner. Each run uses its own
process: MOOSE cannot build the model twice in one process.

## Files

| File | What |
|---|---|
| `make_suppfig3.py` | Runs the simulations and draws the figure |
| `data/<pattern>_y<y>.npz` | One run (pattern single, b40 or b100; y in µm). Contents: `t`; `x` (µm); `<species>_mean`, the dendrite mean every 0.1 s (µM); `ca_mean_fine`, the Ca mean every 1 ms. The y = 0.25 runs also hold `<species>_map` (time × voxel, µM). Stored as float32 |
| `peaks.csv` | D–I as a table: peak Ca, peak IRSp53_active, and IRSp53_active at 200 s, for each pattern and height |

## Differences from the first version

- **Model.** The first version used its own copy of the MOOSE model (`makeNewSpine.py` with `acc49_IR_v4_high_RT.g`). Here the chemistry is that of Figs 4 and 5: the faster CaMKII decay, Tiam kcat 50, and glutamate clearance with τ 10 ms. Without clearance, glutamate spreads further (Fig 4 README).
- **Height dependence.** With clearance, the IRSp53 response is confined to releases within about 1 µm of the dendrite. In the first version it fell off only gradually over 7 µm.
- **Single pulses.** At 1 Hz they now drive IRSp53 about 10-fold less than bursts. In the first version the ratio was about 4-fold.
- **The CaMKII maps** show total active CaMKII (`tot_act_CaMKII`). The thr286 form alone falls during input, as Ca-CaM-bound forms take it up.
- **What is kept:** the three patterns, the heights, the 15 s settle and the 200 s runs.
