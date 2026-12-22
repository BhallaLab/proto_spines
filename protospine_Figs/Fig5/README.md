# Fig 5: proto-spines on a dendrite driven by synaptic input (work in progress)

`fig5_model.py` couples three parts in MOOSE: the electrical cell
(jardesigner, `cell_model.json`), the signalling model of Fig 4
(`IRSp53_activation.g`; `acc49_IR_v4_high_RT.g` before 20 Dec 2026) and the proto-spine membrane mechanics of
`protospine_2nd_order`. See its docstring.

| File | Purpose |
|---|---|
| `fig5_model.py` | backend (JarRD), glutamate input, stimulus patterns, heartbeat |
| `cell_model.json` | jardesigner cell and chemistry |
| `run_fig5.py` | one run; writes `<tag>.log` with a line per simulated second |
| `make_screen.py` | writes `runs/<name>/jobs.txt` for a parameter screen |
| `run_screen.sh` | runs a job list N at a time, with the consolidated log |
| `consolidate_logs.py` | merges the run logs, one line per run every 5 s simulated |
| `summarise_screen.py` | one row per run, ranked against the target |

## How the model differs from Figs 1-4 (as of screen6, 15 Dec 2026)

The membrane energy is that of Fig 3 (k-hat 40 kT, k_agg -60, mu0 -4.5
kcal/mol, the v2 parameters; Figs 1-2 use k_agg -40). All Fig 5 changes are
in `fig5_model.py` (Dendrite5, JarRD) and the run options; the shared
`protospine_2nd_order` driver is unchanged.

Against Fig 3 (same driver, no chemistry):

| | Fig 3 | Fig 5 |
|---|---|---|
| Active IRSp53 | fixed bulk, 0.1-1 uM, all active from t = 0 | made by the chemistry: glutamate -> NMDA Ca -> CaMKII -> Tiam -> Rac_GTP, which binds IRSp53_dimer into the active complex (`cytosol`); 2 uM dimer in all, active bulk ~0.02-0.06 uM |
| Its diffusion / lifetime | 0.4 um^2/s, never inactivates | 0.41 um^2/s (Fig 4 molecular-weight rule, 60 kDa), inactivates at 4 /s |
| Nucleation | placed seeds only, edge 5.75 kT | stochastic along the dendrite, edge 3.5 kT, plus 2 seeds |
| Membrane (un)binding rate Kb | 40 /s | 400 /s (equilibria unchanged; nucleation 10x faster) |
| Dome turnover | none: a dome is a permanent sink | ageing domes (below) |
| Dendrite, voxels | 20 um, 20 nm, numpy backend | 50 um, 200 nm (see Numerics), MOOSE, with the electrical cell |

Ageing domes (new; see the section at the end):
1. hydrolysis: bound Rac_GTP.IRSp53 -> Rac_GDP.IRSp53 at khydro; the GDP form
   stays in the dome and counts toward its shape (an ageing rim)
2. slow release of the rim (krel) to IRSp53_dimer + Rac_GDP
3. GTP-gated recruitment: binding rate x (1 - GDP fraction)^gate_h
4. death of any dome, flat or curved, whose GTP core < max(core_n, N*(c_far));
   in Fig 3 only flat patches are tested against N*. Core -> active bulk,
   rim -> IRSp53_dimer + Rac_GDP (Rac conserved)

Against Fig 4 (same kinetic model `acc49_IR_v4_high_RT.g` and RATES overrides, no domes):

| | Fig 4 | Fig 5 |
|---|---|---|
| CaMKII decay (1/e, Fig 4 CaMKII train) | 96 s (.g file) | 80, 40 or 20 s by `--camk-tau` (PP1 Vmax and CaM off-rate x1.25/1.15, x2.5/2, x5/3.5); script-level for now, to go into the .g file and so into Fig 4 too |
| Coupling to the membrane | none | the driver's pools and reactions are added: binding draws on the active complex, so domes deplete the bulk; turnover returns Rac to Rac_GDP (a dead-end pool until 14 Dec 2026) |
| IRSp53_dimer | ~1.3 uM (6000 in one 10 um voxel) | 2 uM |
| Tiam kcat | 50 /s (.g file) | 100 /s |
| Initial active complex | 0.1 uM | 0.05 uM |
| Stimulus | single release site 0.5 um up; 1 pulse of 8000 (Ca panel) or 32000 at 0.5 Hz (CaMKII, Rac) | bursts of 4 pulses at 100 Hz, 8000 molecules, 0.25 um up, over 10-40 um, correlated in 25-35 um, 0.5 bursts/s on average; optionally switching on/off per 5 um stretch (`--mod-T`) |
| Geometry | one voxel (panels C-F) | 50 um, 250 voxels |

Consequences: Fig 4 needs re-running once the CaMKII rates are in the .g
file (at the 40 s setting peak tot_act_CaMKII in its CaMKII run is ~65% of
the present value, at 80 s ~92%; panel D's fit will change). Fig 3 runs
without ageing: on its 60-180 s timescale domes at khydro 0.1 would age and
die, so either it is re-run with the ageing rules or the text notes that
ageing matters on the timescale of activity-driven turnover.

## Numerics

200 nm voxels and 1 ms steps: 1 ms against 0.1 ms differs by < 0.1%;
200 nm against 50-100 nm by 1.8% in dome size (100 nm is converged). One
200 s run takes 35-45 min on one core and about 420 MB of memory.

## Running a screen on a server

Requirements: Python 3 with numpy, scipy, pandas; a MOOSE build with
jardesigner (developed with MOOSE 4.0.0.dev20261008, with `moose` and
`jardesigner` importable); GNU xargs.

Copy, from the repository root (`proto_spines/`):

    tar czf fig5_screen.tgz \
        protospine_2nd_order/*.py \
        protospine_Figs/Fig4/make_fig4_data.py \
        protospine_Figs/Fig4/*.json \
        protospine_Figs/Fig5/*.py protospine_Figs/Fig5/*.sh \
        protospine_Figs/Fig5/cell_model.json protospine_Figs/Fig5/IRSp53_activation.g \
        protospine_Figs/Fig5/runs/screen2/jobs.txt \
        protospine_Figs/Fig5/runs/screen2/params.csv

On the server:

    mkdir proto_spines && cd proto_spines && tar xzf ../fig5_screen.tgz
    cd protospine_Figs/Fig5
    python3 run_fig5.py --runtime 30 --out runs/servertest    # ~6 min; check runs/servertest/*.log
    nohup ./run_screen.sh screen2 120 > screen2.nohup 2>&1 &

Monitor with `tail -f runs/screen2/consolidated.log`; `runs/screen2/screen.out`
records each job's exit. When the screen ends, run
`python3 summarise_screen.py runs/screen2`, which also writes
`runs/screen2/summary.csv`. Bring back `runs/screen2/` (about 3 MB per run).

For a later screen, copy only what changed. For screen3 (14 Dec 2026):

    tar czf fig5_screen3.tgz \
        protospine_Figs/Fig5/fig5_model.py protospine_Figs/Fig5/run_fig5.py \
        protospine_Figs/Fig5/summarise_screen.py \
        protospine_Figs/Fig5/make_screen.py \
        protospine_Figs/Fig5/runs/screen3/jobs.txt \
        protospine_Figs/Fig5/runs/screen3/params.csv

and on the server, from the folder that holds `protospine_Figs/`:
`tar xzf fig5_screen3.tgz`, then `cd protospine_Figs/Fig5` and
`nohup ./run_screen.sh screen3 120 > screen3.nohup 2>&1 &`.

For screen4 (14 Dec 2026) the same files plus README.md:

    tar czf fig5_screen4.tgz \
        protospine_Figs/Fig5/fig5_model.py protospine_Figs/Fig5/run_fig5.py \
        protospine_Figs/Fig5/summarise_screen.py protospine_Figs/Fig5/make_screen.py \
        protospine_Figs/Fig5/README.md \
        protospine_Figs/Fig5/runs/screen4/jobs.txt \
        protospine_Figs/Fig5/runs/screen4/params.csv

then `nohup ./run_screen.sh screen4 128 > screen4.nohup 2>&1 &`.

**Screens 2 and 3 are invalid wherever k71 > 0.** Until 14 Dec 2026 the
turnover reaction sent the Rac of each bound Rac_GTP.IRSp53 complex to a
dead-end tracer pool instead of Rac_GDP, so Rac drained at k71 x bound dimers
per s and the domes collapsed. Fixed in fig5_model.py (JarRD.SPECIES).

Screen4 starts every parameter set twice: empty (`--preload 0`) and with
pre-formed domes at 1 per um over 10-40 um at 6 s (`--preload 1`, 400 dimers
each, IRSp53 from the inactive pool and Rac from Rac_GDP; domes the existence
rule rejects at once are put back). `summarise_screen.py` writes
`summary_pairs.csv` with the two starts side by side; it also gives the
supply/sustain estimate (S = F / (k71 B) over 15-45 s), `sp_trend`, and
losses split into collapse, merge, absorbed (a nucleus folded into a
neighbour) and dropped. Note the chemistry under the input keeps building
for ~300 s (CaMKII; dome-free active IRSp53 rises with tau ~94 s to
~0.53 uM), so the first few hundred seconds are not steady.

Screen5 (15 Dec 2026; tar the same files with runs/screen5/, then
`nohup ./run_screen.sh screen5 128 > screen5.nohup 2>&1 &`) looks for loss
and competition: `--mod-T` makes the input non-stationary (each 5 um stretch
switches its input on and off, mean dwell mod-T s, same mean rate; 0 =
stationary) and `--dimer` / `--rac` lower IRSp53 and Rac (not below 1 uM).

A run stops early, with a `# stopped` line, if it has more than 150 domes or
has run for its wall-time limit (6 h in screen2, 12 h in screens 3 and 4).

## Ageing domes (15 Dec 2026)

Screens 4 and 5 gave no collapse at all: domes shrink when their input
drops but never die. The model change (in `fig5_model.py`, Dendrite5; the
shared driver is unchanged) makes domes age through Rac_GTP hydrolysis
(Turnover option 7.2):

  `--khydro`  bound Rac_GTP.IRSp53 (the dome's GTP core, `membrane`) becomes
              Rac_GDP.IRSp53 (`mem_gdp`), which stays in the dome and counts
              toward its shape: an ageing rim around the core
  `--krel`    release of the GDP form to IRSp53_dimer + Rac_GDP; slow
              (krel << khydro), so the rim builds up with age
  `--gate-h`  each dome's binding rate x (1 - f)^h, f its GDP fraction:
              recruitment needs Rac_GTP
  `--core-n`  any dome whose GTP core is below max(core-n, N*(c_far)) is
              dissolved (reason `aged`): core back to the active bulk, rim to
              IRSp53_dimer + Rac_GDP (Rac conserved)

Faster CaMKII, for tests only (the settled rates go into the .g file, and
Fig 4 too): `--pp1` multiplies the Vmax of the five PP1 dephosphorylation
enzymes (Km kept), `--camoff` the CaM off-rate (Kb) of CaMKII_bind_CaM and
CaMK_thr286_bind_CaM. 1/e decay of tot_act_CaMKII after the Fig 4 CaMKII
train (single voxel): 96 s as is; 81 s at pp1 1.25, camoff 1.15; 39 s at pp1 2.5, camoff 2; 21 s at pp1 5,
camoff 3.5. PP1 alone does not get there: CaM stays on unphosphorylated
CaMKII (CaMKII_CaM) for ~60 s. `--camk-tau 80|40|20` sets the pair. Rac_GTP
and active IRSp53 decay 2.5-3.5x slower than CaMKII (Tiam1 saturates Rac).

## Uniform input and screen7 (16 Dec 2026)

`main_pattern` follows the paper code (tag.py): the correlated zone (25-35
um) gets `bfreq` bursts/s over its 10 synapses and the background bfreq x
2/3 over 22 sites (10-25, 35-41 um); both are then cut to the same number of
bursts, so the zone gets ~0.034 /s/um and the background ~0.016 at bfreq
0.5 (0.07 and 0.033 at bfreq 1). Rate per um and correlation differ
together, and the 10 um at each end get no input.

`uniform_pattern` (`--rate-um R`) is the intended stimulus: R bursts/s per
um along the whole dendrite, correlated in 20-30 um (10 synapses, shared 1
ms bins with probability sqrt(q), q ~ 0.2 as in the paper; ~45% of zone
bursts coincide with one at another zone synapse) and uncorrelated Poisson
elsewhere (0.2% coincident), with no cut to equal numbers, so the zones differ
only in correlation. The paper's CV test is not applied (correlation makes
CV > 1; at 0.1 /s/um no train passes it). The ends are sealed, so the
analysis leaves out 5 um at each end: `summarise_screen.py` gives
dens_/life_/death_ for corr (20-30), bg (5-20, 30-45) and ends, and uses the
5-45 um density as dens_late. (For main_pattern runs the zones are 25-35,
10-25 + 35-41 and the silent rest.)

Screen7: ageing domes aimed at ~60 s lifetimes (experimental 10-120 s;
screen6 gave life ~ 3/khydro, unchanged by CaMKII decay time or input
switching), CaMKII as in the .g file. Grid: khydro 0.025-0.07 x gate_h 2-4 x
krel 0.002, 0.01 x rate_um 0.1, 0.05 x Tiam kcat 100, 50 x 2 seeds = 240
jobs of 600 s, two rounds on 128 cores (~5-6 h each). With all 50 um
stimulated at 0.1 /s/um a nucleation wave in the first 3 s gives ~1 dome
per um at once; the second half is analysed.

## Diagnostics of screen7 and screen8 (17 Dec 2026)

Screen7's best setting (khydro 0.04, gate_h 2, krel 0.01, kcat 100, 0.1
/s/um) gives median life 60 s, ~0.85 domes/um, peaks ~1300-1600 dimers, but
lifetimes are clock-like (CV 0.16-0.20) and 88-91% of births are within 0.6
um of a dome that died of age, ~0.6 s after it (kymograph:
`plot_kymo_digest.py`). Checks (runs/check16):

- Where the dying dome's GTP core goes: `--core-to inactive` (now the
  default with ageing) returns core and rim to IRSp53_dimer + Rac_GDP;
  `active` (screens 6-7) sent the core to the active bulk. No effect on the
  re-use of sites: the cause is the recruitment gate. A young dome depletes
  the active IRSp53 around it (0.5x the dendrite median at its centre); as
  f rises the gate stops its uptake and active IRSp53 accumulates over it
  (2.4x at f > 0.8, 3x just before death, top 2% of the dendrite), so a
  successor nucleates on the spot.
- Signalling memory (single voxel, one extra burst on a steady train): set
  by CaMKII; Tiam (2, 1, 0.5 uM total, new `--tiam`) adds 1-3 s and only
  lowers the mean. Active IRSp53 memory 77-86 s at CaMKII 96 s, 21-23 s at
  20 s, 12-14 s at 10 s (new `CAMK_TAU[10]` = PP1 x10, CaM off x7).
  Spatial spread of the fluctuations is upstream of CaMKII (Ca corr 0.72 at
  5 um; glutamate spreads ~10 um with D 300 um^2/s and a 2 s kernel).
- Start -> lifetime: early size varies (CV ~0.4 at 2 s) but is damped at
  each step (d ln Nmax / d ln N10 ~0.28, d ln life / d ln Nmax ~0.3-0.4);
  fast starters age sooner.
- Energy vs theta (`energy_vs_theta.py`): domes are flat (theta floor) below
  ~530 dimers, where the saddle cost (~390 kT/rad, independent of N)
  exceeds the mismatch gain (~16 sqrt(N) kT/rad); curved minima match the
  simulated theta; no dome nears the 1.5 rad cap. mu_modifier is ~flat in N,
  so the equilibrium core is ~ area x c: dome size is set by supply, not
  energy; domes pin the free bulk near c* (~3 dimers per voxel).
- All removal is first order (Kb, khydro, krel on uniform pools); binding
  is ~ area. New `--rim-w W` (nm): release only from an edge band,
  krel x min(G, 2 pi r_base W phi phisat), ~ sqrt(N) for old domes.

New run options: `--core-to`, `--tiam`, `--camk-tau 10`, `--rim-w`,
`--glu-d` (um^2/s, default 300 = 1e3 x ECD, Rusakov & Kullmann 1998),
`--no-corr` (zone uncorrelated too). `make_screen.py` presets can be made of
blocks (each a grid over the base grid, with its own seeds, runtime, wall
limit and on/off options).

Screen8 (overnight, 174 jobs, `python3 make_screen.py --name screen8`):
slow membrane binding, so that core exchange and nucleation slow down and a
dying dome's hotspot may disperse before a successor forms. Base: 0.1
/s/um, gate_h 2, krel 0.01 (whole dome), core_to inactive, CaMKII .g, glu
D 300, 600 s.
  H  long runs 1200 s: Kb 4, 10 x khydro 0.06 x kcat 200 x seeds 10, 11 (4)
  A  Kb 0.4, 1, 4, 10 x khydro 0.04, 0.06, 0.08 x kcat 100, 200 x 3 seeds (72)
  B  CaMKII 20 s: Kb 0.4-10 x khydro 0.04-0.08 x kcat 200 x 2 seeds (24)
  C  control Kb 400, khydro 0.04, kcat 100 x 3 seeds (3)
  J  glu D 100: the control (3), and Kb 4, 10 x khydro 0.06 x kcat 200 (4)
  D  gate_h 1: Kb 1, 4, 10 x khydro 0.04-0.08 x kcat 100, 200 x 2 seeds (36)
  E  rate 0.05, 0.2 /s/um: Kb 1, 4, 10 x khydro 0.06 x kcat 200 (12)
  G  rim release 20 nm, krel 0.025: Kb 4, 10 x khydro 0.04, 0.06 x kcat 200 (8)
  I  no correlation: Kb 4, 10 x khydro 0.06 x kcat 200 (4)
  F  chem only (240 s): glu D 300, 100 x CaMKII 96, 20 s (4)

## Screen9: death test, correlation encoding (18 Dec 2026)

Findings that led to it (local analyses):
- Nucleation is confined to hotspots by the barrier: the free bulk sits at
  ~2 c0 (0.032 uM; c0 = 0.0157 uM, where a flat patch neither grows nor
  shrinks), where dG* = pi eps^2 / ln(c/c0) ~ 59 kT; nuclei form where the
  supply is ~0.25 uM (~14 kT). No births at all where c < 0.045 uM.
- A dying dome's hotspot peaks at 4.4x the median at death, ~0.8 um wide,
  and is gone in < 1 s (successors form at ~0.6 s).
- The driver's death test takes c_far as the *max* within 2 um of the
  saddle, which sees the dome's own hotspot, so N* ~ 12 at death: death is
  the GTP core running out (a clock). Replaying recorded trajectories with
  c_far = the mean of the bands and edge 7 kills 44% of young domes and
  widens survivors' lifetimes (CV 0.14 -> 0.33).
- Single voxel: coincidence gain (paired vs single bursts, same count) of
  active IRSp53 +3.7% (.g), +9% (CaMKII x0.5, PP1 x4), +15% (CaMKII x0.25,
  PP1 x4); memory 77 / 31 / 17 s; mean 0.62 / 0.53 / 0.44 uM. In the
  dendrite at the default zone correlation (q ~ 0.2) the zone and background
  differ by < 1% at any of these: the input carries little correlation.

New run options: `--death-c {max,mean}`, `--death-edge` (kT), `--death-mult`
(GTP-core death test only; nucleation keeps `--edge` and the max),
`--corr-q` (zone correlation q; 1 = synchronous), `--camkii` (total CaMKII x).

Screen9 (94 jobs, `python3 make_screen.py --name screen9`). Kb <= 1 only.
Base: Kb 1, khydro 0.06, krel 0.01, gate_h 2, kcat 100, edge 3.5, 0.1
/s/um, 600 s, 2 seeds.
  A   death mean x death edge 5, 7 x nucleation edge 3.5, 2.5 x Kb 0.4, 1
      x khydro 0.04, 0.06, 0.08 (48)
  A0  control (driver's death test), edge 2.5 x Kb 0.4, 1 x khydro (12)
  D   death mean x death_mult 3, 10 (edge 3.5) x Kb 0.4, 1 (8)
  B   q 0.2, 1 x CaMKII 1 (PP1 1), 0.5, 0.25 (PP1 4) (12); no-corr x CaMKII
      1, 0.25 (PP1 4) (4)
  C   death mean, edge 7, CaMKII 0.5, PP1 4 x khydro 0.04, 0.06 (4)
  F   chem only 240 s: q 0.2, 1 x CaMKII 1, 0.5, 0.25 (6)
A 20 s local test at Kb 1, khydro 0.06: edge 2.5 with death mean e7 had 29
domes (0.58 /um) of ~1500 dimers; edge 3.5 had 14 of ~3000.

## Screen10: transient regime, synchronous vs Poisson zone (18 Dec 2026)

Local chem-only diagnostics (scratch, 18 Dec):
- Glutamate from synapses 1 um apart overlaps strongly at the receptors
  (NMDA drive 0.52 of a synapse's own at 1 um; 10 synchronous synapses 1 um
  apart give a central one 3.3x its own). Ca is supralinear for synchronous
  input (peaks 6-8x, same mean: overlap plus depolarization relieving the Mg
  block). A synchronous event raises Ca along the whole (electrically compact)
  dendrite for ~1 s.
- Downstream compression: slopes Ca->CaMKII ~1 (supralinear at low Ca),
  CaMKII->Tiam 0.5-0.9, Tiam->Rac-GTP 0.3-0.6 (Rac ~75% activated: the main
  ceiling), Rac-GTP->active IRSp53 0.7-0.8.
- At 0.1 bursts/s and CaMKII .g, active IRSp53 sits at the Rac ceiling
  (~0.6-0.68 uM) and synchronous input differs from staggered by 5-11%. At 0.05
  /s with CaMKII x0.25 and a 20 s turn-off it swings 0.12-0.6 uM; the
  synchronous zone spent 27% of the time above 1.5x the background median,
  the Poisson zone 0% (seed with matched burst counts).
- Single voxel: total glutamate per burst is what matters (1 pulse = 2000
  molecules, 2 pulses = 4000); halving it, or more Rac, raises the coincidence
  gain (glu/2 + CaMKII x0.5 + Rac 4 uM: +28.5% at 0.58 uM, vs +3.7% now).

New run options: `--burst-n` (pulses per burst), `--syn-dx` (zone synapse
spacing, um).

Screen10 (108 jobs, `python3 make_screen.py --name screen10`). Base: edge 2.5,
Kb 1, khydro 0.06, krel 0.01, gate_h 2, kcat 100, driver's death test, 0.05
bursts/s per synapse and per um of background, CaMKII x0.25 with --camk-tau
20, 900 s. Zone synchronous (--corr-q 1) or independent Poisson (--no-corr).
  E  long, 1800 s: sync / Poisson x seeds 10, 11 (4)
  A  sync / Poisson x CaMKII (x0.25 tau 20; x1 tau 96) x Kb 0.4, 1 x khydro
     0.04, 0.06 x 4 seeds (64)
  B  Rac 3, 4 uM x sync / Poisson x 3 seeds (12)
  C  rate 0.025, 0.1 x sync / Poisson x 3 seeds (12)
  D  2 pulses per burst x sync / Poisson x CaMKII (x0.25 tau 20; x1 tau 96) (12)
  F  chem only, 600 s: sync / Poisson x the two CaMKII settings (4)
Pack the results with `bash pack_screen10.bat` from the repo root: tables,
logs, events, pulses, and a slim copy of each run's free active IRSp53 field
(every 1 s, float32).

## Screen11: correlated-with-jitter input (18 Dec 2026)

Screen10's synchronous zone is too tight a model of correlated input. Here each
of the zone's 10 synapses (fixed points 1 um apart, 20.5-29.5 um) joins each
reference event (Poisson at the per-synapse rate) with probability P
(participation), shifted by Gaussian jitter of s.d. sigma, and adds
independent Poisson bursts at (1 - P) x the rate, so every synapse bursts at
the same mean rate whatever P and sigma are. P 0 is independent Poisson (the
control); P 1 with sigma 0 is synchronous. New run options: `--corr-p` (P) and
`--jitter` (sigma, s); `uniform_pattern(corr_p=, jitter=)` in fig5_model.py.
Pairwise correlation of the synapses' trains (100 ms bins): P 0.45 0.20 / 0.13
/ 0.06 / 0.02 at sigma 0 / 30 / 100 / 300 ms; P 0.7 0.49 / - / 0.13 / 0.05.

Local chem-only test (scratch, 200 s, 0.05 bursts/s, CaMKII x0.25 tau 20 s;
zone / background, seed 0):

                        Poisson   P 0.45, sigma 0/30/100/300 ms   P 0.7, same
  CaMKII mean           1.14      1.48 / 1.57 / 1.53 / 1.48       1.75 / 1.71 / 1.66 / 1.56
  active IRSp53 mean    1.08      1.18 / 1.20 / 1.20 / 1.18       1.20 / 1.17 / 1.17 / 1.15
  IRSp53 time > 1.5x    2%        17 / 19 / 18 / 17%              32 / 29 / 28 / 25%

Jitter up to 300 ms costs little (CaMKII integrates over the burst window,
though zone Ca peaks fall from ~22x to ~3x); participation matters more. Most
of the signal is in excursions above threshold rather than in the mean. The
dendrite-wide Ca rise 0.3-1 s after a reference event remains: 3.2x at P 0.7
sigma 0, ~2.6x at 30-100 ms, ~1.9x at 300 ms. plot_kymo_digest.py now marks
an event wherever >= 5 zone synapses start a burst within 0.5 s.

Screen11 (92 jobs, `python3 make_screen.py --name screen11`). Base: edge 2.5,
khydro 0.04, krel 0.01, gate_h 2, kcat 100, driver's death test, 0.05 bursts/s
per synapse and per um of background, CaMKII x0.25 with --camk-tau 20, 900 s,
Kb 0.4 and 1.
  E  long, 1800 s, Kb 0.4: P 0 / P 0.7 sigma 100 ms x seeds 10, 11 (4)
  A  P 0.45, 0.7 x sigma 30, 100 ms x Kb x 4 seeds (32); Poisson x Kb x 4 seeds (8)
     khydro 0.06: P 0 / P 0.7 sigma 100 ms x Kb x 3 seeds (12)
  B  sigma 300 ms: P 0.45, 0.7 x Kb x 3 seeds (12)
  C  synchronous reference (P 1, sigma 0), Kb 0.4 x 3 seeds (3)
  D  2 pulses per burst: P 0, 0.45, 0.7 (sigma 100 ms) x Kb x 3 seeds (18)
  F  chem only, 600 s, Kb 1: P 0, 0.45, 0.7 (sigma 100 ms) (3)
Pack the results with `bash pack_screen11.bat` from the repo root (as screen10).

## Screen11 results and screen12 (18 Dec 2026)

Screen11 (4 pulses per burst): jittered correlation (P 0.45-0.7, 30-300 ms)
raises zone births 1.13-1.26x but occupancy only 1.03-1.10x (Poisson
1.03-1.05): zone domes are smaller and shorter-lived. With 2 pulses per burst
zone occupancy is 1.43-1.58x (Poisson 1.12), births 1.4-1.8x, lifetimes
unchanged, zone domes larger; but background spacing is 2.3-2.4 um.
Lifetimes: median 77-93 s, 10-90% ~50-120 s, CV 0.25-0.33 throughout. Births
come in dendrite-wide generations even under Poisson input (shared pool plus
a common ageing clock). The 1800 s runs are stationary after ~100 s (no drift
in spacing, size or lifetime) and show no build-up of the zone effect; at 4
pulses one 400 s window cannot tell correlated from Poisson. Wall time of a
900 s run: 2.1 h (2 pulses), 2.3 h (4 pulses) with 92 jobs on 128 cores.

Screen12 (320 jobs, `python3 make_screen.py --name screen12`), for Fig 5
panels B (Poisson input, C vs NC lifetimes) and G-I (lifetime, density, area,
C vs NC, over Tiam kcat). All 900 s; Kb 0.4, khydro 0.04, krel 0.01, gate_h
2, CaMKII x0.25 with --camk-tau 20, 0.05 bursts/s per synapse and per um.
  burst_n 1, 2 x edge 2.0, 2.25 x kcat 20, 50, 100, 200
  x zone correlated (P 0.7, jitter 100 ms) or Poisson (P 0) x seeds 0-9
Expected ~7-7.5 h on 128 cores (3 waves); --max-wall 5 h. Pack with
`bash pack_screen12.bat` from the repo root.

## Screen12 results, glutamate clearance and screen13 (19 Dec 2026)

Screen12: 2 pulses at edge 2.25 gives spacing 2.5-2.8 / 1.7 / 1.4 um at kcat
50 / 100 / 200 with median lifetimes 62-81 s; correlated zones reach 1.2-2.1x
background occupancy, but Poisson zones also show 1.03-1.2x. That excess,
and a dip in Ca, CaMKII, Tiam and IRSp53 near both dendrite ends, came from
the glutamate kernel (Eq. S36): 2-D free diffusion with no uptake has a 1/t
tail, so the time-integrated glutamate at a point under uniform input is 14x
its own synapse's release, 89% of it arriving after 20 ms, and the ends get
0.6x of the middle.

`--glu-tau` (s) multiplies the kernel by exp(-t/tau), uptake by transporters
(extrasynaptic glutamate; 10-20 ms). At tau 10 ms a synapse's own integral is
0.40 of the no-uptake value, neighbours at 1/2/5 um get 0.40/0.17/0.02 of it,
and uniform input totals 2.4x one synapse; the end dip and the dendrite-wide
Ca plateau after correlated events are gone and Poisson zones show no excess.
`--source` sets the molecules released per pulse (default 8000).

Clearance is a model change, not a fix to the port. The paper's code also
used Eq. S36 with no uptake: glutamate at a point does fall to zero, but only
as 1/(4 pi D t), so its time integral grows as ln(t) and the spillover total
is set by where the kernel is cut off. Uniform input relative to one
synapse's own release:

| implementation | kernel step | window per pulse | uniform / own |
|---|---|---|---|
| paper Fig 5 (`add_bg`) | 1 ms | 0.5 s | 12x |
| paper Fig 4 (`chemModel.py`) | 1 ms | every pulse until 2 s after the last | 24x over 20 s of input, growing with duration |
| this port, screens 1-12 | 0.1 ms | 2 s | 14x |
| this port, `--glu-tau 0.01` | 0.1 ms | 0.15 s (15 tau) | 2.4x |

So the end dip and Poisson-zone excess were probably in the paper's Fig 5
runs too. Without uptake the accumulation also grows with run length: a
longer window adds ln(T) of tail, and in the paper's Fig 4 code, where every
pulse contributes until the stimulus ends, the background keeps building for
as long as the stimulus lasts. With uptake each pulse's contribution is
finite (gone after ~5 tau), so the drive no longer depends on the window or
the run length.

With the tail gone the background drive is much smaller, and CaMKII x0.25
leaves active IRSp53 ~0.05 uM. Restoring CaMKII to 70 uM (camkii 1) brings
it back to ~0.1 uM. In a single voxel, the CaMKII decay at 70 uM is set by
the CaM off-rate (camoff) and the basal activity by PP1 (pp1): pp1 5 /
camoff 3.5 gives tau ~21 s, camoff 5 ~15 s, camoff 7 ~10 s (1/e after a 1 s,
2 uM Ca step; slower after weak steps); pp1 <= 1 at 0.5-1x CaMKII is
bistable. Rac-GTP and active IRSp53 then decay with tau ~40 s, so IRSp53
integrates background bursts and takes ~150-200 s to reach steady state;
analyses should skip the first 200 s.

Screen13 (480 jobs, `python3 make_screen.py --name screen13`): 900 s; 4
pulses per burst, 8000 molecules, --glu-tau 0.01; camkii 1, pp1 5; Kb 0.4,
khydro 0.04, krel 0.01, gate_h 2; 0.05 bursts/s per synapse and per um.
  camoff 5, 7 x edge 2.0, 2.25, 2.5 x kcat 20, 50, 100, 200
  x zone correlated (P 0.7, jitter 100 ms) or Poisson (P 0) x seeds 0-9
A run takes ~2.2-2.6 h (up to ~3 h with many domes), so ~10 h on 128 cores
(4 waves; 9-12 h); --max-wall 5 h. Pack with `bash pack_screen13.bat`.

## The kinetic model IRSp53_activation.g (20 Dec 2026)

`cell_model.json` (and Fig 4's) now load `IRSp53_activation.g`, which holds
what was set at run time before: the Fig 4 rate settings (Rac_Rev_Reac Kf 0.5
and Tiam_Rev_Reac Kf 1.0, now one-way, Kb 0 against 1e-5; Metab reactions
off), PP1 x5 on the five CaMKII dephosphorylations (Km kept) and x5 on both CaM
off-rates of CaMKII (CaMKII_bind_CaM, CaMK_thr286_bind_CaM), the diffusion
constants, IRSp53_inactive 2 uM, and groups CaMKII_gr (with PP1_active), CaM_gr
(with Ca) and IRSp53_gr. cytosol is renamed IRSp53_active and IRSp53_dimer
IRSp53_inactive (the driver keeps its names 'cytosol' and 'inactive', and the
field files theirs). So:
- no RATES override and no `set_diffusion` (prot_wt.xml stays in Fig4 for
  reference);
- `--pp1` and `--camoff` multiply on top of the .g and need `--rate-test`;
  `--camk-tau` is gone. Screens 1-13 ran the old .g with `--pp1 5 --camoff 5`
  (13); those presets now stop with an error;
- `make_fig5.py --camoff` is optional (new runs have 1).

Only the CaM off-rate of CaMKII_bind_CaM sets the faster decay: in a single
voxel (pp1 5, 2 uM Ca step for 1 s) its Kb x5 alone gives tau 14.4 s, against
74 s for CaMK_thr286_bind_CaM x5 alone and 14.5 s for both. Both are x5 in the
.g file.

Checks (old MOOSE 4.0.0.dev20261008):
- single voxel: every pool, reaction, enzyme and sum Function of the new file
  matches the old .g with the old run-time settings, except for the
  intended changes and a 4e-6 rounding of the volume. The CaMKII, Tiam and
  Rac time courses after a Ca step agree to 2e-4 (2 uM step) and 3e-3 (0.5
  uM), with IRSp53_inactive at 2 uM in both.
- diffusion: a point pulse spreads the same in a 250-voxel jardesigner build
  (0.2%).
- full model, 20 s (screen13 settings, edge 2, kcat 50, seed 0): old code and
  .g with `--pp1 5 --camoff 5` against the new code and .g: the same
  nucleations (times, places) and Ca; heartbeats differ only in the last
  digit (mean active IRSp53 0.016 vs 0.015 uM at 13 s; bound 72 vs 71 at
  20 s); active and bound IRSp53 fields within 0.3%, consistent with the
  Kb 1e-5 -> 0 change. Same speed (3.5 min wall).
- under MOOSE 5.0.0 the Function added by the driver (`k_*` pools) crashes
  the solver build (segfault in Stoich), and readSBML of the .xml version
  drops the three sum Functions; stay on the October 2026 MOOSE.

## Production run prod1 (20 Dec 2026)

`python3 make_screen.py --name prod1`: 120 jobs, 900 s each, with
IRSp53_activation.g (no --pp1/--camoff). Edge 2.0 kT; Tiam kcat 20, 50, 200
(panels D-I; 50 is the reference for B and C); k-hat 80 kT and mu0 -6.0
kcal/mol (rebuilt 22 Dec 2026; the parameter set v2 of Figs 1-3: domes curve
within a few hundred dimers, and the nucleation threshold is as at k-hat 40,
mu0 -4.5); zone correlated (P 0.7,
jitter 100 ms) or Poisson (P 0); seeds 0-19. Otherwise as screen13: 4 pulses
per burst at 100 Hz, 8000 molecules, --glu-tau 0.01, 0.05 bursts/s per
synapse and per um, camkii 1, Kb 0.4, khydro 0.04, krel 0.01, gate_h 2. One
wave on 128 cores; screen13 runs at these settings took 3.4-4.9 h, so ~5 h;
--max-wall 8 h. Pack with `bash pack_prod1.bat`. Figure:
`python3 make_fig5.py runs/prod1 --edge 2 --kcat-ref 50`.
