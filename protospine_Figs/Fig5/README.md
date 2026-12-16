# Fig 5: proto-spines on a dendrite driven by synaptic input (work in progress)

`fig5_model.py` couples three parts in MOOSE: the electrical cell
(jardesigner, `cell_model.json`), the signalling model of Fig 4
(`../Fig4/acc49_IR_v4_high_RT.g`) and the proto-spine membrane mechanics of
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
| Its diffusion / lifetime | 0.4 um^2/s, never inactivates | ~0.75 um^2/s, inactivates at 4 /s |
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
        protospine_Figs/Fig4/acc49_IR_v4_high_RT.g \
        protospine_Figs/Fig4/prot_wt.xml protospine_Figs/Fig4/*.json \
        protospine_Figs/Fig5/*.py protospine_Figs/Fig5/*.sh \
        protospine_Figs/Fig5/cell_model.json \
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
