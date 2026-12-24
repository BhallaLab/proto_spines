# protospine_2nd_order — revised proto-spine model

This is the revised model. `../protospine_1st_order/` is the published model,
kept as the reference; the two packages share the same layout and API, and
below `<pkg>` stands for either folder name.

## What differs from protospine_1st_order

| | 1st order (published) | 2nd order (this package) |
|---|---|---|
| Counting unit | "molecule" | IRSp53 **dimer** (N, phisat, mu0, k_agg, k_hat, concentrations) |
| Membrane binding | bulk ⇌ membrane | dimer + 2 Cdc42 ⇌ dimer·Cdc42₂, Cdc42 abundant ⇒ pseudo-first order, Cdc42 absorbed into Kb |
| Ideal entropy of membrane IRSp53 in E | twice: lattice φ ln φ **and** RT ln(memConc/cytConc), memConc ∝ φ | once (lattice); partition term is (μ0 + kT ln(c_sat/c))·N, so E₂ = E₁ − N kT ln φ |
| Temperature | RT at 298.15 K, kT at 300 K | one: RT = kT (300 K) |
| Rate modifier Kf/Kb | exp(−pot/RT), pot incl. μ0 + RT ln(m/c) ⇒ Nernst term counted twice, steady state m/c = e^{−μ/2kT} | (v_mem/V)·exp(−μ_mod/kT), μ_mod = dE/dN − kT ln(memConc/c) ⇒ steady state is dE/dN = 0 |
| Curvature mismatch in rate | (2H − Cp)² (energy uses (H − Cp)²) | (H − Cp)², as in the energy |
| +RT from d(N ln N)/dN | missing in rate | not present: the energy no longer has that term |
| Entropy for φ < 0.01 | ln φ switched off | no ln φ in the modifier; finite as φ → 0 |

Parameter sets (`--paper v1|v2`) are the published values. They were fitted to
the first-order model, so results here are not expected to match the paper
until they are refitted.

A single, tested implementation of the IRSp53 proto-spine energy and the
dendrite-level simulation that was duplicated across `old_model/first_submission/Fig1/` and
`old_model/first_submission/source_codes_Fig2..5/`.

| file | contents |
|---|---|
| `energy.py` | `EnergyParams` (all constants), `ProtoSpine` (geometry, energy terms, chemical potential, binding rate, shape optimisation, merging, outline) |
| `backends.py` | `MooseRD` (Ksolve+Dsolve on a CylMesh) and `NumpyRD` (dependency-free) reaction–diffusion backends; `load_kkit_into()` to bring in an upstream kkit model (e.g. `acc49_IR_v4_high_RT.g`) |
| `dendrite.py` | `Dendrite` driver for one or more spines; `ActivationSource` (regional supply of active IRSp53); `Turnover` (options 7.1 / 7.2); `SpineSeed` |
| `nucleation.py` | stochastic nucleation with an edge energy (`Nucleation`, `NucleationModel`); used by `Dendrite` for seeds and random events (NUCLEATION.md §5) |
| `hydrolysis.py` | two-species (GTP/GDP form) dome energy and the analysis of NUCLEATION.md §9; `python3 -m <pkg>.hydrolysis` |
| `NUCLEATION.md` | nucleation, survival, turnover and hydrolysis analysis for this model |
| `events.py` | presets + CLI for **formation**, **merger** (Fig 2D) and **competition** (Fig 3 D–G) |
| `tests/` | consistency of the energy and rate law (dE/dN, steady state = energy minimum, single ideal-entropy term), optimiser, a formation run, grid definitions |
| `NOTES.md` | energy consistency audit (1), efficiency (6), turnover (7), C++/MOOSE design (8) |

## Quick start

```bash
cd proto_spines
# revised paper (default, --paper v2: k_hat 120 kT, k_agg -100, threshold 0.1 uM)
python3 -m <pkg>.events formation                                 # Fig 3 H: N=1, 0.4/0.6/0.8 uM
python3 -m <pkg>.events merger                                    # Fig 3 G: 0.8 uM, 0.5 um, 5 s
python3 -m <pkg>.events competition                               # Fig 3 D-F: 0.4 uM, 0.3/0.5/1.0 um, 25 s
python3 -m <pkg>.events spine_count --conc 0.4 --spacing 0.5      # Fig 3 A: N=4, delay 2 s, 182 s
python3 -m <pkg>.events fig3_1min --jobs 16 --outdir runs/1_minute    # Fig3/1_minute grid, 163 runs
python3 -m <pkg>.events fig3_3min --jobs 16 --outdir runs/3_minutes   # Fig3/3_minutes grid, 63 runs
# first submission (tag v1-submission: k_hat 40 kT, k_agg -60, threshold 0.4 uM)
python3 -m <pkg>.events merger --paper v1                         # 1.4 uM, 0.8 um, 5 s (Fig 2D)
python3 -m <pkg>.events competition --paper v1                    # 1.4 uM, 0.6..2.0 um, 25 s
# options
python3 -m <pkg>.events stochastic --edge 4.5 --rng-seed 1 --conc 0.8 --runtime 10   # random nucleation (2nd order)
python3 -m <pkg>.events competition --backend moose --spacing 1.0 # same on MOOSE
python3 -m <pkg>.events formation --khat 80 --kagg -90            # override the paper's values
python3 -m <pkg>.events formation --conc 0.05 --inactive 2.5 \
        --source 9.5 10.5 0.5                                          # local activation only
python3 -m <pkg>.events formation --k71 0.05                      # turnover option 7.1
python3 -m pytest <pkg>/tests -q                                  # ~2.5 min
```

`--outdir` writes `<tag>phi.csv, hmean.csv, theta.csv, rp.csv, sstart.csv,
locations.csv, mConc.csv, cConc.csv, shapeTimes.csv, chemTimes.csv` with the same
tag strings, layout and time-stamp convention as `makeNewSpine.py`, plus
`<tag>fields.npz` (cytosol/membrane vs time). With `--xml` it also writes
`<tag>cytosol.xml` and `<tag>membrane.xml` in the `writeXML.py` format (about
5 MB per file for a 60 s run). Copying a grid's output into `Fig3/1_minute/` or
`Fig3/3_minutes/` on `main`, deleting `xml_cache/` and running `fig3.py` then
regenerates Fig 3 from these runs; panels D–H need `--xml`.

Each run's settings follow `tag.py` of the Fig 3 folders: seeds at
t = 1 + n·delay s, runtime = delay + 60 s (delay + 180 s for `spine_count` and
`fig3_3min`), and the shape-update schedule of `makeNewSpine.py` (see
`Dendrite.run`). `--paper` selects a set from `energy.PAPER_PARAMS`, which
also has `v2_chem` (k̂ 40 kT, k_agg −45) used by Fig 4 and Supp Fig 3.

## Python API

```python
from <pkg>.energy import EnergyParams, ProtoSpine
from <pkg>.backends import MooseRD, NumpyRD, load_kkit_into
from <pkg>.dendrite import Dendrite, SpineSeed, ActivationSource, Turnover

P = EnergyParams(k_agg=-60, mu0_kcal=-4.5)
s = ProtoSpine(location=10e-6, params=P)
s.optimize(phitot=3000, conc=1.4e-3)        # conc in mol/m^3 (= mM)
print(s.summary(), s.energy_terms())

be = MooseRD(length=20e-6, init_conc={"cytosol": 0.2e-3, "inactive": 2.5e-3},
             rates={"deact": 0.5})
d = Dendrite(be, P,
             seeds=[SpineSeed(1.0, 6e-6), SpineSeed(1.0, 14e-6)],
             sources=[ActivationSource(13e-6, 15e-6, rate=0.5, t_on=0, t_off=20)],
             turnover=Turnover(k_hydro=0.05, k_release=0.2))
d.run(60); d.save("demo", "runs/")
```

Upstream signalling from a kkit model (its own `cyt_act_reac`,
Rac_GTP + IRSp53_dimer → cytosol, then supplies active IRSp53):

```python
G = "/path/to/acc49_IR_v4_high_RT.g"
be = MooseRD(length=20e-6, extra_chem=lambda cp: load_kkit_into(
        G, cp, rename={"cytosol": "cytosol", "IRSp53_dimer": "inactive", "Rac_GDP": "rac_gdp"}))
```

## Validation

Tests in `tests/` check internal consistency of the second-order theory; none
compare with the published figures. The validation of the shared code (driver,
backends, optimiser, schedule) against the original code is described in
`../protospine_1st_order/README.md`.
