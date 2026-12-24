# protospine — condensed proto-spine model

This package exists twice, as `proto_spines/protospine_1st_order/` (reference:
the model as published) and `proto_spines/protospine_2nd_order/` (model being
revised). Below, `<pkg>` stands for either folder name.

A single, tested implementation of the IRSp53 proto-spine energy and the
dendrite-level simulation that was duplicated across `old_model/first_submission/Fig1/` and
`old_model/first_submission/source_codes_Fig2..5/`.

| file | contents |
|---|---|
| `energy.py` | `EnergyParams` (all constants), `ProtoSpine` (geometry, energy terms, chemical potential, binding rate, shape optimisation, merging, outline) |
| `backends.py` | `MooseRD` (Ksolve+Dsolve on a CylMesh) and `NumpyRD` (dependency-free) reaction–diffusion backends; `load_kkit_into()` to bring in an upstream kkit model (e.g. `acc49_IR_v4_high_RT.g`) |
| `dendrite.py` | `Dendrite` driver for one or more spines; `ActivationSource` (regional supply of active IRSp53); `Turnover` (options 7.1 / 7.2); `SpineSeed` |
| `events.py` | presets + CLI for **formation**, **merger** (Fig 2D) and **competition** (Fig 3 D–G) |
| `tests/` | regression against the original `totalEnergy.py` and a run of the original `makeNewSpine.py` |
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

## Validation (2026-11-12, MOOSE 4.0.0.dev, scipy 1.16)

* Energy equals `total_energy()` of every copy of `totalEnergy.py`, `prob_comp.py`
  and `compute_geom.py` (0 difference on 2000 random shapes).
* New optimiser reaches the same minimum as the original `trust-constr` call
  (identical to 5 significant figures) at 4–60× less time and never hits NaNs.
* Formation at 1.4 µM: rm, θ, φ, rp agree with the original
  `old_model/first_submission/source_codes_Fig3/makeNewSpine.py` to < 1 % from t = 3 s on (both backends).
  Original: 10 min 17 s wall for 10 s simulated. Here: 1.7 s (NumPy), 71 s (MOOSE).

* Revised paper (main @ d590f4f, `--paper v2`): N = 1 formation at 0.4 and 0.8 µM
  matches the stored `Fig3/1_minute` output (rm, θ, rp within 1–2 nm up to 60 s;
  `tests/test_dendrite.py::test_formation_matches_revised_paper`). The shape-update
  schedule now mirrors `makeNewSpine.py`; with it, the 0.4 µM / 1.0 µm / 25 s
  competition run reproduces the paper's update times and second-spine survival.
  The full `fig3_1min` / `fig3_3min` grids have not yet been compared with `main`.

`rate_mode="legacy"` (default) reproduces the published kinetics;
`rate_mode="thermo"` uses the rate law that is consistent with the energy (see NOTES.md §1).
