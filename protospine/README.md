# protospine — condensed proto-spine model

A single, tested implementation of the IRSp53 proto-spine energy and the
dendrite-level simulation that was duplicated across `Fig1/` and
`source_codes_Fig2..5/`.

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
python3 -m protospine.events formation --conc 0.6 0.8 1.2 1.4          # Fig 3 run_ph.sh
python3 -m protospine.events merger                                    # 1.4 uM, 0.8 um, 5 s
python3 -m protospine.events competition --conc 0.6 0.8 1.4            # spacings 0.6..2.0 um, 25 s
python3 -m protospine.events competition --backend moose --spacing 1.0 # same on MOOSE
python3 -m protospine.events formation --conc 0.2 --inactive 2.5 \
        --source 9.5 10.5 0.5                                          # local activation only
python3 -m protospine.events formation --conc 1.4 --k71 0.05           # turnover option 7.1
python3 -m protospine.events merger --outdir runs/                     # CSVs in makeNewSpine.py format
python3 -m pytest protospine/tests -q                                  # ~1.5 min
```

`--outdir` writes `<tag>phi.csv, hmean.csv, theta.csv, rp.csv, sstart.csv,
locations.csv, mConc.csv, cConc.csv, shapeTimes.csv` with the same tag strings
and layout as `source_codes_Fig3/makeNewSpine.py`, so `fig3.py` can read them,
plus `<tag>fields.npz` (cytosol/membrane vs time instead of the XML files).

## Python API

```python
from protospine.energy import EnergyParams, ProtoSpine
from protospine.backends import MooseRD, NumpyRD, load_kkit_into
from protospine.dendrite import Dendrite, SpineSeed, ActivationSource, Turnover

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
  `source_codes_Fig3/makeNewSpine.py` to < 1 % from t = 3 s on (both backends).
  Original: 10 min 17 s wall for 10 s simulated. Here: 1.7 s (NumPy), 71 s (MOOSE).

`rate_mode="legacy"` (default) reproduces the published kinetics;
`rate_mode="thermo"` uses the rate law that is consistent with the energy (see NOTES.md §1).
