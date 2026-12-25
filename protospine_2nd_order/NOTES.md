> **Second-order package.** These notes were written for the published model
> and are kept unchanged for reference. The issues in §1b (Nernst term counted
> twice, (2H − Cp), missing +RT, φ < 0.01 switch) and the doubled ideal
> entropy in the energy are fixed in this package; see README.md, "What
> differs from protospine_1st_order".

# Proto-spine code: consistency audit and design notes

Survey date 2026-11-12. "Original" refers to the code in `old_model/first_submission/Fig1/` and
`old_model/first_submission/source_codes_Fig2..5/`. All numbers below were measured, not estimated, unless
marked otherwise. Scripts: `<pkg>/tests/`.

---------------------------------------------------------------------------

## 1. Are the energy calculations consistent across figures?

### 1a. The free-energy functional: **yes**

There are six copies of `total_energy()`:

| copy | signature | bulk conc. |
|---|---|---|
| `Fig1/prob_comp.py`, `Fig1/compute_geom.py` | `(x, phitot)` | `(phi_entire − N)/(V_cyt N_A)` (closed dendrite) |
| `Fig2/simulation_codes`, `Fig2/data/fig2_data`, `Fig2/data/wave_sol`, `Fig2/data/sample_plot_wave_speed` | `(x, phitot, mu0_exp, k_agg)` | same, `phi_entire` hard-coded 4000 or 8000 |
| `Fig3`, `Fig4` (identical), `Fig5` (same minus imports) | `(x, phitot, conc)` | local cytosol conc. under the dome from MOOSE |

With matched parameters all six give **identical energies (difference 0.0 kT
over 2000 random shapes)**. The terms are mismatch, mixing entropy, dome
bending, dome tension, aggregation (φ + ½k_agg φ² + k_agg2 φ³), partition
free energy (μ0 + RT ln(c_mem/c_bulk))·N, saddle tension, saddle bending
(incl. −f_s π r0²) and the radial-gap constraint. `pv_work`, `Fzero`,
`constraint_sagitt`, `area_constraint`, `constraint_abs/ratio` are computed but
not used in any copy.

Parameters agree everywhere: κ = 60 kT, κ̂ = 40 kT, f_s = 5.5 µN/m,
C_p = 1/20 nm, φ_sat = 1/50 nm², t = 5 nm, dendrite 1 µm, μ0 = −4.5 kcal/mol,
k_agg2 = −k_agg/2. Only `diffL` differs (2 nm in Fig1/Fig2 analytic code, 20 nm in
the simulations), which does not enter the energy. The two bulk-concentration
conventions are a deliberate modelling difference (closed dendrite vs. local
RD field) and are consistent with each other.

`V3equilP.py` (identical in Fig2–5) is an older standalone model with
**different** constants (κ = 63 kT, κ̂ = 35 kT, t = 10 nm, k_agg = −20). Nothing
imports it. I recommend deleting it so that nobody mistakes it for the model.

### 1b. The potential that drives binding in the simulations: **not consistent**

Figs 2–5 do not use `total_energy` for kinetics. `chemModel.py` builds MOOSE
Functions that set the cyt→membrane rate

    Kf = Kb · exp(−pot/RT),
    pot = ½κ̂/φsat (2H − Cp)² + kT[ln(φ + [φ<0.01]) − ln(1−φ)] + kT(1 + k_agg φ + 3k_agg2 φ²)
          + μ0 + RT ln(memConc/cytConc),          H = 1/rm.

Compared with ∂E/∂N at fixed shape (checked numerically in
`tests/test_energy.py::test_thermo_potential_is_dE_dN`):

1. **Curvature convention.** The energy uses (1/rm − Cp)²; the potential uses
   (2/rm − Cp)². The difference is −0.10 kT at rm = 1 µm, −0.25 kT at 370 nm and
   −0.80 kT at 50 nm. `mismatch()` still carries the (2/rm − Cp) form as a
   comment, so it looks as if the convention was changed in one place only.
2. **Missing +RT.** d[N·RT ln N]/dN = RT ln N + RT, so the potential is 1 kT
   lower than ∂E/∂N. This is equivalent to Kf being too large by a factor e.
3. **Entropy switched off below φ = 0.01.** `log(x2 + (x2<1e-2)*1)` produces a
   4.6 kT step at φ = 0.01. Seeds (φ ≈ 2.5·10⁻⁴) start on the wrong side of it.
4. **Concentration ratio counted twice (the largest effect).** Mass action
   already gives n_mem/n_cyt = Kf/Kb at steady state. Putting RT ln(c_mem/c_cyt)
   into Kf as well makes the steady state satisfy (c_mem/c_cyt)² ∝ exp(−μ/RT),
   which is a square root of the thermodynamic result. For optimised domes at 1.4 µM:

   | N | rm | steady-state n_mem/n_cyt per voxel, published kinetics | energy-consistent |
   |---|---|---|---|
   | 1000 | 1038 nm | 52 | 922 |
   | 2831 | 616 nm | 71 | 1606 |
   | 7000 | 630 nm | 87 | 2410 |

   So the published kinetics hold ~20–25× less IRSp53 in the dome *at local
   equilibrium* than the energy that sets the shape implies. In practice uptake
   is limited by diffusion: switching to the energy-consistent rate
   (`rate_mode="thermo"`) increases N after 20 s by ~10 % at 1.4 µM and ~20 % at
   0.6 µM. The qualitative behaviour (formation threshold, merger, competition)
   is unchanged, but some of the quantitative results may shift.

   The energy-consistent rate law is
   `Kf = Kb · (V_mem/V_vox) · exp(−(μ_ex + μ0 + RT)/RT)`, where
   `V_mem = A·t / n_dome_voxels`. It is implemented as
   `ProtoSpine.binding_rate(mode="thermo")`.
5. **Temperature.** kT uses 300 K but RT = 2479 J/mol (298.15 K), and μ0 is
   converted with 0.593 kcal/mol (298.4 K): a 0.6 % mismatch. It is harmless,
   but should be one T.

`EnergyParams` / `mu_excess(mode="legacy"|"thermo")` keep both versions, so the
published figures stay reproducible while the consistent version can be tested.

### 1c. Other things found

* **Fig2 simulation code cannot run as committed.**
  `source_codes_Fig2/simulation_codes/totalEnergy.py` is the analytic/wave
  variant. `chemModel.py` there calls `totalEnergy.calc_mu0()` (needs an
  argument) and `totalEnergy.k_agg` (not defined), and `makeNewSpine.py` calls
  `total_energy(x, phitot, conc)`. The Fig 2D merger CSVs in `data/` use the
  Fig3 tag format (`CytConc_..._spine_spacing_...`), so they were produced with
  the Fig3 code.
* **Missing inputs:** `acc49_IR_v4_high_RT.g` (found at
  `~/homework/Vinu/2025/`) and `prot_wt.xml` (not found; the copy in
  moose-core/tests lacks most of the pool names) are not in the repo.
* **MOOSE 4 incompatibility:** rdesigneur now expects
  `chemDistrib = [[comptName, 'dend#', 'dend', '1', diffL]]`. The old
  `[['cm','dend#','install','1']]` fails with
  `ValueError: list.index(x): x not in list`. The kkit compartment must also be
  renamed `dend` to keep the `/model/chem/dend/...` paths.
* `source_codes_Fig5/tag.py` is a decompiled `.pyc` ("Source Generated with
  Decompyle++"), so the original source is lost. Its `calcTaper()` precedence
  differs from the other figures but has no effect, since big = small diameter.
* `Rac1.GDP` at the repo root is an empty untracked file (probably a stray shell
  redirect).
* With `trust-constr`, the optimiser evaluates infeasible points and raises
  `ValueError: array must not contain infs or NaNs` (e.g. N = 3000 from
  x0 = [0.5, 0.5, 0.5]). That is why `makeNewSpine.py` needs random restarts and
  a process `Pool`. For N ≲ 500 the minimum sits on the θ = 0.01 bound (flat
  dome, rm ≈ 10 µm). Spine existence is therefore decided by the 0.4 µM
  threshold, not by the energy.
* **The optimal shape does not depend on the bulk concentration.** c only
  enters as −RT·N·ln c, which is constant at fixed N, and φ at the optimum is
  ≈ 0.41 for every N tested. This matters for §6.

---------------------------------------------------------------------------

## 6. Numerical efficiency

The baseline is the original Fig3 code on a 10 s formation run (1.4 µM), which
took **617 s** wall-clock. The new code takes **1.7 s** (NumPy backend) or
**71 s** (MOOSE backend) and gives the same trajectory (< 1 %).

What made the difference, in order of payoff:

1. **Re-parameterise the shape optimisation.** Optimise over (φ, θ, rp)
   instead of (alength, θ, rp). The φ-branch constraint then becomes a box, so
   L-BFGS-B can replace trust-constr with a nonlinear constraint. There are no
   NaNs and no random restarts. Cold-start time per call drops from
   0.06–1.5 s to ~0.025 s, with the same minimum.
2. **Warm-start from the previous shape.** The shape changes slowly between
   0.2 s updates, so a warm start takes ~10 ms per spine per update.
3. **Stop iterating when the footprint is stable.** `essential_lists()` always
   runs 6 optimisations per spine per update (1 + 5 iterations). Stopping when
   the footprint stops changing gives 2.0 per spine per update (measured over
   the 65 s merger run).
4. **Drop the process Pool.** `multi_optimization()` creates a
   `multiprocessing.Pool` (a fork of a process holding the whole MOOSE model)
   for every batch of restarts. Use a `ThreadPoolExecutor` across spines, or
   nothing.
5. **Compute Kf once per shape update.** All inputs of the four MOOSE Functions
   (marker, Hmean, Sphi, memConc, cytConc) change only at shape updates, yet
   they were evaluated in 1000 voxels every 0.1 ms. Set Kf from Python per update
   (BufPool → `Function("x0")` → `setNumKf`, as in `MooseRD`).
6. **Use a larger chemical step.** Fig3–5 used chemDt = diffDt = 0.1 ms; 1 ms
   reproduces the trajectory to < 1 %.
7. **Don't build an electrical model in physics-only runs.** rdesigneur builds
   Na/K/NMDA/Ca channels even with `chemTurnOff=True`. `MooseRD` uses a bare
   CylMesh.
8. **Remove the I/O and Python loops.** Printing 1000-element vectors every
   50 ms, per-voxel Python loops (`init_geom_par`, `magic_diff`,
   `calc_volume_voxel`) and XML dumps every 50 ms all add up. Use NumPy
   slicing and `.npz`/HDF5 output.

Further steps, not yet implemented:

9. **Tabulate the shape once.** Because the optimal shape depends only on N (§1c),
   precompute θ*(N), rm*(N), rp*(N) and E*(N) on a log-spaced N grid (≈ 200
   points; estimated ~5 s once per parameter set at 25 ms per cold fit) and interpolate. A shape update then
   costs microseconds, and E*(N) also gives a principled dissolution criterion
   (E*(N) vs the flat state) to replace the ad hoc threshold. Recompute the table
   only when κ, κ̂, k_agg, μ0 or f_s change.
10. **Analytic gradients.** All terms are closed-form in (φ, θ, rp), so analytic
    gradients would remove 2/3 of the energy evaluations in L-BFGS-B. With
    item 9 this hardly matters.
11. **Coarser voxels.** 20 nm voxels give 1000 voxels on 20 µm, while the
    smallest dome is ~300 nm wide. 50 nm is probably adequate (check convergence).
    Alternatively, use 20 nm only near spines (a non-uniform CylMesh is not
    available in MOOSE; a NeuroMesh with short segments near spines would be).
12. **Parallelise across runs.** Parameter sweeps (`run_ph.sh`, `run_script.sh`)
    are embarrassingly parallel, so run one process per parameter set rather than
    parallelising within a run.
13. **MOOSE Ksolve.** In the MOOSE backend 91 % of the time (measured) is Ksolve/Dsolve
    for 1000 voxels × 5 pools at 1 ms. With only bind/unbind active, the stiff
    exchange could use the 'rk4' or 'lsoda' methods. Item 11 also applies.

---------------------------------------------------------------------------

## 7. Spine turnover via Rac1

The species the model calls "membrane IRSp53" is Rac1.GTP.IRSp53. In acc49 the
bulk "active IRSp53" (`cytosol`) is itself made by
`cyt_act_reac: Rac_GTP + IRSp53_dimer ⇌ cytosol`. At present the membrane form
only leaves by unbinding back to the active bulk form (`reacB`, Kb = 40/s), and
spines are removed by an ad hoc random deletion based on Tiam (Fig3/5
`makeNewSpine.py`). Two mechanistic options:

### 7.1  Rac1.GTP.IRSp53(mem) → inactive IRSp53 (bulk) + Rac1.GDP (bulk)

* **Implemented** as reaction `turn71` in both backends (`Turnover(k71=...)`,
  CLI `--k71`). It is first order, and per-voxel patternable so it can follow a
  local GAP.
* Biologically this is GAP-stimulated hydrolysis followed by dissociation. To
  make it GAP-dependent, replace the constant by a Michaelis–Menten enzyme with
  a RacGAP pool (MOOSE `MMenz`, substrate `membrane`, products `inactive` +
  `rac_gdp`). With `load_kkit_into(..., rename={"Rac_GDP": "rac_gdp"})`,
  released Rac1.GDP re-enters acc49's Rac cycle (tested).
* No change to the energy is needed. This is a non-equilibrium sink acting on
  N. The dome now needs a sustained supply, with steady state roughly
  N ≈ Kf·n_cyt / (Kb + k71), and after the input stops it decays with
  τ ≈ 1/k71 (once the local bulk is depleted).
* With k71 = 0.05/s and a 0.5/s activation source at 14–16 µm, N at 40 s drops
  from 8289 to 6089.

### 7.2  Rac1.GTP.IRSp53(mem) → Rac1.GDP.IRSp53(mem) → inactive IRSp53 + Rac1.GDP (bulk)

* **Implemented** as `hydro` (membrane → `mem_gdp`) and `release`
  (`mem_gdp` → `inactive` + `rac_gdp`); `Turnover(k_hydro, k_release, gdp_counts)`.
  `mem_gdp` does not diffuse and is redistributed with the dome like `membrane`.
* The open modelling question is whether the GDP complex still shapes the dome.
  The I-BAR is still bound, so the current default is `gdp_counts=True`: it
  counts toward N (and φ) for shape and potential, but cannot unbind back into
  the active pool. With k_hydro = 0.05/s and k_release = 0.2/s, N at 40 s is 6694
  (of which ~1300 are GDP-form).
* The rigorous version is a two-species dome energy:
  `E(N_T, N_D) = ... + A kT φsat [φ_T ln φ_T + φ_D ln φ_D + (1−φ) ln(1−φ)]`,
  with φ = φ_T + φ_D and possibly a weaker aggregation coefficient for the GDP
  form. Then
    - binding uses μ_T = ∂E/∂N_T (exchange with the active bulk);
    - release uses k_rel = k0·exp(+μ_D/RT), so crowded or curvature-mismatched
      domes shed GDP-form faster;
    - the shape optimisation is over (φ, θ, rp) at fixed N_T + N_D as now, with
      the extra entropy-of-mixing term.
  This takes one extra argument to `energy_terms` and one more potential, and
  `ProtoSpine` would carry `phitot_gdp`.
* Behaviour: 7.2 gives a spine a "memory". After Rac activation stops the dome
  persists for ~1/k_hydro + 1/k_release instead of decaying immediately. Spines
  in a burst of weaker activity then compete through their GTP-form fraction.
  This gives two parameters that can be fitted to spine lifetime distributions
  (Fig5 `track_life.py`).

In both options the dissolution criterion should become energetic rather than
random: dissolve a spine when its local total concentration falls below
threshold or when E*(N) of the dome exceeds the flat-membrane energy (from the
§6 table).

---------------------------------------------------------------------------

## 8. Re-coding as a MOOSE C++ class

### Split into two layers

**(a) `ProtoSpineEnergy` (header-only, no MOOSE dependency)**
* `struct Params` = `EnergyParams` (with derived quantities computed once).
* `double energy(double phi, double theta, double rp, double N, double c, Terms* t=nullptr)`
  in the (φ, θ, rp) parameterisation, plus an analytic gradient.
* `double muExcess(double H, double phi, Mode)`.
* `Shape optimize(double N, Shape warm)` using bounded quasi-Newton on 3
  variables (a ~150-line projected-BFGS, or LBFGSpp, which is header-only and
  MIT-licensed).
* `class ShapeTable` with log-N grid splines of θ*, rm*, rp*, E*. This is built
  lazily and invalidated when Params change, so most updates are a table
  lookup (§6.9).
* Unit tests against `<pkg>/tests/test_energy.py` values.

**(b) MOOSE class `ProtoSpineManager`** (one object per dendritic compartment)

```
class ProtoSpineManager {
  // ValueFinfos (parameters)
  double kappa, kappaHat, fs, Cp, phisat, thickness, mu0, kAgg, kAgg2, T;
  double Kb, threshold, shapeDt, memMin; unsigned int nIter; string rateMode;
  // ValueFinfos (wiring)
  Id compartment;      // CylMesh / NeuroMesh
  Id cytosol, membrane, memGdp;   // Pools in that compartment
  Id bindReac;         // Reac whose numKf is set per voxel
  // ReadOnly vectors (one entry per spine)
  vector<double> location, N, phi, rm, theta, rp, height, energy;
  unsigned int numSpines;
  // DestFinfos
  process(e, p), reinit(e, p);             // on a clock tick at shapeDt
  addSeed(double x, double width, double theta);
  // SrcFinfos
  spineCreated(double x), spineMerged(double x), spineDissolved(double x);
  spineShape(vector<double>)               // e.g. to drive rdesigneur spine geometry
};
```

* **Reading pools.** For each voxel `i`, use `Field<double>::get(ObjId(pool, i), "n")`.
  Better, take a pointer to the Stoich's `KsolveBase` and call
  `getN(Eref(pool.element(), i))` in a loop, or add a vector accessor to
  `KsolveBase`. Shape updates are every 0.2 s, so this is not hot.
* **Setting per-voxel rates.** Per-voxel `numKf` already works when a
  Function sends `setNumKf` to voxel i (verified from Python). In C++ the same
  effect should come from calling the Reac's `setNumKf` on `Eref(reac, i)`
  (`ZombieReac::vSetNumKf`; check this in the Stoich code), which removes the
  BufPool+Function trick. Uniform rates (Kb, turnover) stay ordinary Reac fields.
* **Redistribution (magic_diff).** Write `n` back to the dome voxels through the
  same accessor. Do this right after the shape update in `process` and before
  the next Ksolve step, using clock-tick ordering (Manager on a tick after
  ksolve/dsolve, e.g. tick 19).
* **Merging/creation** are pure bookkeeping inside the Manager. The SrcFinfos
  let rdesigneur add or remove electrical spines (`SpineMesh`) when a
  proto-spine matures.
* **Threads.** Spines are independent within an update, so use the same thread
  pool that Ksolve uses.
* **Python.** rdesigneur gets a `protoSpineDistrib = [['dend#', paramsDict]]`
  entry. `<pkg>/dendrite.py` becomes a thin wrapper, and the NumPy backend
  stays as the reference implementation for tests.

Migration order: port (a) with tests, then wrap (a) in a Python extension
(pybind11) and swap it into `energy.py` (a quick win), then implement (b),
then run `tests/test_dendrite.py` against the C++ Manager.
