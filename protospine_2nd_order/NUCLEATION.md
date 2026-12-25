# Nucleation, survival and turnover of proto-spines in the second-order model

Estimate made on 2026-12-11 with the `v2` parameter set (k̂ = 120 kT,
k_agg = −100, k_agg2 = 50, μ0 = −4.5 kcal/mol = −7.55 kT, phisat = 1 dimer per
50 nm², Kb = 40 /s, dendrite diameter 1 µm, bulk D = 0.4 µm²/s). All counts
are IRSp53 dimers, and concentrations are of active dimers.

Sections 1–5 deal with how a proto-spine forms (nucleation); section 5
describes how it is implemented in the driver. Section 6 asks how
long a formed spine survives when the bulk concentration drops, without
turnover; section 7 adds the turnover options 7.1 and 7.2 of NOTES.md and
their effect on survival and on nucleation. Section 9 asks what happens if GTP
hydrolysis also weakens the aggregation or the membrane affinity of IRSp53,
and how that changes disassembly. Turnover rates used as examples
are those of NOTES.md §7 (k71 = 0.05 /s; k_hydro = 0.05 /s,
k_release = 0.2 /s); they are illustrative, not fitted.

## Terms and symbols

Names in `code font` are the identifiers used in the `protospine_2nd_order`
package.

**Model and geometry**

| Term | Meaning |
|---|---|
| dimer | The counting unit. One IRSp53 dimer binds the membrane through two Cdc42 molecules; Cdc42 is assumed abundant, so binding is pseudo-first order in the dimer. |
| first-order / second-order model | First order: the published model (`protospine_1st_order`). Second order: this package, with per-dimer counting and the corrected energy and rate law (see README.md). |
| `v2` | The parameter set of the revised paper (main @ d590f4f): k̂ = 120 kT, k_agg = −100. Values fitted to the first-order model. |
| bulk | The cytosol of the dendrite. |
| c | Bulk concentration of active IRSp53 dimers. Given in µM in the text and tables; the code uses mM (= mol/m³). |
| dome | The spherical cap of a proto-spine, with radius rm and half-angle θ. |
| rm | Radius of curvature of the dome's spherical cap (nm in the tables). Large rm means a nearly flat cap. |
| θ (`theta`) | Half-angle of the dome's spherical cap, in radians, bounded to 0.01–1.5 by the optimiser. θ = 0.01 is essentially flat; θ = 1.5 is close to a hemisphere (π/2 ≈ 1.57). |
| saddle | The toroidal neck joining the dome to the dendrite surface. |
| rp | Radius of curvature of the saddle (neck) torus (nm in the tables), bounded to 1 nm–5 µm by the optimiser. |
| area | Area of the dome cap, 2π rm² (1 − cos θ). |
| flat patch | A dense cluster of bound dimers with negligible curvature (θ at its lower bound of 0.01). |
| H | Mean curvature of the dome, 1/rm. |
| Cp | Spontaneous curvature of the IRSp53 I-BAR dimer, 1/(20 nm). |
| mismatch | The energy cost of membrane curvature H differing from Cp, ½k̂(N/phisat)(H − Cp)². A flat patch pays its maximum value. |
| k̂ (`khat_kT`) | Curvature-mismatch rigidity, in kT (120 in `v2`). |
| N (`phitot`) | Number of membrane-bound dimers in one dome or cluster. |
| phisat | Saturating areal density, dimers per m² (1 per 50 nm²). |
| φ (`phi`) | Areal fraction occupied, φ = N/(area · phisat), between 0 and 1. |
| thickness | Thickness of the membrane-bound layer used to turn surface density into concentration, 5 nm. |
| NA | Avogadro's number, 6.022 × 10²³ /mol. |
| c_sat (`c_sat`) | Concentration in the membrane layer at φ = 1: phisat/(NA · thickness) = 6.64 mM. |
| memConc (`mem_conc`) | Dimer concentration in the 5 nm membrane layer under a dome, φ · c_sat. |
| k_agg, k_agg2 | Aggregation coefficients. The aggregation energy is area · kT · phisat · (φ + ½k_agg φ² + k_agg2 φ³), with k_agg2 = −k_agg/2. |
| cohesive energy | The aggregation energy per bound dimer, kT(1 + ½k_agg φ + k_agg2 φ²); about −11.5 kT at φ = 0.47. |
| kT | Thermal energy at 300 K, about 4.14 × 10⁻²¹ J. RT per molecule equals kT in this package. All energies below are in kT unless stated. Units in table headings: kT for energies, µM for c, nm for lengths, 1/s/µm for rates. |
| μ0 (`mu0`) | Standard free energy of moving a dimer from bulk into the membrane layer at equal concentration (−4.5 kcal/mol = −7.55 kT). |
| partition term | The part of E that depends on c: (μ0 + kT ln(c_sat/c)) · N, the free energy of taking N dimers out of the bulk. |
| E(N, c) | Total free energy of a proto-spine of N dimers at bulk concentration c and a given shape, relative to a bare dendrite with those N dimers in the bulk (`total_energy_kT`). |
| μ | Chemical potential of a bound dimer, i.e. dE/dN. In section 2, μ(φ) is its dependence on φ for a uniform (dilute) state, keeping only the terms that vary with φ. |
| dE/dN (`chem_potential`) | Free-energy change for moving one more dimer from the bulk into a dome of fixed shape. Negative means binding is favourable. |

**Kinetics and simulation**

| Term | Meaning |
|---|---|
| Kb | Unbinding rate constant, 40 /s. Each membrane dimer unbinds at this rate. |
| Kf | Binding rate constant per voxel (`binding_rate`), Kf = Kb · (v_mem/V) · exp(−μ_mod/kT). |
| forward rate | Rate of binding from the bulk, Kf · c per voxel. |
| μ_mod (`mu_modifier`) | The part of dE/dN not supplied by mass action: dE/dN = kT ln(memConc/c) + μ_mod. It is finite as φ → 0. |
| voxel, V, v_mem | The dendrite is split into 20 nm voxels of volume V. v_mem is the membrane-layer volume of a dome divided by its number of voxels. |
| m | Membrane-bound dimers in a voxel, stored per voxel volume V. |
| Nernst term | The term RT ln(memConc/c) that the published code put into the rate modifier in addition to mass action, so that it was counted twice. |
| seed (`SpineSeed`, dummy spine) | A flat starting dome, 0.5 µm wide, placed at a fixed time and position by the driver. |
| shape update | The driver step, every 0.2–0.25 s, that finds domes from the bound dimers, re-optimises their shapes and resets Kf. |
| x, t | Position along the dendrite and time. |
| `mem_min` | Detection floor: voxels with fewer than 0.1 bound dimers are not counted as part of a dome. |
| dilute state, dense state | Dilute: bound dimers spread thinly and uniformly, φ ≪ 0.01. Dense: an aggregated patch or dome, φ ≈ 0.47–0.5. |
| φ_eq | Equilibrium φ of a dilute (uniform, unaggregated) state under a flat seed. |
| spinodal, φ_s | The φ below which the dilute uniform state is locally stable (dμ/dφ > 0); φ_s ≈ 1/\|k_agg\| ≈ 0.01. |
| mean-field | Treating each dimer as if surrounded by the average density φ. The aggregation term is mean-field, so it ignores cluster edges. |

**Nucleation**

| Term | Meaning |
|---|---|
| G(N) | The lowest E(N, c) over all shapes (φ, θ, rp): the free energy of the best cluster of N dimers. |
| barrier | A maximum of G(N) that a growing cluster must cross. The energy as written has none. |
| Δμ, \|Δμ\| | Free-energy change per dimer for adding to a large flat patch, from the slope dG/dN. \|Δμ\| is the driving force: 4.01 kT at 0.8 µM, changing as ln(c/0.8 µM). |
| ε (`edge_kT`, proposed) | Edge energy: extra cost per dimer on the perimeter of a cluster, from its missing neighbours. Not part of the current energy. |
| edge sites | Number of dimers on the perimeter of a compact disc of N dimers, about 2√(πN). |
| ΔG(N) | Cluster free energy including the edge cost, −\|Δμ\|N + ε · 2√(πN). |
| N* | Critical size: the N at which ΔG(N) is maximal. Smaller clusters tend to dissolve; larger ones tend to grow. |
| ΔG* | Barrier height, ΔG(N*). |
| ΔG''(N*) | Curvature of ΔG(N) at its maximum. |
| Z | Zeldovich factor: the probability that a cluster at N* goes on to grow rather than shrink, from ΔG''(N*). |
| f* | Attachment rate of dimers to a critical cluster, taken as Kb · N* (equal to its unbinding rate). |
| n_sites | Independent nucleation sites per µm of dendrite: membrane area per µm (3.14 µm²) divided by the area per dimer in a dense patch (106 nm²), about 3 × 10⁴. |
| J | Nucleation rate per µm of dendrite per second, Z · f* · n_sites · exp(−ΔG*/kT). |
| waiting time | Mean time to the first nucleation on a 20 µm dendrite, 1/(20 J). |
| CNT | Classical nucleation theory, the framework of section 3. |
| Poisson process | Events occurring independently at random with a given rate; used for random nucleation in the driver. |
| existence rule | The driver's test for keeping a dome (section 5): at least `n_floor` dimers, and, if flat, at least N*(c_far). |
| c_far | Highest bulk concentration within `far_distance` (2 µm) beyond a dome's saddle; the driver's estimate of c∞. |
| `n_floor`, `theta_flat`, `far_distance` | Existence-rule settings of `Nucleation`: 1 dimer, θ = 0.1, 2 µm. |

**Survival and turnover**

| Term | Meaning |
|---|---|
| c* | Bulk concentration at which a dome of N dimers is in equilibrium, dE/dN = 0. Below c* it loses dimers; above it, it gains them. |
| c∞ | Bulk active concentration far from any spine, as set by upstream signalling. |
| c_loc | Bulk concentration right next to a spine. |
| turnover | Irreversible removal of bound dimers by GTP hydrolysis on the partner GTPase (Rac1 in NOTES.md; Cdc42 in the second-order model). Not part of the energy; it drives the system out of equilibrium. |
| inactive IRSp53 | Dimers in the bulk that cannot bind the membrane until re-activated. Turnover returns dimers to this pool. |
| 7.1, k71 (`Turnover.k71`) | Option 7.1: bound GTPase·IRSp53 → inactive IRSp53 + GTPase·GDP, in one first-order step at rate k71 per bound dimer. |
| 7.2, k_hydro, k_release (`Turnover.k_hydro`, `Turnover.k_release`) | Option 7.2: two steps. Hydrolysis on the membrane (rate k_hydro) makes a GDP form that stays in the dome but can no longer unbind back to the active bulk; it is then released (rate k_release) as inactive IRSp53. |
| N_T, N_D | Option 7.2: numbers of GTP-form and GDP-form dimers in a dome. |
| `gdp_counts` | Option 7.2 setting (default True): the GDP form still counts toward N and φ, i.e. it still shapes the dome. |
| k_eff | Effective removal rate per bound dimer: k71 for 7.1; 1/(1/k_hydro + 1/k_release) for 7.2 with `gdp_counts` True. 1/k_eff is the mean time a dimer spends in the dome before removal. |
| activation, k_a | Conversion of inactive to active IRSp53 by upstream signalling (`activate` reaction). |
| deactivation, k_d | Basal conversion of active bulk IRSp53 back to inactive (`deact` reaction), rate k_d per dimer. Sets how far an active dimer diffuses before it is lost. |
| λ | Diffusion length of active IRSp53 in the bulk, √(D/k_d). |
| D | Diffusion coefficient of IRSp53 in the bulk, 0.4 µm²/s. |
| A | Cross-sectional area of the dendrite, π (0.5 µm)² = 0.785 µm². |
| F | Supply: rate at which active dimers reach a spine by diffusion, dimers/s. |
| sink | A spine that binds every active dimer reaching it, so that c_loc ≪ c∞. |
| N_ss | Steady-state size of a spine with turnover, where supply F equals removal k_eff · N. |
| depletion zone | The region around a spine where the bulk is drawn down, c(x) = c∞ (1 − e^{−\|x\|/λ}), x measured from the spine. |
| t_half | Time for a spine to go halfway from its old size to its new steady size after a change in c∞. |
| c_loss | The c∞ below which a spine with turnover cannot be maintained (N_ss < N*). |

**Effects of hydrolysis (section 9)**

| Term | Meaning |
|---|---|
| GTP form, GDP form | Bound dimers before and after GTP hydrolysis on their GTPase partner (option 7.2). Numbers N_T and N_D. |
| f | GDP fraction of a dome, N_D/(N_T + N_D). |
| φ_T, φ_D | Areal fractions of the GTP and GDP forms; φ = φ_T + φ_D. |
| α | Relative aggregation strength of the GDP form: 1 = unchanged by hydrolysis, 0 = no aggregation. Axis (a). |
| φ_a | Aggregating fraction, φ_T + α φ_D, which replaces φ in the aggregation terms of E. |
| μ0_D, δμ0 | Binding free energy of the GDP form, and its loss of membrane affinity δμ0 = μ0_D − μ0 (kT; positive = weaker binding). Axis (b). |
| μ_T | dE/dN_T of the GTP form at the optimal shape, including the partition term. Negative: fresh GTP-form dimers still bind. |
| μ_mod,D | The GDP form's equivalent of μ_mod: mismatch + crowding −kT ln(1 − φ) + its aggregation, without the ideal ln φ_D term. |
| dD | μ_mod,D in the dome minus μ_mod,D of an isolated GDP dimer on flat membrane (kT). Negative: the dome holds GDP dimers more tightly. |
| k_r | Release rate of a GDP-form dimer, Kb · e^{δμ0} · e^{dD}. Replaces the constant k_release of section 7. |
| f_ss | Steady GDP fraction with supply, from f/(1 − f) = k_hydro/k_r(f). |
| collapse | The optimal shape switching from a dome to a flat, dilute layer (φ < 0.05, μ_T > 0); the spine disappears. |
| frozen scaffold | Regime in which the GDP form keeps its cohesion and affinity, accumulates, and is released only over hours. |

## 1. Why the second-order model needs a nucleation step

In `tests/test_dendrite.py::test_formation_gives_one_dome`, no dome forms at
0.8 µM.

* The fixed seed is a flat dome 0.5 µm wide (θ = 0.2, rm ≈ 1.26 µm) holding one
  dimer, so φ ≈ 0. Its rate modifier is μ_mod = +0.69 kT: the mismatch cost of
  +7.26 kT almost cancels μ0 = −7.55 kT. This gives Kf = 0.049 /s against
  Kb = 40 /s.
* Within 0.2 s the seed reaches its equilibrium of about 0.24 dimers in total
  (0.009 per voxel). That is below the detection floor `mem_min` = 0.1 dimer
  per voxel, so the seed is dropped at the first shape update.
* In the published (first-order) code the forward rate goes as c²/m, because
  the Nernst term is counted twice. An empty seed (m → 0) therefore loads
  almost instantly. With that artefact removed, the model needs an explicit way
  to get from the dilute state to the dense state.

Once formed, a dome grows. Optimised domes with N = 300–3000 at 0.4–8 µM all
sit at φ ≈ 0.49 with dE/dN between −3.8 and −7.5 kT.

## 2. The energy functional itself has no barrier

G(N) = min over shape of E(N, c), minimised over φ ∈ (0, 1), θ ∈ [0.01, 1.5]
and rp ∈ [1 nm, 5 µm] from 84 starting points per N. At c = 0.8 µM:

| N (dimers) | G (kT) | φ | θ | rm (nm) | rp (nm) |
|---|---|---|---|---|---|
| 1 | −0.7 | 0.477 | 0.01 | 578 | 6 |
| 4 | −13.0 | 0.474 | 0.01 | 1159 | 11 |
| 8 | −29.3 | 0.473 | 0.01 | 1640 | 16 |
| 14 | −53.4 | 0.473 | 0.01 | 2171 | 21 |
| 27 | −105.5 | 0.472 | 0.01 | 3016 | 30 |
| 49 | −193.4 | 0.472 | 0.01 | 4064 | 40 |
| 92 | −373.7 | 0.481 | 0.18 | 311 | 43 |
| 169 | −733.7 | 0.489 | 0.47 | 160 | 44 |
| 314 | −1467.3 | 0.495 | 0.92 | 113 | 46 |
| 581 | −2896.4 | 0.498 | 1.50 | 100 | 48 |
| 1075 | −5410.7 | 0.493 | 1.50 | 137 | 61 |
| 1990 | −9763.2 | 0.489 | 1.50 | 187 | 74 |

* G decreases from the first dimer on. Up to about 50 dimers the optimum is a
  compact flat patch (θ at its lower bound) at φ ≈ 0.47, with
  dG/dN = −4.01 kT per dimer. This slope includes the mismatch penalty that a
  flat patch pays. The dome rises from about 90 dimers and reaches θ = 1.5 by
  about 580.
* The reason is that the aggregation term is mean-field. It gives every dimer
  the full cohesive energy at density φ, kT(1 + ½k_agg φ + k_agg2 φ²) ≈ −11.5 kT
  per dimer at φ = 0.47, even in a 1-dimer "patch". Nothing penalises the edge
  of a small cluster.
* The simulation still stalls because it represents membrane IRSp53 as a
  uniform density per voxel, and in that description the dilute state is
  locally stable:

      μ(φ) ∝ ln φ − ln(1−φ) + k_agg φ + 3 k_agg2 φ²
      dμ/dφ = 1/φ + 1/(1−φ) + k_agg + 6 k_agg2 φ

  dμ/dφ > 0 for φ < φ_s ≈ 1/|k_agg| ≈ 0.01 (the spinodal). The dilute
  equilibrium under a flat seed is φ_eq = (c/c_sat)·exp(−μ_mod/kT)
  ≈ (0.8 µM / 6.64 mM)·e^{−0.69} ≈ 6 × 10⁻⁵, about 170 times below the
  spinodal. A uniform fluctuation of that size over a whole voxel never
  happens. The real barrier is local, set by the edge of a small cluster, and
  the energy has no term for it.

## 3. Rate estimate with an edge energy (classical 2-D nucleation)

Add an edge cost ε per dimer on the perimeter of a compact patch. For a disc of
N dimers there are about 2√(πN) edge sites, so

    ΔG(N)  = −|Δμ| N + ε · 2√(πN)
    N*     = π ε² / |Δμ|²               (critical size)
    ΔG*    = π ε² / |Δμ|                (barrier)
    Z      = sqrt( −ΔG''(N*) / 2π )     (Zeldovich factor), ΔG'' = −ε√π / (2 N*^{3/2})
    f*     = Kb · N*                    (attachment rate at N* = unbinding rate of its N* dimers)
    J      = Z · f* · n_sites · exp(−ΔG*/kT)          per µm of dendrite

* |Δμ| = 4.01 kT + ln(c / 0.8 µM). This is the flat-patch slope of G(N) from
  section 2. Only the partition term depends on c.
* n_sites = dendrite membrane area per µm ÷ area per dimer in the dense patch
  = (π · 1 µm · 1 µm) / (1/(0.473 · phisat)) = 3.14 µm² / 106 nm²
  ≈ 3.0 × 10⁴ per µm.
* The natural lattice estimate for ε is half the cohesive energy,
  11.5 / 2 = 5.75 kT, since an edge dimer loses about half its bonds.

Mean waiting time for one nucleation event on a 20 µm dendrite, 1/(20 J):

| ε per edge dimer | 0.2 µM | 0.4 µM | 0.8 µM | 1.4 µM | 4 µM |
|---|---|---|---|---|---|
| 3 kT | 2 ms | 0.3 ms | 0.07 ms | 0.03 ms | 0.01 ms |
| 4.5 kT | 17 min | 7 s | 0.3 s | 0.04 s | 4 ms |
| **5.75 kT** | 120 yr | 12 days | **1.4 h** | 4 min | 4 s |

Details for each case (J per µm of dendrite):

| ε (kT) | c (µM) | \|Δμ\| (kT) | N* | ΔG* (kT) | J (1/s/µm) |
|---|---|---|---|---|---|
| 3.00 | 0.2 | 2.62 | 4.1 | 10.8 | 2.3e+01 |
| 3.00 | 0.4 | 3.32 | 2.6 | 8.5 | 1.9e+02 |
| 3.00 | 0.8 | 4.01 | 1.8 | 7.1 | 7.7e+02 |
| 3.00 | 1.4 | 4.57 | 1.4 | 6.2 | 1.7e+03 |
| 3.00 | 4.0 | 5.62 | 0.9 | 5.0 | 4.9e+03 |
| 4.50 | 0.2 | 2.62 | 9.2 | 24.2 | 4.9e-05 |
| 4.50 | 0.4 | 3.32 | 5.8 | 19.2 | 6.9e-03 |
| 4.50 | 0.8 | 4.01 | 4.0 | 15.9 | 1.7e-01 |
| 4.50 | 1.4 | 4.57 | 3.0 | 13.9 | 1.1e+00 |
| 4.50 | 4.0 | 5.62 | 2.0 | 11.3 | 1.4e+01 |
| 5.75 | 0.2 | 2.62 | 15.1 | 39.6 | 1.4e-11 |
| 5.75 | 0.4 | 3.32 | 9.4 | 31.3 | 4.7e-08 |
| 5.75 | 0.8 | 4.01 | 6.5 | 25.9 | 9.6e-06 |
| 5.75 | 1.4 | 4.57 | 5.0 | 22.7 | 2.2e-04 |
| 5.75 | 4.0 | 5.62 | 3.3 | 18.5 | 1.4e-02 |

## 4. Interpretation and caveats

* **ε controls everything.** Over ε = 3–6 kT the predicted rate goes from
  "nucleates everywhere at once" to "never". ε therefore has to be treated as
  a parameter. The most direct way to fix it is to fit an observed proto-spine
  formation rate (events per µm per minute).
* **The threshold is steep.** ΔG* ∝ 1/|Δμ|, and |Δμ| varies only as ln c. Near
  ε ≈ 5–6 kT, a few-fold change in active IRSp53 changes the rate by orders of
  magnitude. Formation then has a threshold-like dependence on concentration,
  consistent with the paper's picture.
* **The critical nucleus is tiny and flat.** It is a flat patch of 2–15 dimers,
  not a dome; curvature only develops above about 90 dimers. At this size
  classical nucleation theory is semi-quantitative only.
* **The prefactor is uncertain.** It is uncertain by 1–2 orders of magnitude,
  equivalent to a few kT in ΔG* or a small shift in ε. The exponential term
  dominates.
* **No lateral diffusion.** Bound dimers are assumed not to diffuse in the
  membrane, as in the current model; growth is only by binding from the bulk.
  Lateral diffusion would add a faster 2-D pathway.
* **Cdc42 is taken as abundant and uniform** (absorbed into Kb). If it were
  limiting, |Δμ| would fall as clusters deplete it.

## 5. Nucleation in the driver (implemented)

Code: `nucleation.py` (`Nucleation`, `NucleationModel`) and
`Dendrite.nucleate()` in `dendrite.py`; tests in `tests/test_nucleation.py`.

* **Driving force.** |Δμ(c)| is the free energy per dimer of a large flat patch
  lying on the dendrite, minimised over φ in closed form (it is intensive, and
  c enters only through the partition term, so the minimum is found once and
  shifted by kT ln c). The patch takes the dendrite's mean curvature
  1/dia = 10⁶ /m in the mismatch term. This gives Δμ = −4.11 kT at 0.8 µM and
  φ_flat = 0.474, 0.1 kT more favourable than the −4.01 kT slope of section 2,
  whose "flat" patch was a slightly curved cap. Rates are correspondingly a
  little higher than in section 3: at ε = 5.75 kT and 0.8 µM the waiting time
  on a 20 µm dendrite is 67 min instead of 1.4 h.
* **Rate.** j(c) = Z · Kb N* · (φ_flat phisat) · e^{−ΔG*/kT} nuclei per m² per s,
  with N*, ΔG* and Z as in section 3. Where classical theory would give
  N* < 1, N* is set to 1 (attachment-limited); where |Δμ| ≤ 0 the rate is 0.
* **Stochastic events** (`Nucleation(stochastic=True)`). Before each 0.05 s
  step, every voxel nucleates with probability 1 − exp(−j(c_vox)·π·dia·Δx·dt),
  using that voxel's bulk concentration. Voxels within `exclusion` (0.1 µm) of
  an existing dome's saddle are skipped; events in one step are processed in
  random order and re-checked against nuclei just made.
* **Nucleus.** A new spine starts with ceil(N*) + `extra` dimers (3 by default),
  so that it begins on the growing side of the barrier. The dimers are taken
  from the bulk, nearest voxels first, and placed on the membrane in the event's
  voxel, so IRSp53 is conserved exactly. Its shape is optimised at once (a flat
  patch about 36 nm across), and the usual shape updates take over.
* **Fixed seeds.** `SpineSeed` entries are now nucleation events at a given
  time and place, with the same nucleus. This is what makes the `formation`,
  `merger` and `competition` presets form spines in the second-order model.
  The old flat dummy seed remains as `Dendrite.add_spine()` but is not used.
* **Existence rule** (`Nucleation(existence=True)`, the default), applied at
  every shape update after shapes and merges are settled:
  1. **Floor:** any dome with N < `n_floor` (1 dimer) is dissolved.
  2. **Critical size:** a *flat* dome (θ < `theta_flat` = 0.1) is dissolved
     if N < N*(c_far). c_far is the highest bulk concentration within
     `far_distance` (2 µm) beyond the dome's saddle on either side: the bulk
     outside the dome's own depleted neighbourhood, standing in for c∞
     (section 7c). N* is infinite, so the patch dissolves, if c_far gives no
     driving force.

  A dissolved dome's bound dimers return to the bulk in the voxels it covered
  (GTP form to `cytosol`, GDP form to `inactive`), so IRSp53 is conserved.
  Each removal is recorded in `Dendrite.dissolution_log` (time, location, N,
  θ, c_far, N*, reason).

  *Why only flat domes are tested against N\*.* The flat-patch driving force
  Δμ(c) = −4.11 kT + kT ln(0.8 µM/c) vanishes at c ≈ 13 nM, but a curved
  1000-dimer dome is stable down to its own c* ≈ 5.6 nM (section 6). Without
  turnover a spine draws the bulk down towards ~6 nM and coexists with it;
  testing curved domes against N* would delete such stable spines. The edge
  energy is a correction for small flat clusters, whose mean-field
  aggregation overcounts cohesion; a curved dome's rim is already described by
  the saddle terms of the energy. A curved dome that shrinks flattens before
  it becomes small (θ falls below 0.1 between about 90 and 70 dimers), so it is
  still tested.

  The previous detection-only behaviour (domes kept while any voxel holds
  > `mem_min` = 0.1 dimer and the local total IRSp53 exceeds `threshold`)
  let a small dome persist down to 0.1–0.3 dimers, and `threshold`, which
  counts bulk as well as membrane, never removed anything while the bulk was
  above about 0.1 µM. `mem_min` and `threshold` are still used, but only to
  detect domes.

  Checks (`tests/test_nucleation.py`): a 0.5-dimer dome is removed by the
  floor; at 0.4 µM a flat patch of 0.5 N* is removed and one of 1.5 N* kept;
  a 1000-dimer curved dome is kept at c_far = 8 nM, where a flat patch has no
  driving force; and a dome whose supply is cut (k71 = 1 /s, bulk emptied)
  decays from 900 dimers and is dissolved at 5.3 s, at 70 dimers, once it has
  flattened. The formation, merger and stochastic presets remove nothing.
* **Interface.** `run_one(..., edge_kT=5.75, stochastic=None, rng_seed=None,
  nuc_extra=3)`; on the command line `--edge`, `--stochastic`, `--rng-seed`,
  `--nuc-extra`, and the preset `stochastic` (no fixed seeds, random
  nucleation, 0.8/1.4/4 µM for `v2`). `Dendrite.nucleation_log` records every
  attempt (time, location, concentration, nucleus size, kind, success).

First runs (v2, 20 µm, `rng_seed` = 1):

| ε (kT) | c (µM) | Run | Expected events (bulk undepleted) | Nuclei |
|---|---|---|---|---|
| 4.5 | 0.8 | 5 s | about 17 | 9 (8 of them in the first 1.3 s) |
| 5.75 | 4.0 | 10 s | about 3 | 3 |
| 8.0 | 0.8 | 5 s | 0 | 0 |

The shortfall at ε = 4.5 kT is the depletion of section 7d: once the first
spines start growing they draw down the bulk, and nucleation near them stops.
A fixed seed at 0.8 µM (10-dimer nucleus at t = 1 s) grows to 1686 dimers by
t = 10 s.

## 6. Survival of a formed spine without turnover

Take a dome formed at N = 1000 dimers at 0.8 µM: φ = 0.49, rm = 132 nm,
θ = 1.50, rp = 60 nm, height 178 nm. Its optimal shape depends only on N; a
change in c only shifts the partition term, so

    dE/dN(N, c) = dE/dN(N, 0.8 µM) + kT ln(0.8 µM / c)

The dome loses dimers only where dE/dN > 0. Without an edge energy, the
optimal cluster has dE/dN < 0 at every size from N = 1000 down to N = 1; the
least favourable is a flat patch of about 45 dimers.

| c (µM) | dE/dN at N = 1000 (kT) | dE/dN at N ≈ 45 (kT) |
|---|---|---|
| 0.8 | −4.96 | −3.99 |
| 0.7 | −4.83 | −3.85 |
| 0.6 | −4.68 | −3.70 |
| 0.5 | −4.49 | −3.52 |
| 0.4 | −4.27 | −3.30 |
| 0.3 | −3.98 | −3.01 |
| 0.2 | −3.58 | −2.60 |
| 0.1 | −2.88 | −1.91 |

* c* is 5.6 nM for N = 1000 and 14.8 nM for the least favourable size. Every
  concentration in the table is far above c*, so **without turnover the spine
  survives indefinitely** and keeps growing, slowly at 0.1 µM. With a finite
  bulk pool it grows until the bulk is drawn down to about c*, and then
  coexists with it: the spine behaves like a condensed phase.
* Random dissolution would mean climbing several thousand kT (G(1000) is about
  −2900 kT even at 0.1 µM). The edge energy of section 3 adds only
  ε√π/√N ≈ 0.3 kT per dimer at N = 1000 (ε = 5.75 kT) and does not change this.
* The driver's existence `threshold` (0.1 µM of total local IRSp53) would not
  remove it either: a 1000-dimer dome over 14 voxels holds about 8 µM.
* If c∞ falls below c*, the dome dissolves, but slowly: each released dimer
  raises c_loc back towards c*, so loss is limited by released dimers
  diffusing away and being deactivated, at about 2·A·NA·c*·√(D k_d)
  ≈ 0.3–3 dimers/s for k_d = 0.01–1 /s. A 1000-dimer dome would take
  roughly 5–50 min.

## 7. Turnover

The turnover options of NOTES.md §7 are implemented in the driver
(`Turnover(k71, k_hydro, k_release, gdp_counts)`). Their theory carries over to
the second-order model unchanged, because turnover is not part of the energy:
it removes bound dimers irreversibly and returns them to the inactive bulk
pool.

### 7a. Turnover does not change the stability of a dome

By detailed balance with the energy-derived rate law, binding into a dome is
Kb·N·exp(−dE/dN / kT) and unbinding is Kb·N. With turnover at k_eff,

    dN/dt = Kb·N·( exp(−dE/dN / kT) − 1 ) − k_eff·N

The dome is in balance at dE/dN = −kT ln(1 + k_eff/Kb) ≈ −(k_eff/Kb) kT,
which is −0.001 kT for k_eff = 0.05 /s. Turnover is therefore far too slow to
affect a dome energetically. Its effect is that the dome becomes a permanent
sink: binding is so fast that the dome draws c_loc down to about c* (nM) and
holds it there. (For the N = 1000 dome, Kf ≈ 5 × 10⁴ /s per voxel, against
diffusion across a voxel at D/(20 nm)² = 10³ /s.) The spine's size is then
set by how fast active dimers reach it.

### 7b. Supply and steady size

With activation keeping the bulk at c∞ far away and deactivation at k_d, the
steady bulk profile around a sink is c(x) = c∞ (1 − e^{−|x|/λ}), λ = √(D/k_d),
and the supply from both sides is

    F    = 2 · A · NA · c∞ · √(D k_d)
    N_ss = F / k_eff

On a 1 µm dendrite the bulk holds 473 dimers per µm per µM of c∞
(378 per µm at 0.8 µM). At c∞ = 0.8 µM:

| k_d (/s) | λ (µm) | F (dimers/s) | N_ss, 7.1 (k71 = 0.05 /s) | N_ss, 7.2 (k_eff = 0.04 /s) |
|---|---|---|---|---|
| 0.01 | 6.3 | 48 | 957 | 1197 |
| 0.1 | 2.0 | 151 | 3027 | 3784 |
| 1 | 0.63 | 479 | 9572 | 11965 |

* For 7.2 with `gdp_counts` True, the dome holds both forms in the ratio
  N_D/N_T = k_hydro/k_release (0.25 here), so the total is
  F·(1/k_hydro + 1/k_release). With `gdp_counts` False only N_T = F/k_hydro
  shapes the dome.
* k_d = 0.01 /s with the example turnover rates gives a spine of about 1000
  dimers at 0.8 µM, the case of section 6.
* Turnover returns dimers to the inactive pool near the spine. If they are
  re-activated before diffusing away, the supply is larger than F; the
  formula assumes the inactive pool behaves as a large reservoir.

### 7c. Survival after a drop in concentration

Since N_ss ∝ c∞, a spine at N = 1000 at 0.8 µM relaxes to
N_ss(c) = 1000 · c/0.8 µM when c∞ drops. It is lost only if N_ss falls below
the critical size N*(c∞) of section 3. That is the right criterion: a cluster
smaller than N*(c∞) cannot hold together even if the bulk next to it were at
c∞, because its edge cost per dimer, ε√π/√N, exceeds the driving force |Δμ|.

| c (µM) | N_ss | N* (ε = 5.75 kT) | N* (ε = 4.5 kT) | Survives? | t_half, 7.1 | t_half, 7.2 |
|---|---|---|---|---|---|---|
| 0.8 | 1000 | 6.5 | 4.0 | yes | – | – |
| 0.7 | 875 | 6.9 | 4.2 | yes | 14 s | 15 s |
| 0.6 | 750 | 7.5 | 4.6 | yes | 14 s | 15 s |
| 0.5 | 625 | 8.3 | 5.1 | yes | 14 s | 15 s |
| 0.4 | 500 | 9.4 | 5.8 | yes | 14 s | 15 s |
| 0.3 | 375 | 11.3 | 6.9 | yes | 14 s | 15 s |
| 0.2 | 250 | 15.1 | 9.2 | yes | 14 s | 15 s |
| 0.1 | 125 | 27.9 | 17.1 | yes | 14 s | 15 s |

* **With turnover the spine survives every drop in the list, but shrinks in
  proportion to c∞**, reaching its new size with half-time ln 2/k71 = 14 s
  (7.1) or about 15 s (7.2, from the two-step solution). At 0.1 µM it holds
  125 dimers, a low dome (θ ≈ 0.3, rm ≈ 210 nm).
* **Loss threshold.** N_ss(c) = N*(c) at c_loss ≈ 52 nM (ε = 5.75 kT) or
  43 nM (ε = 4.5 kT). Below that, the spine decays as
  N(t) = N_ss + (N0 − N_ss) e^{−k_eff t} until it reaches N* and dissolves.
* **If supply stops altogether** (c∞ → 0), N falls from 1000 to 100 in 46 s
  and to 30 in 70 s with 7.1; 47 s and 71 s with 7.2. With 7.2 at the
  example rates the GDP form makes up about a quarter of the remaining dome.
* **Memory under 7.2.** The delay that 7.2 adds is about 1/k_release beyond
  the 7.1 behaviour: only 5 s at k_release = 0.2 /s, so the two options look
  almost the same here. A slow release (say 0.01 /s) would keep a decaying
  dome, mostly GDP-form, for minutes.
* These half-times assume the far-field bulk changes at once. In practice the
  supply profile re-equilibrates over about 1/k_d (100 s at k_d = 0.01 /s), so
  when k_d < k_eff the spine follows the slower bulk change.

### 7d. Turnover and nucleation

* **Direct effect: negligible.** Turnover adds a removal rate k_eff to the
  unbinding rate Kb of a small cluster. That shifts the driving force by
  kT ln(1 + k_eff/Kb) ≈ 0.001 kT, much smaller than the uncertainty in ε.
* **Indirect effect: large.** With turnover every spine is a permanent sink and
  keeps a depletion zone c(x) = c∞ (1 − e^{−|x|/λ}) around it. At ε = 5.75 kT
  halving c (0.8 → 0.4 µM) lowers the nucleation rate about 200-fold, and that
  happens at |x| = λ ln 2 ≈ 0.7 λ. **New spines therefore nucleate mainly
  more than about λ = √(D/k_d) from existing ones**, which links spine spacing
  to the deactivation rate (2 µm at k_d = 0.1 /s; 6 µm at k_d = 0.01 /s).
* **Without turnover or deactivation**, the first spine keeps absorbing until
  the whole bulk pool falls to about c*, after which nothing else can
  nucleate. Turnover plus activation is what allows several spines to coexist
  in a steady state.

### 7e. Caveats for section 7

* The supply formula treats the dendrite as an infinite 1-D cable with
  uniform activation. On a 20 µm dendrite with λ = 6.3 µm, the ends matter.
* The two-species energy for option 7.2 (NOTES.md §7.2) is not used: the GDP
  form is simply counted in N and φ.
* Several spines within about λ of each other share the same supply, so they
  compete: their combined size, not each one's, is limited by F/k_eff.
* k_d, k71, k_hydro and k_release are examples; the spine sizes and lifetimes
  scale with them as shown, and could be fitted to measured spine sizes and
  lifetimes.

## 8. Reproducing the numbers

Run from `proto_spines/`:

```python
import numpy as np, warnings
from scipy import optimize
from protospine_2nd_order.energy import PAPER_PARAMS, ProtoSpine
warnings.filterwarnings("ignore")
P, c = PAPER_PARAMS["v2"], 0.8e-3            # c in mM

def G(N):
    """min over shape of E(N, c) in kT; free phi in (0, 1)."""
    s = ProtoSpine(5e-6, P)
    starts = [(p, t, r) for p in (1e-3, .01, .05, .15, .3, .5, .8)
              for t in (.05, .3, 1., 1.45) for r in (.01, .1, 1.)]
    return min(optimize.minimize(s._obj, np.array(u), args=(N, c), method="L-BFGS-B",
                                 bounds=[(1e-7, 1 - 1e-9), (.01, 1.5), (.001, 5.)]).fun
               for u in starts)

Ns = np.arange(4, 50)
slope = np.polyfit(Ns, [G(N) for N in Ns], 1)[0]      # about -4.0 kT/dimer

def rate_per_um(eps, c_uM, slope=slope, Kb=40.0, sites=2.97e4):
    dmu = -slope + np.log(c_uM / 0.8)
    b = 2 * eps * np.sqrt(np.pi)
    Ns = (b / (2 * dmu))**2
    dG = -dmu * Ns + b * np.sqrt(Ns)
    Z = np.sqrt(b / (4 * Ns**1.5) / (2 * np.pi))
    return Z * Kb * Ns * sites * np.exp(-dG)
```

Section 9 is reproduced by `python3 -m protospine_2nd_order.hydrolysis`
(about 6 min; module `hydrolysis.py`).

Sections 6 and 7 use dE/dN at the optimal shape (`ProtoSpine.chem_potential()`
after minimising over shape, as in `G`), and these closed forms:

```python
NA, A, D = 6.022e23, np.pi * (0.5e-6)**2, 0.4e-12      # SI
def supply(c_uM, k_d):                                    # dimers/s into a sink
    return 2 * A * NA * c_uM * 1e-3 * np.sqrt(D * k_d)
def N_star(c_uM, eps):                                    # critical size, section 3
    return np.pi * eps**2 / (4.01 + np.log(c_uM / 0.8))**2
k71, kh, kr = 0.05, 0.05, 0.2
k_eff_71, k_eff_72 = k71, 1 / (1/kh + 1/kr)
N_ss = lambda c_uM: 1000 * c_uM / 0.8                     # section 7c calibration
```

This gives slope = −4.00 kT/dimer and `rate_per_um(5.75, 0.8)` = 9.3e−6 /s/µm.
The tables above used a slope of −4.01 (fitted over the flat-patch points of
the table in section 2), which gives 9.6e−6; that is within rounding.

## 9. Effects of hydrolysis on aggregation and membrane affinity

Section 7 treats the GDP form of option 7.2 as identical to the GTP form
except that it cannot unbind back into the active bulk. Here hydrolysis may
also change the dimer along two axes:

* **(a) aggregation:** the GDP form aggregates with relative strength α;
* **(b) membrane affinity:** its binding free energy is weaker by δμ0.

This is a preliminary, mean-field analysis. Code: `hydrolysis.py`.

### 9a. Two-species dome energy

A dome holds N_T GTP-form and N_D GDP-form dimers. Relative to the
one-species energy of `energy.py`, three terms change:

    entropy       A φsat kT [ φ_T ln φ_T + φ_D ln φ_D + (1 − φ) ln(1 − φ) ]
    aggregation   A φsat kT ( φ + ½ k_agg φ_a² + k_agg2 φ_a³ ),   φ_a = φ_T + α φ_D
    partition     (μ0 + kT ln(c_sat/c)) · N_T  +  μ0_D · N_D

Mismatch, bending, tension and saddle terms are unchanged: the GDP form keeps
its I-BAR and its curvature preference. At fixed N_D the term μ0_D·N_D is a
constant, so affinity (b) does not change the shape or μ_T. The shape is
re-optimised over (φ, θ, rp) for every (N, f, α).

The GDP form has no bulk partner to rebind from, so its energy must go on its
release rate:

    k_r = Kb · e^{δμ0} · e^{dD}

normalised so that an isolated GDP dimer on flat membrane leaves at
Kb·e^{δμ0}. (The GTP form, as in the rest of the package, carries its energy on
the binding rate. Both choices satisfy detailed balance for binding
equilibrium but give different dynamics.)

### 9b. What each axis does to a dome

N = 1000, c = 0.8 µM, `v2` parameters. Cells are μ_T / dD (kT) / φ.

| α | f = 0 | f = 0.5 | f = 0.8 | f = 0.9 | Collapse |
|---|---|---|---|---|---|
| 1 | −4.96 / −14.2 / 0.49 | −5.66 / −14.2 / 0.49 | −6.57 / −14.2 / 0.49 | −7.27 / −14.2 / 0.49 | never |
| 0.75 | −4.96 / −11.0 / 0.49 | −5.61 / −11.1 / 0.56 | −6.51 / −11.1 / 0.61 | −7.20 / −11.2 / 0.63 | never |
| 0.5 | −4.96 / −7.8 / 0.49 | −5.59 / −7.9 / 0.65 | −6.63 / −7.9 / 0.79 | −7.47 / −7.9 / 0.84 | never |
| 0.25 | −4.96 / −4.6 / 0.49 | −5.66 / −4.5 / 0.76 | −7.89 / −3.9 / 0.95 | −8.72 / −3.9 / 0.95 | never |
| 0.1 | −4.96 / −2.7 / 0.49 | −5.86 / −2.3 / 0.84 | −7.59 / −1.5 / 0.94 | +3.79 / −0.05 / 0.05 | f ≥ 0.9 |
| 0 | −4.96 / −1.4 / 0.49 | −6.14 / −0.5 / 0.89 | +4.43 / +0.05 / 0.05 | +4.21 / +0.04 / 0.05 | f ≥ 0.8 |

* **Weaker GDP aggregation (a) barely destabilises the dome.** The dome
  compensates by compacting: φ rises from 0.49 to 0.95 as the GDP fraction
  grows, which restores the aggregating density φ_a. GTP-form binding even
  becomes more favourable (μ_T from −5.0 to −8.7 kT), because the GTP form is
  diluted and gains mixing entropy. Collapse to a flat dilute layer needs
  α ≲ 0.1 together with f ≥ 0.8–0.9.
* **The main effect of α is on release.** Cohesion and curvature hold a GDP
  dimer in the dome by up to 14 kT (dD at α = 1), i.e. e^{dD} spans six orders
  of magnitude between α = 1 and α = 0.
* **Weaker affinity (b) acts only through release**, multiplying k_r by
  e^{δμ0}.
* Because the shape at fixed (N, f) does not depend on c, the collapse
  fractions do not either; μ_T shifts by kT ln(0.8 µM/c) and stays negative
  above about 6 nM wherever the dome has not collapsed (the
  least negative value, −4.96 kT for a pure GTP-form dome, sets this).

### 9c. Outcomes for supply and disassembly

With supply F = 48 /s (c∞ = 0.8 µM, k_d = 0.01 /s, section 7b) and
k_hydro = 0.05 /s: the steady GDP fraction f_ss solves f/(1 − f) =
k_hydro/k_r(f), and N_ss = F (1/k_hydro + 1/k_r). Disassembly is timed after
the supply stops, from N = 1000 at f_ss, until N < 30 or the dome collapses:

    dN_T/dt = −k_hydro N_T,     dN_D/dt = k_hydro N_T − k_r(f) N_D

| α | δμ0 (kT) | f_ss | 1/k_r | N_ss | Disassembly |
|---|---|---|---|---|---|
| 1 | 0 | 0.98 | 10.5 h | 1.8 × 10⁶ | 37 h |
| 1 | 2 | 0.98 | 1.4 h | 2.5 × 10⁵ | 5 h |
| 1 | 5 | 0.93 | 256 s | 1.3 × 10⁴ | 15 min |
| 1 | 10 | 0.08 | 1.7 s | 1040 | 70 s |
| 0.75 | 0 | 0.98 | 29 min | 8.5 × 10⁴ | 1.7 h |
| 0.75 | 2 | 0.92 | 236 s | 1.2 × 10⁴ | 14 min |
| 0.75 | 5 | 0.35 | 11 s | 1480 | 77 s |
| 0.5 | 0 | 0.77 | 67 s | 4190 | 246 s |
| 0.5 | 2 | 0.31 | 8.9 s | 1380 | 75 s |
| 0.5 | 5 | 0.02 | 0.4 s | 978 | 70 s |
| 0.25 | 0 | 0.11 | 2.6 s | 1080 | 70 s |
| 0.1 | 0 | 0.02 | 0.4 s | 976 | 70 s |
| 0 | 0 | 0.01 | 0.1 s | 963 | 70 s |
| 0.1 | −8 | 0.88 | 148 s | 8060 | collapse in 4 s |
| 0 | −8 | 0.78 | 69 s | 4280 | collapse in 3 s |
| 0.1 or 0 | −10 | 0.96–0.97 | 9 min | – | no supplied dome (f_ss beyond collapse) |

The 7.1 reference (section 7c) is 70 s; at these rates disassembly can be no
faster, because hydrolysis at k_hydro = 0.05 /s is then the rate-limiting step.

Four regimes:

1. **Frozen scaffold** (α ≳ 0.75 and δμ0 ≲ 2–5 kT). The GDP form keeps its
   cohesion and affinity, piles up (f > 0.9) and is released over minutes to
   hours. Turnover then no longer limits the spine: it grows until the bulk
   pool is exhausted (the N_ss values above exceed any realistic pool), and
   outlives the loss of its supply by hours. For option 7.2 to limit spine
   size or lifetime, hydrolysis must cost the GDP form about half its cohesion
   (α ≲ 0.5) or about 8 kT of affinity.
2. **Tunable memory** (α ≈ 0.5 with δμ0 ≈ 0–2 kT; α ≈ 0.75 with δμ0 ≈ 5; or
   α ≈ 1 with δμ0 ≈ 8–10). Release is comparable to hydrolysis: the spine is
   1.4–4 times larger than under 7.1 and outlives its supply by 1–3 min. This
   is the regime in which (α, δμ0) could be fitted to measured spine sizes and
   lifetimes.
3. **Hydrolysis-limited** (α ≲ 0.25, or δμ0 ≳ 5 kT with α ≤ 0.5). The GDP form
   leaves within seconds, f_ss < 0.1, and the spine behaves as under 7.1:
   N_ss ≈ F/k_hydro and disassembly ≈ (1/k_hydro) ln(N0/N_min) ≈ 70 s.
4. **Collapse** (α ≲ 0.1 with δμ0 ≈ −8 kT, i.e. the GDP form stops
   aggregating but binds the membrane *more* strongly, e.g. through lipids).
   With supply the dome sits just below its collapse fraction; when the supply
   stops it flattens within 3–4 s, a switch-like disassembly. The GDP dimers
   then remain as a dilute layer and leave at Kb·e^{δμ0} ≈ 0.013 /s
   (about 75 s). At δμ0 ≈ −10 kT no supplied dome can exist at all.

Weaker GDP aggregation alone cannot produce a collapse: a GDP form that does
not aggregate is released within 0.1–0.4 s, so it never accumulates to the
f ≥ 0.8 needed. Reaching collapse with δμ0 ≥ 0 would need hydrolysis faster
than about 100–400 /s. Through the release rate, the two axes are coupled:
losing cohesion speeds release, which prevents the accumulation that a
collapse needs, unless affinity rises to compensate.

### 9d. Caveats for section 9

* Mean-field two-species mixture; the GDP form is assumed to keep the I-BAR
  curvature preference and the same footprint.
* The grids use N = 1000 throughout. dD and the collapse fractions are taken
  as independent of N during disassembly.
* The normalisation of k_r (isolated flat GDP dimer leaves at Kb·e^{δμ0}) sets
  where the regime boundaries fall, not which regimes exist.
* Putting the energy on the release rate for the GDP form but on the binding
  rate for the GTP form is a modelling choice; for the GTP form it changes
  dynamics, not equilibria.
* No edge energy; it would slightly favour release from small domes. No
  two-species version of the nucleation estimate.
* N_ss values above about 10⁴ are not reachable on a 20 µm dendrite: the bulk
  holds 473 dimers per µm per µM, so the spine would deplete the pool first.
