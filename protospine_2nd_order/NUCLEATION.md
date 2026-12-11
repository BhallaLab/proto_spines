# Nucleation of proto-spines in the second-order model

Estimate made on 2026-12-11 with the `v2` parameter set (k̂ = 120 kT,
k_agg = −100, k_agg2 = 50, μ0 = −4.5 kcal/mol = −7.55 kT, phisat = 1 dimer per
50 nm², Kb = 40 /s, dendrite diameter 1 µm). All counts are IRSp53 dimers, and
concentrations are of active dimers.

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
| Poisson process | Events occurring independently at random with a given rate; proposed for adding nucleation to the driver. |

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

## 5. How it would enter the driver (not implemented)

* Treat nucleation as a Poisson process per voxel, with rate J(c(x, t)) times
  the voxel length, using the local bulk concentration.
* For each event, seed a cluster of about N* + a few dimers at φ ≈ 0.47. The
  existing dome optimisation and growth then take over.
* New parameter: ε (`edge_kT`). Keep the fixed seeds (`SpineSeed`) as an option
  for reproducing the figure layouts.

## 6. Reproducing the numbers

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

This gives slope = −4.00 kT/dimer and `rate_per_um(5.75, 0.8)` = 9.3e−6 /s/µm.
The tables above used a slope of −4.01 (fitted over the flat-patch points of
the table in section 2), which gives 9.6e−6; that is within rounding.
