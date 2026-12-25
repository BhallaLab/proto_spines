# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""
Free energy of a single IRSp53 proto-spine on a cylindrical dendrite.

This module condenses the energy code that was duplicated across
old_model/first_submission/Fig1/, old_model/first_submission/source_codes_Fig2..5/ (totalEnergy.py, prob_comp.py, compute_geom.py,
chemModel.py) into one parameter object and one class.

Geometry (all SI internally):
    dome   : spherical cap of radius rm, half-angle theta
    saddle : toroidal neck of radius rp joining the dome to the dendrite
    alength = rm * theta  (arc length of the dome, the optimizer variable used
              in the original code, in um)

Second-order revision (this package, protospine_2nd_order)
----------------------------------------------------------
* Counting unit is the IRSp53 *dimer*: phitot, phisat, mu0, k_agg, k_hat, Cp
  and all concentrations refer to dimers.  Each subunit binds membrane Cdc42;
  Cdc42 is taken to be abundant and uniform, so D + 2 Cdc42 <-> D.Cdc42_2 is
  pseudo-first order in the dimer and the Cdc42 density is absorbed into Kb.
* The energy counts the ideal entropy of membrane IRSp53 once.  The published
  energy contained N kT ln(phi) twice: in the lattice mixing entropy and again
  in the partition term RT ln(memConc/cytConc), because memConc = phi * c_sat.
  Here the partition term is (mu0 + kT ln(c_sat / conc)) N, with
  c_sat = phisat / (NA * thickness), so E_new = E_old - N kT ln(phi) (same mu0).
* One temperature: RT per molecule = kB T (the published code mixed 298.15 K
  in RT with 300 K in kBT).  mu0 is converted from kcal/mol directly.
* The binding rate is derived from this energy (binding_rate()): mass action
  carries the ideal ln(memConc/conc) term, the modifier carries everything
  else, so the kinetic steady state is exactly dE/dN = 0.  This removes the
  double-counted Nernst term, the (2H - Cp) mismatch, the missing +RT and the
  phi < 0.01 entropy switch of chemModel.py.

The first-order (published) model is kept unchanged in ../protospine_1st_order.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Optional

import numpy as np
from scipy import optimize

KB = 1.380649e-23        # J/K
NA = 6.022140e23         # 1/mol


@dataclass
class EnergyParams:
    """All physical parameters of the proto-spine energy, per IRSp53 dimer.

    Defaults are the values of the first submission (fitted to the first-order
    model; they may need refitting for this one).
    """
    T: float = 300.0                 # K
    k_bend_kT: float = 60.0          # membrane bending rigidity, units of kBT
    khat_kT: float = 40.0            # IRSp53 curvature-mismatch rigidity, units of kBT
    kentropy_kT: float = 1.0         # mixing entropy prefactor, units of kBT
    fs: float = 55e-7                # membrane tension, N/m
    Cp: float = 1.0 / 20e-9          # spontaneous curvature of IRSp53 I-BAR, 1/m
    phisat: float = 1.0 / 50e-18     # saturating areal density, dimers/m^2
    thickness: float = 5e-9          # membrane-bound layer thickness, m
    dend_dia: float = 1e-6           # dendrite diameter, m
    mu0_kcal: float = -4.5           # standard binding free energy per dimer, kcal/mol
                                     # (transfer between equal membrane-layer and bulk conc.)
    k_agg: float = -60.0             # aggregation coefficients (dimensionless)
    k_agg2: Optional[float] = None   # default: -k_agg/2 (as in all figures)

    # ---- derived quantities -------------------------------------------------
    @property
    def KBT(self) -> float:
        return KB * self.T

    @property
    def RT(self) -> float:           # J per dimer; same temperature as KBT
        return self.KBT

    @property
    def k_bend(self) -> float:
        return self.k_bend_kT * self.KBT

    @property
    def khat(self) -> float:
        return self.khat_kT * self.KBT

    @property
    def kentropy(self) -> float:
        return self.kentropy_kT * self.KBT

    @property
    def mu0(self) -> float:          # J per dimer
        return self.mu0_kcal * 4184.0 / NA

    @property
    def c_sat(self) -> float:
        """Membrane-layer concentration at phi = 1 (mol/m^3 == mM); memConc = phi * c_sat."""
        return self.phisat / (NA * self.thickness)

    @property
    def kagg2(self) -> float:
        return -self.k_agg / 2.0 if self.k_agg2 is None else self.k_agg2

    @property
    def Rc(self) -> float:
        return 0.5 * self.dend_dia

    def with_(self, **kw) -> "EnergyParams":
        return replace(self, **kw)


# Named parameter sets.  The EnergyParams() defaults are the first submission.
PAPER_PARAMS = {
    # tag v1-submission: all figures
    "v1": EnergyParams(),
    # revised version (main @ d590f4f): Figs 1-3, 5, Supp Figs 1, 2, 4, 8
    "v2": EnergyParams(khat_kT=120.0, k_agg=-100.0),
    # revised version, Fig 4 and Supp Fig 3 (signalling vs experiment) still use these
    "v2_chem": EnergyParams(khat_kT=40.0, k_agg=-45.0),
}


# ---------------------------------------------------------------------------
# Vectorised geometry / energy kernels (work on scalars or numpy arrays).
# ---------------------------------------------------------------------------
def dome_area(rm, theta):
    return 2.0 * np.pi * rm**2 * (1.0 - np.cos(theta))


def saddle_area(rm, theta, rp):
    r0 = (rm + rp) * np.sin(theta)
    return 2.0 * np.pi * rp * (r0 * theta + rp * (np.cos(theta) - 1.0))


def energy_terms(P: EnergyParams, rm, theta, rp, phitot, conc):
    """Individual energy terms in Joules.

    rm, rp in m; theta in rad; phitot = number of membrane IRSp53 dimers in the
    dome; conc = bulk concentration of active IRSp53 dimers in mol/m^3 (== mM).
    """
    KBT = P.KBT
    area = dome_area(rm, theta)
    phi = phitot / (area * P.phisat)
    r0 = (rm + rp) * np.sin(theta)
    r_psi = rm * np.sin(theta)
    s_area = saddle_area(rm, theta, rp)

    t = {}
    t["mismatch"] = 0.5 * P.khat * (phitot / P.phisat) * (1.0 / rm - P.Cp) ** 2
    t["entropy"] = area * P.kentropy * P.phisat * (
        phi * np.log(phi) + (1.0 - phi) * np.log(1.0 - phi))
    t["dome_bending"] = area * P.k_bend / (2.0 * rm * rm)
    t["dome_tension"] = area * P.fs
    t["aggregation"] = area * KBT * P.phisat * (
        phi + 0.5 * P.k_agg * phi**2 + P.kagg2 * phi**3)
    # ideal membrane entropy is in "entropy"; only the bulk side appears here
    t["chem_partition"] = (P.mu0 + P.RT * np.log(P.c_sat / conc)) * phitot
    t["saddle_tension"] = s_area * P.fs
    t["saddle_bending"] = (s_area * 0.5 * P.k_bend * (0.5 * (1.0 / rp + 1.0 / r_psi)) ** 2
                           + s_area * 0.5 * P.k_bend / (rp * r_psi)
                           - P.fs * np.pi * r0**2)
    gamma = np.arctan(r0 / P.Rc)
    yR = P.Rc / np.cos(gamma)
    t["radial_gap"] = (yR - P.Rc) ** 2 / P.Rc**2 * (area + s_area) * P.fs
    return t


def total_energy_kT(P: EnergyParams, rm, theta, rp, phitot, conc):
    t = energy_terms(P, rm, theta, rp, phitot, conc)
    return sum(t.values()) / P.KBT


# ---------------------------------------------------------------------------
# Potential of a membrane IRSp53 dimer in a dome: drives cyt->mem binding.
# ---------------------------------------------------------------------------
def mu_dome(P: EnergyParams, H, phi):
    """d(E_dome)/d(phitot) at fixed shape, excluding the partition term (J/dimer):
    mismatch + lattice entropy kT ln(phi/(1-phi)) + aggregation.  H = 1/rm."""
    mis = 0.5 * P.khat / P.phisat * (H - P.Cp) ** 2
    ent = P.kentropy * (np.log(phi) - np.log(1.0 - phi))
    agg = P.KBT * (1.0 + P.k_agg * phi + 3.0 * P.kagg2 * phi**2)
    return mis + ent + agg


def mu_modifier(P: EnergyParams, H, phi):
    """The part of dE/dN that is not supplied by mass action (J/dimer).

    dE/dN = kT ln(memConc / conc) + mu_modifier, with memConc = phi * c_sat,
    so the ideal kT ln(phi) is removed here; no logarithm of phi remains and
    the expression is finite as phi -> 0.
    """
    return mu_dome(P, H, phi) - P.RT * np.log(phi) + P.mu0


# ---------------------------------------------------------------------------
# ProtoSpine
# ---------------------------------------------------------------------------
HIGH_PHI = (0.2, 1.0)    # branch limits used in makeNewSpine.py
LOW_PHI = (0.0, 0.1)
THETA_BOUNDS = (0.01, 1.5)
RP_BOUNDS_UM = (0.001, 5.0)
ALEN_BOUNDS_UM = (0.001, 5.0)


@dataclass
class ProtoSpine:
    """A single proto-spine: location, molecule count and dome/saddle shape.

    Shape parameters are stored in SI (rm, rp in m).  `phitot` is the number of
    membrane-bound IRSp53 dimers in the dome, `conc` the local bulk active
    IRSp53 dimer concentration (mol/m^3 == mM) under the dome.
    """
    location: float                      # m, centre of the dome along the dendrite
    params: EnergyParams = field(default_factory=EnergyParams)
    phitot: float = 1.0
    theta: float = 0.2
    rm: float = 0.5e-6
    rp: float = 0.5e-6
    conc: Optional[float] = None         # None => fresh dummy, no bulk reference yet
    dummy: bool = False
    energy_kT: float = np.nan
    uid: int = -1

    # ---- constructors --------------------------------------------------------
    @classmethod
    def dummy_spine(cls, location, params=None, width=0.5e-6, theta=0.2, phitot=1.0):
        """Seed spine as created by new_spine_attrib() in makeNewSpine.py."""
        rm_p_rp = width / np.sin(theta)
        return cls(location=location, params=params or EnergyParams(), phitot=phitot,
                   theta=theta, rm=0.5 * rm_p_rp, rp=0.5 * rm_p_rp, conc=None, dummy=True)

    # ---- geometry ------------------------------------------------------------
    @property
    def alength(self):
        return self.rm * self.theta

    @property
    def H(self):
        return 1.0 / self.rm

    @property
    def area(self):
        return dome_area(self.rm, self.theta)

    @property
    def saddle_area(self):
        return saddle_area(self.rm, self.theta, self.rp)

    @property
    def phi(self):
        return self.phitot / (self.area * self.params.phisat)

    @property
    def r0(self):
        return (self.rm + self.rp) * np.sin(self.theta)

    @property
    def dome_width(self):
        return 2.0 * self.rm * np.sin(self.theta)

    @property
    def saddle_width(self):
        return 2.0 * self.rp * np.sin(self.theta)

    @property
    def dome_start(self):
        return self.location - 0.5 * self.dome_width

    @property
    def dome_end(self):
        return self.location + 0.5 * self.dome_width

    @property
    def saddle_start(self):
        return self.dome_start - 0.5 * self.saddle_width

    @property
    def saddle_end(self):
        return self.dome_end + 0.5 * self.saddle_width

    @property
    def height(self):
        """Height of the dome apex above the dendrite surface (m)."""
        th = self.theta
        return self.rp * (1 - np.cos(th)) + self.rm * (1 - np.cos(th))

    @property
    def mem_conc(self):
        """Dimer concentration in the membrane layer (mM) = phi * c_sat."""
        return self.phitot / (NA * self.area * self.params.thickness)

    def overlaps(self, other: "ProtoSpine") -> bool:
        a, b = sorted((self, other), key=lambda s: s.location)
        return a.saddle_end > b.saddle_start

    def dome_voxels(self, diffL, n_vox=None):
        """Inclusive voxel index range [start, end] under the dome."""
        s = int(self.dome_start / diffL)
        e = int(self.dome_end / diffL)
        if n_vox is not None:
            s, e = max(s, 0), min(e, n_vox - 1)
        return s, e

    # ---- energy --------------------------------------------------------------
    def energy_terms(self, phitot=None, conc=None):
        P = self.params
        t = energy_terms(P, self.rm, self.theta, self.rp,
                         self.phitot if phitot is None else phitot,
                         self.conc if conc is None else conc)
        return {k: v / P.KBT for k, v in t.items()}

    def total_energy(self, phitot=None, conc=None):
        return sum(self.energy_terms(phitot, conc).values())

    def chem_potential(self):
        """dE/dN (J/dimer) for moving one dimer from bulk into this dome at fixed
        shape.  Zero at chemical equilibrium.  A fresh dummy (conc None) has no
        bulk reference and returns the dome part only."""
        P = self.params
        mu = mu_dome(P, self.H, self.phi) + P.mu0
        if self.conc is None:
            return mu
        return mu + P.RT * np.log(P.c_sat / self.conc)

    def binding_rate(self, Kb, n_dome_voxels, voxel_volume):
        """First-order cyt->mem rate constant Kf (1/s) for each dome voxel.

        The membrane pool of a voxel is stored per voxel volume V, so its
        concentration m relates to the dome's memConc by memConc = m V / v_mem,
        v_mem = dome area * thickness / n_dome_voxels.  Mass action at steady
        state gives m / c = Kf / Kb; with

            Kf = Kb (v_mem / V) exp(-mu_modifier / kT)

        that is kT ln(memConc / c) + mu_modifier = dE/dN = 0.
        """
        P = self.params
        v_mem_per_vox = self.area * P.thickness / n_dome_voxels
        return Kb * (v_mem_per_vox / voxel_volume) * np.exp(-mu_modifier(P, self.H, self.phi) / P.RT)

    # ---- shape optimisation ----------------------------------------------------
    def _decode(self, u, phitot):
        """u = (phi, theta, rp_um) -> (rm, theta, rp) in SI."""
        phi, theta, rp_um = u
        area = phitot / (phi * self.params.phisat)
        rm = np.sqrt(area / (2.0 * np.pi * (1.0 - np.cos(theta))))
        return rm, theta, rp_um * 1e-6

    def _obj(self, u, phitot, conc):
        rm, th, rp = self._decode(u, phitot)
        e = total_energy_kT(self.params, rm, th, rp, phitot, conc)
        # keep the original alength box constraint as a soft wall
        al = rm * th * 1e6
        pen = 0.0
        if al < ALEN_BOUNDS_UM[0]:
            pen = 1e6 * (ALEN_BOUNDS_UM[0] - al) ** 2
        elif al > ALEN_BOUNDS_UM[1]:
            pen = 1e6 * (al - ALEN_BOUNDS_UM[1]) ** 2
        return e + pen if np.isfinite(e) else 1e30

    def optimize(self, phitot=None, conc=None, branch="high", warm=True, n_starts=6,
                 rng=None):
        """Minimise the energy over shape at fixed (phitot, conc); updates self.

        Uses the parameterisation (phi, theta, rp) so the phi-branch constraint
        becomes a simple box and L-BFGS-B can be used (no NaNs, no
        trust-constr, no process pool).  A warm start from the current shape is
        tried first; random restarts are used only if it fails or for seeds.
        """
        phitot = self.phitot if phitot is None else phitot
        conc = self.conc if conc is None else conc
        lo, hi = HIGH_PHI if branch == "high" else LOW_PHI
        bounds = [(max(lo, 1e-6), min(hi, 1 - 1e-9)), THETA_BOUNDS, RP_BOUNDS_UM]
        rng = rng or np.random.default_rng(0)

        starts = []
        if warm and not self.dummy:
            phi0 = np.clip(phitot / (dome_area(self.rm, self.theta) * self.params.phisat),
                           *bounds[0])
            starts.append([phi0, np.clip(self.theta, *bounds[1]),
                           np.clip(self.rp * 1e6, *bounds[2])])
        # deterministic seeds covering the space, then random ones
        for phi0 in (0.5, 0.3, 0.8):
            for th0 in (0.3, 1.0):
                starts.append([np.clip(phi0, *bounds[0]), th0, 0.2])
        while len(starts) < n_starts + 6:
            starts.append([rng.uniform(*bounds[0]), rng.uniform(0.05, 1.4),
                           rng.uniform(0.01, 1.0)])

        best = None
        for i, u0 in enumerate(starts):
            r = optimize.minimize(self._obj, np.asarray(u0, float), args=(phitot, conc),
                                  method="L-BFGS-B", bounds=bounds,
                                  options=dict(ftol=1e-13, gtol=1e-9, maxiter=500))
            if best is None or r.fun < best.fun:
                best = r
            # A converged warm start is accepted immediately (shape is continuous in time)
            if i == 0 and warm and not self.dummy and r.success:
                break
            if i >= n_starts and best.success:
                break
        self.rm, self.theta, self.rp = self._decode(best.x, phitot)
        self.phitot, self.conc, self.dummy = phitot, conc, False
        self.energy_kT = best.fun
        return best

    # ---- merging -------------------------------------------------------------
    @staticmethod
    def merge(a: "ProtoSpine", b: "ProtoSpine", **opt_kw) -> "ProtoSpine":
        """Merge two spines whose saddles intersect (merge_spine_geom())."""
        a, b = sorted((a, b), key=lambda s: s.location)
        loc = 0.5 * (a.saddle_end + b.saddle_start)
        conc = 0.5 * (a.conc + b.conc) if (a.conc is not None and b.conc is not None) \
            else (a.conc if a.conc is not None else b.conc)
        big = a if a.phitot >= b.phitot else b
        m = replace(big, location=loc, phitot=a.phitot + b.phitot, conc=conc, uid=min(a.uid, b.uid))
        m.optimize(warm=True, **opt_kw)
        return m

    # ---- shape profile (port of dendShape.py) ---------------------------------
    def profile(self, n=100):
        """(x, y) outline of the protrusion in m, x measured along the dendrite."""
        th, rm, rp = self.theta, self.rm, self.rp
        a = np.linspace(0, th, n)
        xs = self.saddle_start + rp * np.sin(a)
        ys = rp * (1 - np.cos(a))
        xc = xs[-1] + rm * np.sin(th)
        yc = ys[-1] - rm * np.cos(th)
        b = np.linspace(th, 0, n)
        xd = xc - rm * np.sin(b)
        yd = yc + rm * np.cos(b)
        x = np.concatenate([xs, xd])
        y = np.concatenate([ys, yd])
        x_full = np.concatenate([x, 2 * self.location - x[::-1]])
        y_full = np.concatenate([y, y[::-1]])
        return x_full, y_full

    def summary(self):
        return (f"ProtoSpine(x={self.location*1e6:.3f}um N={self.phitot:.0f} phi={self.phi:.3f} "
                f"rm={self.rm*1e9:.0f}nm theta={self.theta:.3f} rp={self.rp*1e9:.0f}nm "
                f"h={self.height*1e9:.0f}nm E={self.energy_kT:.1f}kT)")
