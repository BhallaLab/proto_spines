# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""
Stochastic nucleation of proto-spines with an edge energy (NUCLEATION.md, sections 3 and 5).

The second-order energy has no barrier to forming a dense IRSp53 patch, because
its aggregation term is mean-field.  The barrier comes from the edge of a small
cluster: each dimer on the perimeter costs an extra edge energy eps.  Classical
2-D nucleation then gives, for a compact patch of N dimers,

    dG(N)  = -|dmu| N + eps * 2 sqrt(pi N)
    N*     = pi eps^2 / dmu^2,     dG* = pi eps^2 / |dmu|
    Z      = sqrt(eps sqrt(pi) / (4 N*^1.5) / (2 pi))      (Zeldovich factor)
    j      = Z * Kb N* * (phi_flat * phisat) * exp(-dG*/kT)   nuclei per m^2 per s

|dmu| is the driving force for adding a dimer to a large flat patch lying on
the dendrite surface (mean curvature 1/dia).  It is computed in closed form:
the free energy per dimer of a flat patch, g(phi), is intensive, and c enters
only through the partition term, so

    dmu(c) = min_phi g(phi; c) = g0 + kT ln(c_ref / c)

The nucleus that is placed when an event occurs holds ceil(N*) + `extra`
dimers, taken from the bulk around the event so that IRSp53 is conserved.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
from scipy.optimize import minimize_scalar

from .energy import EnergyParams


@dataclass
class Nucleation:
    """Nucleation settings for Dendrite.

    edge_kT    : edge energy eps per perimeter dimer, units of kT.  5.75 kT is
                 half the cohesive energy at phi ~ 0.47 for the v2 parameters
                 (NUCLEATION.md section 3); the rate is exponentially sensitive
                 to it.
    stochastic : if True, nuclei appear at random along the dendrite (Poisson,
                 rate from the local bulk concentration).  If False, nuclei
                 appear only at the SpineSeed times and positions.
    extra      : dimers added above the critical size N* in each nucleus, so
                 that it starts on the growing side of the barrier.
    exclusion  : no nucleation within this distance (m) of an existing dome's
                 saddle, or of another nucleus created in the same step.
    rng_seed   : seed for the random number generator (None = unseeded).

    Existence rule, applied at every shape update (NUCLEATION.md section 5):
    existence    : apply the rule below (True) or keep the detection-only
                   behaviour of mem_min / threshold (False).
    n_floor      : any dome with fewer dimers than this is dissolved (1 dimer).
    far_distance : c_far is the highest bulk concentration within this
                   distance (m) beyond the dome's saddle on either side, i.e.
                   the bulk outside the dome's own depleted neighbourhood.
    theta_flat   : a dome with theta below this is a flat patch, for which the
                   edge-energy picture applies; it is dissolved if
                   N < N*(c_far).  Curved domes are not tested against N*:
                   their rim is described by the saddle terms of the energy,
                   and they are stable down to their own c*, below the
                   ~13 nM at which a flat patch loses its driving force.
    """
    edge_kT: float = 5.75
    stochastic: bool = False
    extra: int = 3
    exclusion: float = 0.1e-6
    rng_seed: Optional[int] = None
    existence: bool = True
    n_floor: float = 1.0
    far_distance: float = 2e-6
    theta_flat: float = 0.1


class NucleationModel:
    """Rates and nucleus sizes for one parameter set and dendrite diameter."""

    def __init__(self, P: EnergyParams, settings: Nucleation, Kb: float = 40.0,
                 dend_dia: Optional[float] = None):
        self.P, self.s, self.Kb = P, settings, Kb
        kT = P.KBT
        H_d = 1.0 / (dend_dia if dend_dia is not None else P.dend_dia)   # mean curvature of the dendrite
        c_ref = 1e-3                                                     # mM; any value works

        def g(phi):
            mis = 0.5 * P.khat / P.phisat * (H_d - P.Cp) ** 2
            ent = P.kentropy * (np.log(phi) + (1 - phi) / phi * np.log(1 - phi))
            agg = kT * (1 + 0.5 * P.k_agg * phi + P.kagg2 * phi ** 2)
            ten = P.fs / (phi * P.phisat)
            return (mis + ent + agg + ten + P.mu0 + P.RT * np.log(P.c_sat / c_ref)) / kT

        r = minimize_scalar(g, bounds=(1e-4, 1 - 1e-6), method="bounded")
        self.phi_flat = float(r.x)
        self._g0, self._c_ref = float(r.fun), c_ref

    # ---- thermodynamics ------------------------------------------------------
    def dmu(self, conc):
        """Driving force per dimer for a large flat patch (kT); negative = favourable.
        conc in mM (scalar or array)."""
        conc = np.asarray(conc, float)
        with np.errstate(divide="ignore"):
            return self._g0 + (self.P.RT / self.P.KBT) * np.log(self._c_ref / conc)

    def critical(self, conc):
        """(N*, dG*/kT, Z) for bulk conc (mM).  N* = inf where there is no driving force.

        Below N* = 1 classical theory does not apply; there N* is set to 1 and
        the barrier to dG(1) (clipped at 0), i.e. nucleation is attachment-limited."""
        eps = self.s.edge_kT
        d = np.asarray(-self.dmu(conc), float)             # |dmu| where favourable
        with np.errstate(divide="ignore", invalid="ignore"):
            Ns = np.where(d > 0, np.pi * eps ** 2 / d ** 2, np.inf)
            Ns = np.where(Ns < 1.0, 1.0, Ns)
            dG = np.where(np.isfinite(Ns), -d * Ns + 2 * eps * np.sqrt(np.pi * Ns), np.inf)
            dG = np.maximum(dG, 0.0)
            Z = np.where(np.isfinite(Ns),
                         np.sqrt(eps * np.sqrt(np.pi) / (4 * Ns ** 1.5) / (2 * np.pi)), 0.0)
            Z = np.minimum(Z, 1.0)
        return Ns, dG, Z

    def rate_per_area(self, conc):
        """Nucleation rate, nuclei per m^2 of dendrite membrane per s."""
        Ns, dG, Z = self.critical(conc)
        with np.errstate(invalid="ignore", over="ignore"):
            j = Z * self.Kb * Ns * (self.phi_flat * self.P.phisat) * np.exp(-dG)
        return np.where(np.isfinite(Ns), j, 0.0)

    def nucleus_size(self, conc):
        """Dimers in a new nucleus at bulk conc (mM); None if no driving force."""
        Ns = float(self.critical(conc)[0])
        if not np.isfinite(Ns):
            return None
        return int(np.ceil(Ns)) + int(self.s.extra)
