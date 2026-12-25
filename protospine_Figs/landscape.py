# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Energy landscapes of a single dome in a closed dendrite, second-order model.

Replaces Fig1/change_k/prob_comp.py and Fig1/compute_geom.py of the paper code
(origin/main), using the energy of protospine_2nd_order.

What is computed
----------------
A dendrite segment of length L and diameter d holds n_tot IRSp53 dimers
(``phi_entire`` in the paper code).  N of them (``phitot``) are bound in one
dome; the rest are in the bulk at c = (n_tot - N) / (NA V_cyt).

For each N and each branch, the dome shape (rm, theta, rp) that minimises the
dome energy is found.  Branches are defined as in prob_comp.py by the areal
fraction: low (shallow) phi < 0.1, high (sharp) phi > 0.1.  A branch exists at
N only if its minimum lies inside the phi box; a minimum pinned at phi = 0.1
is not a local minimum and is recorded as NaN (prob_comp.py recorded a branch
only when a random start converged into it, which is the same criterion).

Differences from the paper code
-------------------------------
1. Energy terms are those of protospine_2nd_order.energy (per dimer; partition
   term N (mu0 + kT ln(c_sat / c)), no double-counted N kT ln phi; RT = kT at
   300 K).
2. Closed-system free energy.  prob_comp.py used the partition term at the
   current bulk concentration, N kT ln(c_sat / c(N)), whose derivative carries a
   spurious N kT / (n_tot - N).  Here the bulk is treated as an ideal solution:

       G(N) = E_dome(N; c0) + kT [ n_b ln(n_b / n_tot) + N ],   n_b = n_tot - N,

   where E_dome(N; c0) is the sum of energy_terms at the initial bulk
   concentration c0 = n_tot / (NA V_cyt).  Then dG/dN = dE_dome/dN + mu0 +
   kT ln(c_sat / c(N)), so dG/dN = 0 is the binding steady state of the
   dendrite model, and G(0) = 0.
3. Shapes are found by deterministic multi-start L-BFGS-B in the (phi, theta,
   rp) parameterisation, continued along N from the previous shape, instead of
   50-100 random trust-constr starts.  Energies are the lowest minimum found,
   not the average over starts, so no smoothing is needed.
4. The shape at given N does not depend on c (the partition term is
   shape-independent), so one scan serves every n_tot.
"""
from __future__ import annotations

import os
import sys

import numpy as np
from scipy import optimize
from scipy.special import xlogy

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from protospine_2nd_order.energy import (EnergyParams, NA, dome_area, energy_terms,  # noqa: E402
                                         mu_dome, saddle_area)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paramset  # noqa: E402  (mu0)

LENGTH = 20e-6                       # dendrite segment, m (paper: Length = 20 um)
BRANCH_SPLIT = 0.1                   # phi separating the shallow and sharp branches
BRANCHES = {"low": (1e-6, BRANCH_SPLIT), "high": (BRANCH_SPLIT, 1.0 - 1e-9)}
THETA_BOUNDS = (0.01, 1.5)
RP_BOUNDS_UM = (0.001, 5.0)
ALEN_BOUNDS_UM = (0.001, 5.0)
EDGE_TOL = 1e-4                      # |phi - box edge| below this = pinned, not a minimum
TERMS = ("mismatch", "entropy", "dome_bending", "dome_tension", "aggregation",
         "chem_partition", "saddle_tension", "saddle_bending", "radial_gap")


def params(k_agg, khat, **kw):
    kw.setdefault("mu0_kcal", paramset.MU0)
    return EnergyParams(khat_kT=float(khat), k_agg=float(k_agg), **kw)


def v_cyt(P: EnergyParams, length=LENGTH):
    return np.pi * P.Rc**2 * length


def conc_of(P, n, length=LENGTH):
    """Bulk concentration (mol/m^3 == mM) of n dimers in the segment."""
    return n / (NA * v_cyt(P, length))


def decode(P, u, N):
    phi, theta, rp_um = u
    area = N / (phi * P.phisat)
    rm = np.sqrt(area / (2.0 * np.pi * (1.0 - np.cos(theta))))
    return rm, theta, rp_um * 1e-6


def _obj(u, P, N, c_any):
    rm, th, rp = decode(P, u, N)
    with np.errstate(all="ignore"):
        e = sum(energy_terms(P, rm, th, rp, N, c_any).values()) / P.KBT
    al = rm * th * 1e6
    pen = 0.0
    if al < ALEN_BOUNDS_UM[0]:
        pen = 1e6 * (ALEN_BOUNDS_UM[0] - al) ** 2
    elif al > ALEN_BOUNDS_UM[1]:
        pen = 1e6 * (al - ALEN_BOUNDS_UM[1]) ** 2
    return e + pen if np.isfinite(e) else 1e30


_STARTS = [(f, th, rp) for f in (0.002, 0.005, 0.01, 0.02, 0.06, 0.15, 0.3, 0.5, 0.8)
           for th in (0.01, 0.1, 0.5, 1.2) for rp in (0.005, 0.05, 0.2)]


def branch_minimum(P, N, branch, warm=None):
    """Lowest dome-energy minimum for N dimers on one branch.

    Returns (u, E_kT, interior).  E is at the reference concentration
    c = c_sat (partition term N mu0), which does not affect the shape.
    """
    lo, hi = BRANCHES[branch]
    # optimise in ln(phi): phi spans decades and is badly scaled against theta and
    # rp, and with phi itself the line search steps over the weak shallow minimum
    bounds = [(np.log(lo), np.log(hi)), THETA_BOUNDS, RP_BOUNDS_UM]
    obj = lambda v: _obj((np.exp(v[0]), v[1], v[2]), P, N, P.c_sat)
    starts = [] if warm is None else [warm]
    starts += [s for s in _STARTS if lo <= s[0] <= hi]
    best = None
    for u0 in starts:
        v0 = np.array([np.log(u0[0]), u0[1], u0[2]], float)
        v0 = np.clip(v0, [b[0] for b in bounds], [b[1] for b in bounds])
        r = optimize.minimize(obj, v0, method="L-BFGS-B", bounds=bounds,
                              options=dict(ftol=1e-13, gtol=1e-9, maxiter=1000))
        if best is None or r.fun < best.fun - 1e-9:
            best = r
    u = np.array([np.exp(best.x[0]), best.x[1], best.x[2]])
    interior = (u[0] - lo > EDGE_TOL) and (hi - u[0] > EDGE_TOL)
    return u, best.fun, interior


def scan_shapes(P, Ns, branches=("low", "high")):
    """Shapes on the given branches for each N (ascending).  Returns (Ns, dict)."""
    Ns = np.asarray(sorted(Ns), float)
    out = {}
    for b in branches:
        U = np.full((len(Ns), 3), np.nan)
        ok = np.zeros(len(Ns), bool)
        warm = None
        for i, N in enumerate(Ns):
            u, _, interior = branch_minimum(P, N, b, warm)
            U[i], ok[i] = u, interior
            warm = u if interior else None
        out[b] = (U, ok)
    return Ns, out


def evaluate(P, N, u, n_tot, length=LENGTH):
    """All energy terms (kT) of a dome with shape u, in a closed segment of n_tot dimers."""
    rm, th, rp = decode(P, u, N)
    c0 = conc_of(P, n_tot, length)
    t = {k: v / P.KBT for k, v in energy_terms(P, rm, th, rp, N, c0).items()}
    n_b = n_tot - N
    t["bulk"] = xlogy(n_b, n_b / n_tot) + N          # ideal-bulk free energy change, kT
    t["total"] = sum(t[k] for k in TERMS) + t["bulk"]
    # the paper's definition: partition term at the current bulk c(N), no bulk term
    c = conc_of(P, n_b, length)
    t["total_cN"] = (sum(t[k] for k in TERMS) - t["chem_partition"]
                     + N * (P.mu0 / P.KBT + np.log(P.c_sat / c)))
    area = dome_area(rm, th)
    phi = N / (area * P.phisat)
    t.update(rm=rm, theta=th, rp=rp, phi=phi, area=area, saddle_area=saddle_area(rm, th, rp),
             mu_dome=mu_dome(P, 1.0 / rm, phi) / P.KBT,
             conc=conc_of(P, n_b, length))
    return t


def landscape(P, n_tot, Ns=None, shapes=None, length=LENGTH, refine=True):
    """Table of both branches over N for a closed segment holding n_tot dimers.

    Rows: one per N (kind = 'scan'), then the minimum of each branch refined in
    N (kind = 'min_low', 'min_high'; omitted if the branch has no interior
    minimum).  Columns follow compute_geom.py: L*/H* prefixes for the low and
    high branches; energies in kT:
      lowTotal, highTotal        closed-system free energy G(N) (see module doc)
      lowTotal_cN, highTotal_cN  the paper's definition (partition term at c(N))
      ME BE EN TE AG CON STE SBE mismatch, dome bending, entropy, dome tension,
                                 aggregation, radial-gap constraint, saddle
                                 tension, saddle bending
      CE                         partition term + ideal-bulk term
      BULK                       ideal-bulk term alone
      MPot                       mu_dome, potential of a bound dimer (kT)
      Rm Theta Rp Phi            shape (m, rad, m) and areal fraction
      ok                         the branch has an interior minimum at this N
    The refined minima of each branch are the rows with kind = min_low /
    min_high (the paper code stored them as the last two rows).
    """
    import pandas as pd
    if shapes is None:
        if Ns is None:
            Ns = default_Ns(n_tot)
        Ns, shapes = scan_shapes(P, Ns)
    else:
        Ns, shapes = shapes
    keep = Ns < n_tot
    Ns = Ns[keep]
    rows = [dict(kind="scan", phitot=N) for N in Ns]
    for b, pre in (("low", "L"), ("high", "H")):
        if b not in shapes:
            continue
        U, ok = shapes[b]
        U, ok = U[keep], ok[keep]
        for i, N in enumerate(Ns):
            rows[i].update(_cols(P, N, U[i], ok[i], n_tot, pre, length))
    df = pd.DataFrame(rows)
    if refine:
        extra = []
        for b, pre in (("low", "L"), ("high", "H")):
            if b not in shapes:
                continue
            r = _refine_min(P, df, b, pre, n_tot, length)
            if r is not None:
                extra.append(r)
        df = pd.concat([df, pd.DataFrame(extra)], ignore_index=True)
    return df


_NAMES = dict(mismatch="ME", dome_bending="BE", entropy="EN", dome_tension="TE",
              aggregation="AG", radial_gap="CON", saddle_tension="STE",
              saddle_bending="SBE", bulk="BULK")


def _cols(P, N, u, ok, n_tot, pre, length):
    tot = "lowTotal" if pre == "L" else "highTotal"
    if not ok:
        return {tot: np.nan, f"{pre}ok": False}
    t = evaluate(P, N, u, n_tot, length)
    c = {f"{pre}{v}": t[k] for k, v in _NAMES.items()}
    c[f"{pre}CE"] = t["chem_partition"] + t["bulk"]       # all concentration-dependent terms
    c[f"{pre}MPot"] = t["mu_dome"]
    c.update({f"{pre}Rm": t["rm"], f"{pre}Theta": t["theta"], f"{pre}Rp": t["rp"],
              f"{pre}Phi": t["phi"], f"{pre}ok": True, tot: t["total"],
              f"{tot}_cN": t["total_cN"],
              f"{pre}u0": u[0], f"{pre}u1": u[1], f"{pre}u2": u[2]})
    return c


def _refine_min(P, df, branch, pre, n_tot, length):
    tot = "lowTotal" if pre == "L" else "highTotal"
    e = df[tot].to_numpy()
    if not np.isfinite(e).any():
        return None
    i = int(np.nanargmin(e))
    Ns = df["phitot"].to_numpy()
    if i == 0 or not np.isfinite(e[i - 1]):
        return None                                   # minimum at the start of the branch
    if i < len(e) - 1 and np.isfinite(e[i + 1]):
        hi = Ns[i + 1]
    elif branch == "high" and i == len(e) - 1:
        # the sharp minimum can lie between the last grid point and n_tot (the
        # dome takes up nearly all the IRSp53); G rises steeply as n_b -> 0
        hi = n_tot - 1e-3
    else:
        return None                                   # branch ends before its minimum
    warm = df.loc[i, [f"{pre}u0", f"{pre}u1", f"{pre}u2"]].to_numpy(float)

    def g(N):
        u, _, ok = branch_minimum(P, N, branch, warm)
        return evaluate(P, N, u, n_tot, length)["total"] if ok else 1e30

    r = optimize.minimize_scalar(g, bounds=(Ns[i - 1], hi), method="bounded",
                                 options=dict(xatol=0.5))
    u, _, ok = branch_minimum(P, r.x, branch, warm)
    row = dict(kind=f"min_{branch}", phitot=r.x)
    row.update(_cols(P, r.x, u, ok, n_tot, pre, length))
    return row


def ntot_of(P, c_uM, length=LENGTH):
    """Number of dimers (rounded) in the segment at total concentration c_uM."""
    return float(round(c_uM * 1e-3 * NA * v_cyt(P, length)))


def default_Ns(n_max):
    """phitot grid: prob_comp.py's linspace(1, n_tot, 300), plus a log grid for small
    domes and points approaching n_tot, where the sharp minimum lies."""
    near_end = n_max - np.geomspace(0.5, 0.05 * n_max, 12)
    return np.unique(np.concatenate([np.linspace(1, n_max, 300), np.geomspace(1, 200, 40), near_end]))
