# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""
Effect of GTP hydrolysis on proto-spine stability (NUCLEATION.md, section 9).

A dome holds N_T GTP-form and N_D GDP-form IRSp53 dimers (turnover option 7.2),
GDP fraction f = N_D / N.  Hydrolysis may change two properties of a dimer:

  (a) aggregation: the GDP form aggregates with relative strength alpha, via
      the aggregating fraction phi_a = phi_T + alpha * phi_D;
  (b) membrane affinity: its binding free energy is weaker by
      dmu0 = mu0_D - mu0 (kT).

The GDP form cannot rebind from the bulk, so its energy goes on its release
rate:  k_r = Kb * exp(dmu0) * exp(dD),  dD = mu_mod,D(dome) - mu_mod,D(isolated
dimer on flat membrane).  All other energy terms are those of energy.py.

Run from proto_spines/ (about 6 min):
    python3 -m protospine_2nd_order.hydrolysis
"""
from __future__ import annotations

import argparse
import warnings

import numpy as np
from scipy import optimize
from scipy.optimize import brentq

from .energy import PAPER_PARAMS, EnergyParams, dome_area, energy_terms

F_GRID = np.array([0, .1, .2, .3, .4, .5, .6, .7, .8, .85, .9, .95, .98])


def _xlogx(x):
    return x * np.log(x) if x > 0 else 0.0


def energy2_kT(P: EnergyParams, rm, theta, rp, N, f, alpha, conc):
    """Total energy (kT) of a dome with N dimers, GDP fraction f.

    Replaces the one-species entropy, aggregation and partition terms of
    energy_terms() by two-species versions.  The GDP form's own binding energy
    (mu0_D * N_D) is constant at fixed N_D and is left out: it does not affect
    the shape or the GTP form's potential.
    """
    kT = P.KBT
    t = energy_terms(P, rm, theta, rp, N, conc)
    A = dome_area(rm, theta)
    phi = N / (A * P.phisat)
    pT, pD = (1 - f) * phi, f * phi
    pa = pT + alpha * pD
    ent = A * P.phisat * P.kentropy * (_xlogx(pT) + _xlogx(pD) + _xlogx(1 - phi))
    agg = A * P.phisat * kT * (phi + 0.5 * P.k_agg * pa**2 + P.kagg2 * pa**3)
    part = (P.mu0 + P.RT * np.log(P.c_sat / conc)) * (1 - f) * N
    rest = sum(t.values()) - t["entropy"] - t["aggregation"] - t["chem_partition"]
    return (rest + ent + agg + part) / kT


def optimize_shape(P, N, f, alpha, conc):
    """Minimise energy2_kT over (phi, theta, rp) at fixed N, f.  Returns phi, theta, rm, rp (SI)."""
    def obj(u):
        phi, th, rp_um = u
        if not (1e-6 < phi < 1 - 1e-9):
            return 1e30
        A = N / (phi * P.phisat)
        rm = np.sqrt(A / (2 * np.pi * (1 - np.cos(th))))
        e = energy2_kT(P, rm, th, rp_um * 1e-6, N, f, alpha, conc)
        return e if np.isfinite(e) else 1e30

    best = None
    for u0 in [(p, t, r) for p in (0.15, 0.3, 0.5, 0.7) for t in (0.3, 1.0, 1.45) for r in (0.05, 0.3)]:
        r = optimize.minimize(obj, np.array(u0), method="L-BFGS-B",
                              bounds=[(1e-4, 1 - 1e-6), (0.01, 1.5), (0.001, 5.0)])
        if best is None or r.fun < best.fun:
            best = r
    phi, th, rp_um = best.x
    A = N / (phi * P.phisat)
    rm = np.sqrt(A / (2 * np.pi * (1 - np.cos(th))))
    return phi, th, rm, rp_um * 1e-6


def potentials(P, N, f, alpha, conc):
    """At the optimal shape: mu_T (kT, dE/dN_T incl. partition; < 0 means the GTP
    form still binds), dD (kT, release factor exp(dD)), phi, theta, rm."""
    kT = P.KBT
    phi, th, rm, rp = optimize_shape(P, N, f, alpha, conc)
    pT, pD = (1 - f) * phi, f * phi
    pa = pT + alpha * pD
    mis = 0.5 * P.khat / P.phisat * (1 / rm - P.Cp) ** 2 / kT
    mis_flat = 0.5 * P.khat / P.phisat * P.Cp ** 2 / kT
    agg_marg = P.k_agg * pa + 3 * P.kagg2 * pa ** 2
    ks = P.kentropy / kT
    muT = (mis + ks * (np.log(pT) - np.log(1 - phi)) + 1 + agg_marg
           + (P.mu0 + P.RT * np.log(P.c_sat / conc)) / kT)
    muD_mod = mis - ks * np.log(1 - phi) + 1 + alpha * agg_marg
    dD = muD_mod - (mis_flat + 1)
    return muT, dD, phi, th, rm


def grid(P, N=1000, conc=0.8e-3, alphas=(1.0, 0.5, 0.25, 0.1, 0.0), fgrid=F_GRID):
    """{alpha: array of rows (mu_T, dD, phi, theta)} over fgrid."""
    return {a: np.array([potentials(P, N, f, a, conc)[:4] for f in fgrid]) for a in alphas}


def collapse_fraction(tab_a, fgrid=F_GRID):
    """Smallest f at which the dome collapses to a flat dilute state (mu_T > 0 or phi < 0.05)."""
    for f, r in zip(fgrid, tab_a):
        if r[0] > 0 or r[2] < 0.05:
            return f
    return None


def release_rate(tab_a, f, dmu0, Kb=40.0, fgrid=F_GRID):
    return Kb * np.exp(dmu0) * np.exp(np.interp(f, fgrid, tab_a[:, 1]))


def steady_state(tab_a, dmu0, k_hydro=0.05, F=47.9, Kb=40.0, fgrid=F_GRID):
    """Self-consistent f/(1-f) = k_hydro / k_r(f).  Returns f_ss, k_r, N_ss = F (1/k_hydro + 1/k_r).

    Does not check for collapse: if f_ss >= collapse_fraction(), no supplied
    dome exists at these parameters."""
    g = lambda f: f / (1 - f) - k_hydro / release_rate(tab_a, f, dmu0, Kb, fgrid)
    f_ss = brentq(g, 1e-9, fgrid[-1]) if g(fgrid[-1]) > 0 else fgrid[-1]
    k = release_rate(tab_a, f_ss, dmu0, Kb, fgrid)
    return f_ss, k, F * (1 / k_hydro + 1 / k)


def disassembly_time(tab_a, dmu0, N0=1000.0, N_end=30.0, k_hydro=0.05, Kb=40.0,
                     fgrid=F_GRID, t_max=2e5):
    """Supply stopped at t = 0, starting from N0 at the steady GDP fraction.
    dN_T/dt = -k_hydro N_T;  dN_D/dt = k_hydro N_T - k_r(f) N_D.
    Returns (time, 'N<N_end' or 'collapse')."""
    f0 = steady_state(tab_a, dmu0, k_hydro, Kb=Kb, fgrid=fgrid)[0]
    fcol = collapse_fraction(tab_a, fgrid)
    fcol = 2.0 if fcol is None else fcol
    NT, ND, t = N0 * (1 - f0), N0 * f0, 0.0
    while t < t_max:
        f = ND / (NT + ND)
        if f >= fcol:
            return t, "collapse"
        if NT + ND < N_end:
            return t, f"N<{N_end:.0f}"
        k = release_rate(tab_a, min(f, fgrid[-1]), dmu0, Kb, fgrid)
        step = min(0.01 * max(1.0, t / 10), 0.2 / max(k, k_hydro))
        ND += (k_hydro * NT - k * ND) * step
        NT -= k_hydro * NT * step
        t += step
    return t, "not finished"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--paper", default="v2", choices=list(PAPER_PARAMS))
    ap.add_argument("--N", type=float, default=1000.0)
    ap.add_argument("--conc", type=float, default=0.8, help="bulk active dimer, uM")
    ap.add_argument("--k-hydro", type=float, default=0.05)
    ap.add_argument("--F", type=float, default=47.9, help="supply, dimers/s (section 7b)")
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore")
    P = PAPER_PARAMS[a.paper]
    alphas = (1.0, 0.75, 0.5, 0.25, 0.1, 0.0)
    tab = grid(P, a.N, a.conc * 1e-3, alphas)

    print(f"N={a.N:.0f}, c={a.conc} uM: mu_T / dD (kT) / phi at GDP fraction f")
    show = [0.0, 0.5, 0.8, 0.9]
    print("alpha  " + "".join(f"{'f=' + str(f):>24}" for f in show))
    for al in alphas:
        cells = []
        for f in show:
            i = int(np.argmin(abs(F_GRID - f)))
            cells.append(f"{tab[al][i,0]:7.2f}/{tab[al][i,1]:6.2f}/{tab[al][i,2]:.2f}")
        fc = collapse_fraction(tab[al])
        print(f"{al:5.2f}  " + "".join(f"{c:>24}" for c in cells)
              + (f"   collapse at f >= {fc}" if fc is not None else "   no collapse"))

    print(f"\nsteady state with supply F={a.F}/s, k_hydro={a.k_hydro}/s:  f_ss, 1/k_r (s), N_ss;"
          " then disassembly time after supply stops (N0=1000 -> 30)")
    for al in alphas:
        fc = collapse_fraction(tab[al])
        for d in (-8.0, 0.0, 2.0, 5.0, 10.0):
            f_ss, k, Nss = steady_state(tab[al], d, a.k_hydro, a.F)
            t, how = disassembly_time(tab[al], d, k_hydro=a.k_hydro)
            note = "  [f_ss beyond collapse: no supplied dome]" if fc is not None and f_ss >= fc else ""
            print(f"  alpha={al:4.2f} dmu0={d:5.1f}: f_ss={f_ss:.2f} 1/k_r={1/k:9.3g} N_ss={Nss:9.3g}"
                  f"   disassembly {t:9.3g} s ({how}){note}")


if __name__ == "__main__":
    main()
