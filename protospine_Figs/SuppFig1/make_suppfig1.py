#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Supp Fig 1: choice of the mechanical parameters.

Second-order model, 20 um closed dendrite, k-hat 80 kT, mu0 -6.0 kcal/mol
(../paramset.py).

A  Error between the simulated steady state and the landscape minimum, against
   k_agg: for each k_agg and each concentration of CONC_A, a single-dome
   simulation started from a preformed dome holding half of all the IRSp53
   (as Fig 2 F; protospine_2nd_order Dendrite, numpy backend, state at 299 s),
   and the minimum E_min of the sharp branch of the landscape (../landscape.py).
       error = 100/n sum_i |E_sim,i - E_min,i| / |E_min,i|
   over the n concentrations where both exist.
B, C  Energy G against the number of bound dimers phi_tot on the sharp branch
   at 0.2 uM, for k_agg -40 (Figs 1-3; B) and -60 (Fig 5; C); inset: the
   shallow branch. From Fig 1's stored landscapes (../Fig1/data).

    python3 make_suppfig1.py            # -> SuppFig1.png, from data/ and ../Fig1/data/
    python3 make_suppfig1.py --runs     # redo A's simulations and landscapes (~15 min on 16 cores)
"""
import argparse
import multiprocessing as mp
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.dirname(HERE)
sys.path.insert(0, FIGS)
sys.path.insert(0, os.path.join(FIGS, "Fig2"))
sys.path.insert(0, os.path.dirname(FIGS))

import make_fig2_data as F2                    # noqa: E402  (run_sim, names, KHAT, MU0, READ_TIME)

DATA = os.path.join(HERE, "data")
FIG1_DATA = os.path.join(FIGS, "Fig1", "data")
KHAT = F2.KHAT
KAGG_A = [-20.0, -30.0, -40.0, -50.0, -60.0, -70.0, -80.0]
CONC_A = list(F2.CONC_F)                       # uM, as Fig 2 F
KAGG_BC = (-40.0, -60.0)
CONC_BC = 0.2                                  # uM (Fig 1's lower concentration)


def run_landscape(kagg):
    """Sharp-branch landscape at kagg for every concentration of CONC_A."""
    F2._single_thread()
    import landscape as L
    t0 = time.time()
    P = L.params(kagg, KHAT)
    ntots = sorted(L.ntot_of(P, c) for c in CONC_A)
    near_end = [n - np.geomspace(0.5, 0.05 * n, 12) for n in ntots]
    Ns = np.unique(np.concatenate([np.linspace(1, max(ntots), 400), np.geomspace(1, 200, 40)] + near_end))
    shapes = L.scan_shapes(P, Ns, branches=("high",))
    for n in ntots:
        L.landscape(P, n, shapes=shapes).to_csv(F2.landscape_name(DATA, kagg, KHAT, n), index=False)
    return f"landscape {kagg}", time.time() - t0


def run_sim(job):
    _, dt, status = F2.run_sim(job, DATA, True, False)
    return f"sim {job[:2]}", dt


def make_data(jobs):
    os.makedirs(DATA, exist_ok=True)
    t0 = time.time()
    with mp.get_context("spawn").Pool(jobs) as pool:
        res = [pool.apply_async(run_landscape, (k,)) for k in KAGG_A]
        res += [pool.apply_async(run_sim, ((k, c, True),)) for k in KAGG_A for c in CONC_A]
        for i, r in enumerate(res, 1):
            name, dt = r.get()
            print(f"[{i}/{len(res)}] {name}: {dt:.0f} s (elapsed {time.time() - t0:.0f} s)", flush=True)


def error_table():
    import landscape as L
    rows = []
    for k in KAGG_A:
        P = L.params(k, KHAT)
        for c in CONC_A:
            n = L.ntot_of(P, c)
            lm = pd.read_csv(F2.landscape_name(DATA, k, KHAT, n)).set_index("kind")
            e_min = lm.loc["min_high", "highTotal"] if "min_high" in lm.index else np.nan
            df = pd.read_csv(F2.sim_name(DATA, k, KHAT, c, True))
            s = df.iloc[int(np.searchsorted(df["time"].to_numpy(), F2.READ_TIME, side="right")) - 1]
            e_sim = s["energy"] if s["phitot"] > 0 else np.nan
            rows.append(dict(kagg=k, conc=c, E_sim=e_sim, E_min=e_min, N_sim=s["N"],
                             N_min=lm.loc["min_high", "phitot"] if "min_high" in lm.index else np.nan))
    t = pd.DataFrame(rows)
    t["err"] = 100 * (t.E_sim - t.E_min).abs() / t.E_min.abs()
    return t


def landscape_panel(ax, kagg, inset_pos):
    import landscape as L
    P = L.params(kagg, KHAT)
    n = L.ntot_of(P, CONC_BC)
    df = pd.read_csv(os.path.join(FIG1_DATA, f"landscape_kagg{kagg}_khat{KHAT}_ntot{n}.csv"))
    sc = df[df.kind == "scan"]
    hi = sc[sc.Hok.astype(bool)]
    ax.plot(hi.phitot, hi.highTotal / 1e3, "k", lw=2)
    mh = df[df.kind == "min_high"].iloc[0]
    ax.plot(mh.phitot, mh.highTotal / 1e3, "o", color="b")
    ax.annotate("$E_{sharp}^{min}$" + f" = {mh.highTotal:.0f} kT", (mh.phitot, mh.highTotal / 1e3),
                xytext=(30, -50) if kagg == -40.0 else (-15, 45), textcoords="offset points",
                ha="left" if kagg == -40.0 else "right",
                arrowprops=dict(arrowstyle="->", color="b"))
    ax.set_xlabel(r"$\phi_{tot}$ (dimers)")
    ax.set_ylabel("G ($10^3$ kT)")
    ax.set_xlim(0, n)
    ax.set_ylim(1.7 * mh.highTotal / 1e3, max(0.25 * abs(mh.highTotal) / 1e3, 0.05))
    ax.axhline(0, color="0.6", lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(f"k_agg {kagg:g}, {CONC_BC} µM", fontsize=13)
    lo = sc[sc.Lok.astype(bool)]
    ins = ax.inset_axes(inset_pos)
    ml = df[df.kind == "min_low"]
    xmax = 4 * ml.phitot.iloc[0] if len(ml) else lo.phitot.max()
    w = lo[lo.phitot <= xmax]
    ins.plot(w.phitot, w.lowTotal, "k-.", lw=1.5)
    if len(ml):
        ins.plot(ml.phitot.iloc[0], ml.lowTotal.iloc[0], "o", color="b")
        ins.set_title("$E_{shallow}^{min}$" + f" = {ml.lowTotal.iloc[0]:.2f} kT", fontsize=10)
    ins.set_xlabel(r"$\phi_{tot}$", fontsize=10, labelpad=1)
    ins.set_ylabel("G (kT)", fontsize=10, labelpad=1)
    ins.tick_params(labelsize=9)
    return mh, ml


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs", action="store_true", help="redo A's simulations and landscapes")
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--out", default=os.path.join(HERE, "SuppFig1.png"))
    a = ap.parse_args()
    if a.runs or not os.path.isdir(DATA):
        make_data(a.jobs)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t = error_table()
    t.to_csv(os.path.join(HERE, "panelA_errors.csv"), index=False, float_format="%.6g")
    err = t.groupby("kagg").agg(err=("err", "mean"), n=("err", "count")).reset_index()

    plt.rcParams.update({"font.size": 13})
    fig, ax = plt.subplots(1, 3, figsize=(19, 5.6), gridspec_kw=dict(wspace=0.3))
    fig.subplots_adjust(left=0.05, right=0.98, top=0.88, bottom=0.14)
    aA = ax[0]
    aA.plot(err.kagg, err.err, "ko-", lw=2, ms=7)
    for _, r in err.iterrows():
        if r.n < len(CONC_A):
            aA.annotate(f"{int(r.n)}/{len(CONC_A)}", (r.kagg, r.err), xytext=(0, 8),
                        textcoords="offset points", ha="center", fontsize=10)
    for k in err.kagg[err.n == 0]:
        aA.annotate("no sharp\nminimum", (k, 0), xytext=(0, 12), textcoords="offset points",
                    ha="center", fontsize=10)
    aA.set_xlabel("$k_{agg}$")
    aA.set_ylabel("Error (%)")
    aA.set_xticks(KAGG_A)
    aA.invert_xaxis()
    aA.set_ylim(bottom=0)
    aA.text(0.03, 0.97, r"Error = $\frac{100}{n}\sum_i \frac{|E_{sim,i} - E_{min,i}|}{|E_{min,i}|}$",
            transform=aA.transAxes, va="top", fontsize=13)
    aA.spines[["top", "right"]].set_visible(False)
    res = [landscape_panel(ax[1 + i], k, [0.08, 0.15, 0.3, 0.2]) for i, k in enumerate(KAGG_BC)]
    for a_, lab in zip(ax, "ABC"):
        a_.text(-0.12, 1.06, lab, transform=a_.transAxes, fontsize=22, fontweight="bold")
    fig.savefig(a.out, dpi=150)
    print(a.out)
    print(t.round(2).to_string(index=False))
    print(err.round(2).to_string(index=False))
    for k, (mh, ml) in zip(KAGG_BC, res):
        print(f"k_agg {k}: sharp min {mh.highTotal:.1f} kT at {mh.phitot:.0f}; shallow min "
              + (f"{ml.lowTotal.iloc[0]:.2f} kT at {ml.phitot.iloc[0]:.1f}" if len(ml) else "none"))


if __name__ == "__main__":
    main()
