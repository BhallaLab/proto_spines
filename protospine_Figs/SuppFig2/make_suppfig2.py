#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Supp Fig 2: free energy of merging domes.

Second-order model, 20 um closed dendrite, k-hat 80 kT, mu0 -6 kcal/mol. The
closed-system free energy of a set of domes is

    G = sum over domes of their energy terms at the initial bulk c0
        + n_b ln(n_b / n_tot) + N,        N = bound dimers, n_b = n_tot - N

(the landscape's G of ../landscape.py summed over domes: the partition term is
linear in N, so one bulk term covers them all). At fixed N the bulk and
partition terms cancel, so the energy change of a merger at fixed N depends
only on the shapes, not on the concentration.

A  Merging at fixed N, k_agg -40: G(one dome of M dimers) - 2 G(dome of M/2),
   each at its lowest-energy (sharp-branch) shape, against M. The best shapes
   of large domes sit on the theta limit of the shape search: theta <= 1.5 and
   theta <= 2.2 are shown, and the inset draws the best 3409-dimer dome under
   each. Past theta ~ pi/2 the dome overhangs and the saddle formulas no longer
   describe a real shape (unbounded theta runs the energy off to -1e9 kT).
   Points: the mergers of B and C at their own sizes (C at k_agg -60, its own curve).
B  Small domes merge (0.8 uM, k_agg -40; seeds 0.3 um apart, placed together).
C  A late merger (Fig 3's 4-seed run at 1.0 uM, k_agg -60, seeds 0.3 um and 2 s
   apart; run to 600 s): two large domes merge at ~149 s, when G is within 5%
   of its value at 600 s.
   B, C: energy of each dome (its own terms) and G around the merger, from runs
   with shape updates every 0.01 s around the merger (0.2 s elsewhere); inset:
   G over the first 400 s.
D  Mergers in Fig 5 (prod1, kcat 50, correlated input, as panel H): the
   driver logs no merges there; a dome that vanishes into a neighbour's bound
   region ('absorbed') is one. Every one pairs a dome with a fresh nucleus
   (8-21 dimers, 5-95%). Histogram of the merged content; the fixed-N energy
   change of each at Fig 5's k_agg -60 (all negative).

    python3 make_suppfig2.py                 # -> SuppFig2.png, from data/
    python3 make_suppfig2.py --runs          # redo the runs of B and C (~3 min, 2 cores)
    python3 make_suppfig2.py --energies      # redo panel A and the E(N) tables (~5 min)
    python3 make_suppfig2.py --fig5 DIR      # redo D's merger table from the full prod1
                                             # screen (DIR = ../Fig5/runs/prod1)
"""
import argparse, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
for p in ("..", os.path.join("..", ".."), os.path.join("..", "Fig2")):
    sys.path.insert(0, os.path.join(HERE, p))
import landscape as L                                             # noqa: E402
from protospine_2nd_order.energy import energy_terms, ProtoSpine  # noqa: E402

DATA = os.path.join(HERE, "data")
KHAT = 80.0
RUNS = {      # panel: run settings; fine = window of 0.01 s shape updates (s)
    "B": dict(conc=0.8, kagg=-40.0, ns=2, spacing=0.3, delay=0.0, fine=(2.0, 6.0)),   # small domes
    "C": dict(conc=1.0, kagg=-60.0, ns=4, spacing=0.3, delay=2.0, fine=(146.0, 153.0)),  # late merger
}
RUNTIME, FINE_DT = 600.0, 0.01
INSET_T = 400.0     # inset time axis of B and C (s)
SIZES = np.arange(400, 8401, 200)
LIMITS = (1.5, 2.2)
INSET_N = 3409                                   # the dome drawn in A's inset (C's merger)
C_TOT, C_GREY = "#222222", "#888888"
C_LIM = {1.5: "#1f5fa8", 2.2: "#e07b39"}
C_DOME = ("#1f77b4", "#d62728")
C_NUC, C_OLD = "#7b9e3a", "#9467bd"


def run_file(k):
    return os.path.join(DATA, f"merge_{k}.csv")


# ----------------------------------------------------------------------- runs
def run_merger(k):
    """One merger run: 0.2 s shape updates, 0.01 s in the fine window."""
    import make_fig2_data as F
    from protospine_2nd_order.events import run_one
    s = RUNS[k]
    d = run_one(None, s["conc"], s["spacing"], ns=s["ns"], delay=s["delay"], runtime=s["fine"][0],
                settle=1.0, dt=1e-3, D_um2=F.D_CYT, khat=KHAT, k_agg=s["kagg"], mu0=F.MU0)
    d.shape_dt = FINE_DT
    d.run(s["fine"][1])
    d.shape_dt = 0.2
    d.run(RUNTIME)
    rows = [dict(time=rec["time"], uid=uid, n_spines=len(rec["uid"]),
                 **{c: rec[c][i] for c in ("location", "phitot", "phi", "theta", "hmean", "rp", "sstart", "height")})
            for rec in d.shape_log for i, uid in enumerate(rec["uid"])]
    pd.DataFrame(rows).to_csv(run_file(k), index=False, float_format="%.7g")
    return k


# ------------------------------------------------------------------- energies
def best(P, N, limit, branch="high"):
    """(energy terms in kT without the bulk term, decoded shape) of the
    lowest-energy dome of N dimers on a branch, with theta <= limit."""
    L.THETA_BOUNDS = (0.01, limit)
    u, _, _ = L.branch_minimum(P, N, branch)
    t = L.evaluate(P, N, u, 1e4)                  # n_tot only sets the partition offset,
    return sum(t[k] for k in L.TERMS), t          # which cancels at fixed N


def e_table(args):
    kagg, limit, N = args
    P = L.params(kagg, KHAT)
    return dict(kagg=kagg, limit=limit, N=N, E_low=best(P, N, limit, "low")[0],
                E_high=best(P, N, limit, "high")[0])


def make_energies():
    """E(N) tables: k_agg -40 (both limits) and -60 (limit 1.5), both branches."""
    from multiprocessing import Pool
    Ns = np.unique(np.r_[np.arange(5, 60, 5), np.geomspace(60, 9000, 70).round(), SIZES / 2, SIZES])
    jobs = [(-40.0, lim, N) for lim in LIMITS for N in Ns] + [(-60.0, 1.5, N) for N in Ns]
    with Pool(min(12, os.cpu_count())) as p:
        e = pd.DataFrame(p.map(e_table, jobs))
    e["E"] = e[["E_low", "E_high"]].min(axis=1)
    e.to_csv(os.path.join(DATA, "E_best.csv"), index=False, float_format="%.8g")


def E_of(e, kagg, limit):
    x = e[(e.kagg == kagg) & (e.limit == limit)].sort_values("N")
    return lambda n: np.interp(n, x.N, x.E)


def run_energies(k):
    """Per-dome energies (own terms, kT) and G per update of a merger run."""
    s = RUNS[k]
    P = L.params(s["kagg"], KHAT)
    n_tot = s["conc"] * 1e-3 * L.NA * L.v_cyt(P)
    c0 = L.conc_of(P, n_tot)
    d = pd.read_csv(run_file(k))
    d["E"] = [sum(v for kk, v in energy_terms(P, 1.0 / r.hmean, r.theta, r.rp, r.phitot, c0).items()
                  if kk in L.TERMS) / P.KBT for r in d.itertuples()]
    g = d.groupby("time")
    N = g.phitot.sum()
    G = g.E.sum() + (n_tot - N) * np.log((n_tot - N) / n_tot) + N
    return d, pd.DataFrame(dict(G=G, N=N, n=g.uid.nunique()))


def find_merger(d, s, fine):
    """The merger in the fine window: the last update with two domes before the
    count drops, and the survivor taking the lost dome's dimers."""
    w = s[(s.index >= fine[0]) & (s.index <= fine[1])]
    for t0, t1 in zip(w.index[:-1], w.index[1:]):
        if w.n[t1] < w.n[t0]:
            a, b = d[d.time == t0], d[d.time == t1]
            gone = a[~a.uid.isin(b.uid)].iloc[0]
            surv = b.loc[(b.location - gone.location).abs().idxmin()]
            other = a[a.uid == surv.uid]
            if len(other) and surv.phitot - other.phitot.iloc[0] > 0.5 * gone.phitot:
                return dict(t=t0, t1=t1, uids=(other.uid.iloc[0], gone.uid), NA=other.phitot.iloc[0],
                            NB=gone.phitot, thA=other.theta.iloc[0], thB=gone.theta,
                            N1=surv.phitot, th1=surv.theta, G0=s.G[t0], G1=s.G[t1])
    raise SystemExit("no merger in the fine window")


# ------------------------------------------------------------------ Fig 5 (E)
def fig5_mergers(folder):
    """Mergers in the prod1 kcat-50 correlated runs: each 'absorbed' dome, the
    neighbour that took it (nearest dome alive then, within 1 um) and that
    neighbour's size at the time (N at birth if it was born within 0.5 s:
    a fresh nucleus, less the absorbed dome's dimers if its record already
    holds them; else its last trajectory sample, every 1 s)."""
    d = pd.read_csv(os.path.join(folder, "domes.csv.gz"))
    s = pd.read_csv(os.path.join(folder, "summary.csv"))
    runs = pd.read_csv(os.path.join(folder, "runs.csv"))
    for x in (d, s, runs):
        x["key"] = x.run.str.rstrip("_")
    s = s.merge(runs[["key", "run_id"]], on="key")
    k50 = s[np.isclose(s.kcat, 50) & (s["corr-p"] > 0) & np.isclose(s.edge, 2.0)]
    d = d.merge(k50[["key", "run_id"]], on="key")
    tr = pd.concat(c[c.run_id.isin(k50.run_id)] for c in
                   pd.read_csv(os.path.join(folder, "traj.csv.gz"), chunksize=2_000_000))
    rows = []
    for rid, g in d.groupby("run_id"):
        T = tr[tr.run_id == rid]
        for a in g[g.end == "absorbed"].itertuples():
            t = a.last
            alive = g[(g.birth <= t + 0.25) & (g["last"] > t) & (g.uid != a.uid)]
            if alive.empty:
                continue
            b = alive.loc[(alive.x_mean - a.x_last).abs().idxmin()]
            if abs(b.x_mean - a.x_last) > 1.0:
                continue
            newborn = b.birth > t - 0.5
            if newborn:
                Nb = b.N_birth
                if Nb >= a.N_last:       # the record was born holding the old dome's dimers
                    Nb -= a.N_last       # (see make_fig5's stitch): the nucleus is the rest
            else:
                tb = T[(T.uid == b.uid) & (T.t <= t + 1e-6)]
                if tb.empty:
                    continue
                Nb = tb.N.iloc[-1]
            rows.append(dict(run_id=rid, t=t, x=a.x_last, N_absorbed=a.N_last, N_taker=Nb,
                             taker_newborn=newborn))
    m = pd.DataFrame(rows)
    m["M"] = m.N_absorbed + m.N_taker
    m.to_csv(os.path.join(DATA, "fig5_mergers_kcat50.csv"), index=False, float_format="%.6g")


# ----------------------------------------------------------------------- plot
def merger_panel(ax, k, d, s, m):
    lo, hi = m["t"] - 1.0, m["t"] + 2.5
    w = s[(s.index >= lo) & (s.index <= hi)]
    for uid, col, lab in zip(m["uids"], C_DOME, ("dome 1", "dome 2")):
        x = d[(d.uid == uid) & (d.time >= lo) & (d.time <= m["t"])]
        ax.plot(x.time, x.E, color=col, lw=1.8, marker=".", ms=3, label=f"{lab} ({x.phitot.iloc[-1]:.0f})")
    ax.plot(w.index, w.G, color=C_TOT, lw=2, marker=".", ms=3, label="total G")
    ax.axvline(m["t"], color=C_GREY, lw=1, ls=":")
    ax.text(m["t"], 0.5, " merger", transform=ax.get_xaxis_transform(), fontsize=11,
            color="0.3", ha="left", va="center")
    ax.set_xlim(lo, hi)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Energy (kT)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=10, loc="upper right", bbox_to_anchor=(1.0, 0.5))
    ins = ax.inset_axes([0.62, 0.64, 0.36, 0.31])
    s4 = s[s.index <= INSET_T]
    ins.plot(s4.index, s4.G / 1e3, color=C_TOT, lw=1.2)
    ins.set_xlim(0, INSET_T)
    ins.axvline(m["t"], color=C_GREY, lw=0.8, ls=":")
    ins.set_xlabel("Time (s)", fontsize=9, labelpad=1)
    ins.set_ylabel("G (10³ kT)", fontsize=9, labelpad=1)
    ins.tick_params(labelsize=8)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs", action="store_true", help="redo the runs of B and C")
    ap.add_argument("--energies", action="store_true", help="redo the E(N) tables")
    ap.add_argument("--fig5", metavar="DIR", help="redo D's merger table from this prod1 folder")
    ap.add_argument("--out", default=os.path.join(HERE, "SuppFig2.png"))
    a = ap.parse_args()
    os.makedirs(DATA, exist_ok=True)
    if a.runs or not all(os.path.exists(run_file(k)) for k in RUNS):
        from multiprocessing import Pool
        with Pool(len(RUNS)) as p:
            print("runs done:", p.map(run_merger, list(RUNS)))
    if a.energies or not os.path.exists(os.path.join(DATA, "E_best.csv")):
        make_energies()
    if a.fig5:
        fig5_mergers(a.fig5)
    e = pd.read_csv(os.path.join(DATA, "E_best.csv"))
    m5 = pd.read_csv(os.path.join(DATA, "fig5_mergers_kcat50.csv"))
    n_rename = (np.minimum(m5.N_absorbed, m5.N_taker) < 5).sum()   # a partner of < 5 dimers:
    m5 = m5[np.minimum(m5.N_absorbed, m5.N_taker) >= 5]             # re-identification, not a merger
    E5 = E_of(e, -60.0, 1.5)
    m5["dG"] = E5(m5.M) - E5(m5.N_absorbed) - E5(m5.N_taker)

    plt.rcParams.update({"font.size": 13})
    fig = plt.figure(figsize=(15, 11))
    gs = fig.add_gridspec(2, 2, hspace=0.3, wspace=0.25, left=0.08, right=0.98, top=0.95, bottom=0.07)
    axA = fig.add_subplot(gs[0, 0])
    for lim in LIMITS:
        E = E_of(e, -40.0, lim)
        axA.plot(SIZES, E(SIZES) - 2 * E(SIZES / 2), color=C_LIM[lim], lw=2, label=f"k_agg −40, θ ≤ {lim:g}")
    E = E_of(e, -60.0, 1.5)
    axA.plot(SIZES, E(SIZES) - 2 * E(SIZES / 2), color=C_LIM[1.5], lw=1.5, ls="--", label="k_agg −60, θ ≤ 1.5")
    axA.axhline(0, color="k", lw=0.8)
    axA.set_xlabel("Merged dome content (dimers)")
    axA.set_ylabel("ΔG of merging at fixed N (kT)")
    axA.spines[["top", "right"]].set_visible(False)

    summ, axes = [], {}
    for j, k in enumerate(RUNS):
        d, s = run_energies(k)
        m = find_merger(d, s, RUNS[k]["fine"])
        Ek = E_of(e, RUNS[k]["kagg"], 1.5)
        m["fixed"] = Ek(m["NA"] + m["NB"]) - Ek(m["NA"]) - Ek(m["NB"])
        ax = fig.add_subplot(gs[0, 1] if k == "B" else gs[1, 0])
        merger_panel(ax, k, d, s, m)
        axes[k] = ax
        axA.plot(m["NA"] + m["NB"], m["fixed"], "o", color=C_LIM[1.5], ms=8, mfc="white", mew=2,
                 ls="none")
        axA.annotate(k, (m["NA"] + m["NB"], m["fixed"]), xytext=(-4, 10) if k == "B" else (6, -14), textcoords="offset points",
                     fontsize=12, fontweight="bold")
        summ.append(f"{k}: merger after {m['t']:.2f} s: {m['NA']:.0f} + {m['NB']:.0f} (theta {m['thA']:.2f}, "
                    f"{m['thB']:.2f}) -> {m['N1']:.0f} (theta {m['th1']:.2f}); G {m['G0']:.0f} -> {m['G1']:.0f} "
                    f"({m['G1'] - m['G0']:+.1f}); fixed-N dG {m['fixed']:+.1f}; G at {s.index[-1]:.0f} s "
                    f"{s.G.iloc[-1]:.0f} ({(m['G0'] - s.G.iloc[-1]) / abs(s.G.iloc[-1]) * 100:+.1f}% from it at the merger)")
    axA.legend(frameon=False, fontsize=10, loc="lower right")

    ins = axA.inset_axes([0.07, 0.47, 0.36, 0.3])          # the best INSET_N dome under each limit
    P40 = L.params(-40.0, KHAT)
    for lim in LIMITS:
        _, t = best(P40, INSET_N, lim)
        sp = ProtoSpine(location=0.0, params=P40, phitot=INSET_N, theta=t["theta"], rm=t["rm"], rp=t["rp"])
        x, y = sp.profile()
        ins.plot(x * 1e6, y * 1e6, color=C_LIM[lim], lw=1.8, label=f"θ = {t['theta']:.1f}")
    ins.set_aspect("equal")
    ins.axhline(0, color=C_GREY, lw=0.6)
    ins.set_title(f"best {INSET_N}-dimer dome", fontsize=9)
    ins.tick_params(labelsize=8)
    ins.set_xlabel("µm", fontsize=8, labelpad=0)
    ins.legend(frameon=False, fontsize=8, loc="upper right", handlelength=1.2)
    L.THETA_BOUNDS = (0.01, 1.5)

    axE = fig.add_subplot(gs[1, 1])
    bins = np.arange(0, m5.M.max() + 100, 100)
    old = m5[m5.taker_newborn]
    nuc = m5[~m5.taker_newborn]
    axE.hist([nuc.M, old.M], bins=bins, stacked=True, color=[C_NUC, C_OLD],
             label=[f"a nucleus absorbed into a dome (n {len(nuc)})",
                    f"a dome folded into a newborn nucleus (n {len(old)})"])
    cross = np.interp(0, E5(SIZES) - 2 * E5(SIZES / 2), SIZES)
    axE.set_xlabel("Merged dome content (dimers)")
    axE.set_ylabel("Mergers")
    axE.spines[["top", "right"]].set_visible(False)
    axE.legend(frameon=False, fontsize=11, loc="upper right")
    axE.set_ylim(0, 1.7 * np.histogram(m5.M, bins)[0].max())
    for ax, lab in ((axA, "A"), (axes["B"], "B"), (axes["C"], "C"), (axE, "D")):
        ax.text(-0.12, 1.05, lab, transform=ax.transAxes, fontsize=22, fontweight="bold")
    fig.savefig(a.out, dpi=150)
    print(a.out)
    for lim in LIMITS:
        E = E_of(e, -40.0, lim)
        dg = E(SIZES) - 2 * E(SIZES / 2)
        print(f"A: k_agg -40, theta <= {lim}: crossover {np.interp(0, dg, SIZES):.0f} dimers")
    dg = E5(SIZES) - 2 * E5(SIZES / 2)
    print(f"A: k_agg -60, theta <= 1.5: crossover {np.interp(0, dg, SIZES):.0f} dimers")
    print("\n".join(summ))
    sm = np.minimum(m5.N_absorbed, m5.N_taker)
    print(f"D: {len(m5)} mergers ({len(nuc)} nucleus into dome, {len(old)} dome into newborn; {n_rename} with a "
          f"partner < 5 left out); content {m5.M.min():.0f}-{m5.M.max():.0f} (median {m5.M.median():.0f}); "
          f"smaller partner {sm.quantile(0.05):.0f}-{sm.quantile(0.95):.0f} (5-95%); fixed-N dG "
          f"{m5.dG.min():.1f} to {m5.dG.max():.1f} kT (median {m5.dG.median():.1f}); equal-halves crossover {cross:.0f}")


if __name__ == "__main__":
    main()
