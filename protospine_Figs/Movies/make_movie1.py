# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Supplementary movie 1: a dome grows along the energy landscape (Fig 1).

Two panels side by side, at one point of the Fig 1 landscape (by default the
point of Fig 1 panel I: k_agg -40, k-hat 80 kT, mu0 -6.0 kcal/mol, 0.2 uM
on 20 um). Left: the shallow branch, from 1 dimer to its end. Right: the sharp
branch, from 1 dimer to 1.2 x its minimum. Each frame shows the shape at that
number of dimers (true scale, and a zoomed copy with the height stretched), the
branch energy with the current point marked, and the bulk IRSp53 left. The
shorter panel holds its last frame.

The shapes and energies are read from the Fig 1 landscape tables
(Fig1/data/, from make_fig1_data.py), so no simulation is needed.

Usage:  python3 make_movie1.py [--kagg -40 --khat 80 --conc 0.2] [--frames 40]
        writes Supp_mov_1.mp4 and .gif here (2400 x 800, 10 fps)
"""
import argparse
import os
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.dirname(HERE)
sys.path.insert(0, FIGS)
sys.path.insert(0, os.path.join(FIGS, "Fig1"))
import paramset  # noqa: E402  (mu0)

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--kagg", type=float, default=-40.0)
ap.add_argument("--khat", type=float, default=80.0)
ap.add_argument("--conc", type=float, default=0.2, help="total IRSp53 (uM): 0.2 or 0.8 on the grid")
ap.add_argument("--frames", type=int, default=40, help="frames per branch")
ap.add_argument("--fps", type=float, default=10.0)
ap.add_argument("--out", default=os.path.join(HERE, "Supp_mov_1"))
a = ap.parse_args()

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.animation import FFMpegWriter  # noqa: E402

import dendShape  # noqa: E402
import landscape as L  # noqa: E402
from make_fig1_data import ntot, out_name  # noqa: E402

plt.rcParams.update({"font.size": 20, "axes.labelsize": 20, "axes.titlesize": 22,
                     "xtick.labelsize": 16, "ytick.labelsize": 16})
DATA = os.path.join(FIGS, "Fig1", "data")
N_TOT = ntot(a.conc)
tab = pd.read_csv(out_name(DATA, a.kagg, a.khat, N_TOT))
scan = tab[tab["kind"] == "scan"].sort_values("phitot").reset_index(drop=True)
mins = tab[tab["kind"] != "scan"].set_index("kind")
BR = {"L": dict(name="Shallow branch", col="b", e="lowTotal", kind="min_low"),
      "H": dict(name="Sharp branch", col="magenta", e="highTotal", kind="min_high")}


def frames_of(p):
    """Rows of the branch to animate: N from 1 to the branch end (L) or 1.2 x the minimum (H)."""
    ok = scan[scan[p + "ok"].astype(bool) & np.isfinite(scan[BR[p]["e"]])]
    if p == "H" and "min_high" in mins.index:
        ok = ok[ok["phitot"] <= 1.2 * mins.loc["min_high", "phitot"]]
    want = np.linspace(ok["phitot"].min(), ok["phitot"].max(), a.frames)
    idx = sorted({int((ok["phitot"] - w).abs().idxmin()) for w in want})
    return scan.loc[idx]


def shape(r, p):
    """Centred profile (x, y in nm) of the dome in row r of branch p."""
    x, y = dendShape.get_shape([0e-6], [r[p + "Theta"]], [1 / r[p + "Rm"]], [r[p + "Rp"]])
    x = np.asarray(x) * 1e3                       # um -> nm
    return x - 0.5 * (x[0] + x[-1]), np.asarray(y) * 1e3


rows = {p: frames_of(p) for p in BR}
prof = {p: [shape(r, p) for _, r in rows[p].iterrows()] for p in BR}
xmax = 1.15 * max(np.abs(x).max() for p in BR for x, _ in prof[p])
ytop = {p: max(1.0, 1.15 * max(y.max() for _, y in prof[p])) for p in BR}
n_frames = max(len(rows[p]) for p in BR)

fig = plt.figure(figsize=(24, 8), dpi=100)
fig.suptitle(rf"$K_{{agg}}$ {a.kagg:g},  $\hat k$ {a.khat:g} $K_BT$,  $\mu_0$ {paramset.MU0:g} kcal/mol,  "
             rf"{a.conc:g} $\mu M$ IRSp53 on 20 $\mu m$ ({N_TOT:.0f} dimers)", fontsize=22, y=0.98)
art = {}
ymax_true = max(ytop.values())
for k, p in enumerate(BR):
    b, x0 = BR[p], 0.5 * k
    fig.text(x0 + 0.05, 0.88, b["name"], color=b["col"], fontsize=24, weight="bold")
    zx = fig.add_axes([x0 + 0.06, 0.52, 0.17, 0.30])          # stretched height
    zx.set_xlim(-xmax, xmax)
    zx.set_ylim(0, ytop[p])
    zx.set_title("height stretched", fontsize=18)
    zx.set_xlabel("x (nm)", fontsize=16)
    zx.set_ylabel("height (nm)", fontsize=16)
    zx.spines[["right", "top"]].set_visible(False)
    zline, = zx.plot([], [], color=b["col"], lw=2)
    ex = fig.add_axes([x0 + 0.30, 0.52, 0.17, 0.30])          # branch energy
    e = scan[["phitot", b["e"]]].dropna()
    e = e[e["phitot"] <= rows[p]["phitot"].max() * 1.05]
    ex.plot(e["phitot"], e[b["e"]], color=b["col"], lw=2, ls="--" if p == "L" else "-")
    if b["kind"] in mins.index:
        m = mins.loc[b["kind"]]
        ex.plot([m["phitot"]], [m[b["e"]]], "kx", ms=10, mew=2)
    ex.set_title("energy (x: minimum)", fontsize=18)
    ex.set_xlabel(r"$\phi_{tot}$ (dimers)", fontsize=16)
    ex.set_ylabel(r"E ($K_BT$)", fontsize=16)
    ex.spines[["right", "top"]].set_visible(False)
    dot, = ex.plot([], [], "o", color="r", mec="k", ms=10)
    ax = fig.add_axes([x0 + 0.06, 0.09, 0.41, 0.28])          # true scale
    ax.set_xlim(-xmax, xmax)
    ax.set_ylim(-0.25 * ymax_true, ymax_true)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x (nm), true scale", fontsize=16)
    ax.spines[["right", "top"]].set_visible(False)
    bulk = ax.axhspan(-0.25 * ymax_true, -0.03 * ymax_true, color="gold", lw=0, zorder=0)
    ax.text(-0.97 * xmax, -0.2 * ymax_true, "bulk IRSp53", fontsize=14, va="bottom")
    line, = ax.plot([], [], color=b["col"], lw=3)
    txt = fig.text(x0 + 0.06, 0.40, "", fontsize=18, va="bottom")
    art[p] = (line, zline, dot, bulk, txt)


def draw(i):
    out = []
    for p in BR:
        j = min(i, len(rows[p]) - 1)                # the shorter branch holds its last frame
        r = rows[p].iloc[j]
        x, y = prof[p][j]
        line, zline, dot, bulk, txt = art[p]
        line.set_data(x, y)
        zline.set_data(x, y)
        dot.set_data([r["phitot"]], [r[BR[p]["e"]]])
        left = (N_TOT - r["phitot"]) / N_TOT
        bulk.set_alpha(0.15 + 0.85 * left)
        txt.set_text(rf"$\phi_{{tot}}$ = {r['phitot']:.0f} dimers,  $\theta$ = {r[p + 'Theta']:.2f},  "
                     f"height {y.max():.0f} nm,  bulk left {100 * left:.0f}%")
        out += [line, zline, dot, txt]
    return out


writer = FFMpegWriter(fps=a.fps, codec="libx264", extra_args=["-pix_fmt", "yuv420p"])
with writer.saving(fig, a.out + ".mp4", dpi=100):
    for i in range(n_frames):
        draw(i)
        writer.grab_frame()
subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", a.out + ".mp4", "-r", f"{a.fps:g}",
                a.out + ".gif"], check=True)
print(f"{n_frames} frames ({ {p: len(rows[p]) for p in BR} }) -> {a.out}.mp4, .gif")
for p in BR:
    if BR[p]["kind"] in mins.index:
        m = mins.loc[BR[p]["kind"]]
        print(f"  {BR[p]['name']}: minimum at {m['phitot']:.0f} dimers, theta {m[p + 'Theta']:.2f}, "
              f"E {m[BR[p]['e']]:.1f} kT")
