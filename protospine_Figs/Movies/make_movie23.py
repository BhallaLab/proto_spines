# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Supplementary movies 2 and 3: the pair outcomes of Fig 5 panel A.

Each movie shows two pairA4 runs one above the other (Kb 0.005, 8 bursts at
site 2, 150 molecules of active IRSp53 infused at site 2 5 s after its first
burst, then a 15-dimer nucleus). Spine 1 is a preformed 1000-dimer seed at
20 s with no input.

  movie 2, close spacing (0.4 um):
      burst interval 0.2 s  -> merged (spine 2 absorbed by spine 1)
      burst interval 1 s    -> spine 1 only (spine 2 fades first)
  movie 3, wider spacing:
      0.6 um, interval 1 s  -> spine 2 only (spine 1 ages out first)
      2 um, interval 0.2 s  -> both at 85 s, then spine 2 only, then none

For each run: top, the domes drawn as spherical caps (base radius r_m sin theta,
r_m from the stored apex height, theta and saddle radius rp; the saddle is left
out, as in movie 4), coloured by aged (GDP) fraction, with the outcome so far
in the panel A colours; bottom, Ca and free active IRSp53 along the dendrite
(slim fields, every 0.5 s), with a tick for every burst since the last frame.

Reads data/pairA4 here (the four runs, from Fig5/store_fig5_data.py), or a
full pairA4 run folder with --folder.

Usage:  python3 make_movie23.py [2|3] [--fps 10]
        writes Supp_mov_<n>.mp4 and .gif here
"""
import argparse
import os
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FIG5 = os.path.join(os.path.dirname(HERE), "Fig5")
sys.path.insert(0, FIG5)
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("movie", type=int, choices=(2, 3))
ap.add_argument("--folder", default=os.path.join(HERE, "data", "pairA4"))
ap.add_argument("--t0", type=float, default=18.0)
ap.add_argument("--tmax", type=float, default=150.0)
ap.add_argument("--dt", type=float, default=0.5)
ap.add_argument("--fps", type=float, default=10.0)
ap.add_argument("--xwin", type=float, nargs=2, default=(22.0, 28.0))
ap.add_argument("--out")
a = ap.parse_args()

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.animation import FFMpegWriter  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402

import make_fig5 as F  # noqa: E402
import make_fig5A as FA  # noqa: E402

NA = 6.02214076e23
DIA = 1e-6
RUNS = {2: [(0.4, 0.2), (0.4, 1)], 3: [(0.6, 1), (2, 0.2)]}
OUTLAB = {k: (c, lab) for k, c, lab in FA.OUT}


def load(sp, ibi):
    tag = f"pairA_bt0.005_sp{sp:g}_nb8_ibi{ibi:g}_inf150_it5_"
    base = os.path.join(a.folder, tag)
    rd = {k: pd.read_csv(base + k + ".csv", index_col=0).to_numpy(float)
          for k in ("height", "rp", "theta", "gdpfrac", "locations", "uid", "phitot")}
    st = pd.read_csv(base + "shapeTimes.csv", index_col=0).iloc[:, 0].to_numpy(float)
    th, h = rd["theta"], rd["height"]
    rm = h / (1 - np.cos(th)) - rd["rp"]
    z = np.load(os.path.join(a.folder, "slim", tag + "slim.npz"))
    dx = float(np.diff(z["x"][:2])[0])
    vox = np.pi * (DIA / 2) ** 2 * dx
    pul = pd.read_csv(base + "pulses.csv")
    L = F.pair_lifetimes_one(a.folder)
    row = L[L.tag == tag].iloc[0]
    return dict(tag=tag, sp=sp, ibi=ibi, st=st, x=rd["locations"] * 1e6, uid=rd["uid"],
                rb=rm * np.sin(th) * 1e6, N=rd["phitot"], h=h * 1e6, f=rd["gdpfrac"],
                ft=z["t"], fx=z["x"] * 1e6, ca=z["Ca"] * 1e3,
                cyt=z["cytosol"] / (NA * vox) * 1e3,
                pt=pul["t"].to_numpy(), px=pul["x"].to_numpy() * 1e6, row=row)


R = [load(*p) for p in RUNS[a.movie]]
import fig5_model as M  # noqa: E402
for r in R:
    r["s1"] = (M.LENGTH * 1e6 - r["sp"]) / 2
    r["s2"] = r["s1"] + r["sp"]

times = np.arange(a.t0, a.tmax + 1e-9, a.dt)
times = times[times <= min(min(r["st"][-1] for r in R), a.tmax)]

plt.rcParams.update({"font.size": 18, "axes.labelsize": 18, "xtick.labelsize": 15,
                     "ytick.labelsize": 15})
fig = plt.figure(figsize=(16, 12), dpi=100)
gs = fig.add_gridspec(5, 1, height_ratios=[1.3, 1, 0.45, 1.3, 1], hspace=0.12,
                      left=0.08, right=0.86, top=0.93, bottom=0.07)
fig.suptitle(f"Supplementary movie {a.movie}: spine 1 seeded (no input), "
             "spine 2 given 8 bursts", fontsize=20, x=0.08, ha="left")
ca_max = max(1.0, max(np.percentile(r["ca"].max(axis=1), 99.5) for r in R))
cyt_max = max(0.05, max(1.1 * np.percentile(r["cyt"].max(axis=1), 99.5) for r in R))
H_MAX = 0.3
arts = []
for k, r in enumerate(R):
    ax = fig.add_subplot(gs[3 * k])
    bx = fig.add_subplot(gs[3 * k + 1], sharex=ax)
    ax.set_xlim(*a.xwin)
    ax.set_ylim(0, H_MAX)
    ax.set_ylabel(r"height ($\mu m$)")
    ax.spines[["right", "top"]].set_visible(False)
    plt.setp(ax.get_xticklabels(), visible=False)
    ax.set_title(f"spacing {r['sp']:g} $\\mu m$, burst interval {r['ibi']:g} s",
                 fontsize=18, loc="left")
    for j, s in enumerate((r["s1"], r["s2"])):
        ax.annotate(f"{j + 1}", (s, 0), (s, -0.06), xycoords="data", ha="center", va="top",
                    fontsize=16, annotation_clip=False,
                    arrowprops=dict(arrowstyle="-", color="0.5", lw=1))
    domes = LineCollection([], cmap="viridis", linewidths=3)
    domes.set_clim(0, 1)
    ax.add_collection(domes)
    n_txt = ax.text(0.01, 0.95, "", transform=ax.transAxes, fontsize=17, ha="left", va="top")
    o_txt = ax.text(0.99, 0.95, "", transform=ax.transAxes, fontsize=22, ha="right", va="top",
                    fontweight="bold")
    bx.set_ylim(0, ca_max * 1.25)
    bx.set_ylabel(r"Ca ($\mu M$)", color="r")
    bx.spines[["top"]].set_visible(False)
    if k == len(R) - 1:
        bx.set_xlabel(r"position ($\mu m$)")
    ca_line, = bx.plot([], [], color="r", lw=2)
    bx2 = bx.twinx()
    bx2.set_ylim(0, cyt_max * 1.25)
    bx2.set_ylabel(r"active IRSp53 ($\mu M$)", color="g")
    bx2.spines[["top"]].set_visible(False)
    cyt_line, = bx2.plot([], [], color="g", lw=2)
    tick, = bx.plot([], [], "|", color="k", ms=22, mew=3)
    arts.append((domes, n_txt, o_txt, ca_line, cyt_line, tick))
cax = fig.add_axes([0.93, 0.62, 0.012, 0.28])
cb = fig.colorbar(arts[0][0], cax=cax)
cb.set_label("aged (GDP) fraction", fontsize=15)
t_txt = fig.text(0.86, 0.955, "", fontsize=20, ha="right", va="bottom")


def cap(xc, a_um, h_um, n=40):
    """Spherical cap of base radius a and height h (um) centred at xc (as movie 4)."""
    if h_um < 1e-4:
        return np.column_stack([xc + np.linspace(-a_um, a_um, n), np.zeros(n)])
    rr = (a_um ** 2 + h_um ** 2) / (2 * h_um)
    yc = h_um - rr
    p0 = np.arcsin(np.clip(-yc / rr, -1, 1))
    ph = np.linspace(p0, np.pi - p0, n)
    return np.column_stack([xc + rr * np.cos(ph), yc + rr * np.sin(ph)])


def draw(i):
    t = times[i]
    t_prev = times[i - 1] if i else t - a.dt
    t_txt.set_text(f"t = {t:.1f} s")
    for r, (domes, n_txt, o_txt, ca_line, cyt_line, tick) in zip(R, arts):
        j = np.searchsorted(r["st"], t + 1e-9) - 1
        segs, cols = [], []
        if j >= 0 and r["st"][j] > t - 0.5:
            for c in range(r["h"].shape[1]):
                if np.isfinite(r["h"][j, c]) and np.isfinite(r["x"][j, c]):
                    segs.append(cap(r["x"][j, c], r["rb"][j, c], r["h"][j, c]))
                    cols.append(r["f"][j, c])
        lines = []
        for u in (0, 1):
            c = np.flatnonzero(r["uid"][j] == u) if j >= 0 else []
            n = r["N"][j, c[0]] if len(c) and np.isfinite(r["N"][j, c[0]]) else None
            if n is not None:
                lines.append(f"spine {u + 1}: {n:.0f} dimers")
            elif t >= (r["row"].born2 if u else 20.0):
                gone = r["row"][f"why{u}"] == "absorbed" and t >= r["row"][f"end{u}"]
                lines.append(f"spine {u + 1}: " + ("absorbed" if gone else "gone"))
        n_txt.set_text("\n".join(lines))
        domes.set_segments(segs)
        domes.set_array(np.asarray(cols, float))
        if t < r["row"].born2:
            o_txt.set_text("")
        else:
            o = F.pair_outcome(r["row"], t)
            o_txt.set_text(OUTLAB[o][1])
            o_txt.set_color(OUTLAB[o][0])
        k = int(np.abs(r["ft"] - t).argmin())
        ca_line.set_data(r["fx"], r["ca"][k])
        cyt_line.set_data(r["fx"], r["cyt"][k])
        m = (r["pt"] > t_prev) & (r["pt"] <= t)
        xs = np.unique(r["px"][m])
        tick.set_data(xs, np.full(len(xs), ca_max * 1.15))


out = a.out or os.path.join(HERE, f"Supp_mov_{a.movie}")
writer = FFMpegWriter(fps=a.fps, codec="libx264", extra_args=["-pix_fmt", "yuv420p"])
with writer.saving(fig, out + ".mp4", dpi=100):
    for i in range(len(times)):
        draw(i)
        writer.grab_frame()
subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", out + ".mp4", "-vf",
                f"fps={a.fps:g},scale=800:-1:flags=lanczos", out + ".gif"], check=True)
print(f"{len(times)} frames, t {times[0]:g}-{times[-1]:g} s -> {out}.mp4, .gif")
