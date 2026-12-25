# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Supplementary movie 4: spines on the dendrite under correlated and
uncorrelated burst input (Fig 5, one prod1 run).

Top: every dome on the 50 um dendrite, drawn as a spherical cap from its base
radius and height (traj.csv.gz, every ~1 s; the toroidal saddle is left out),
coloured by its aged (GDP) fraction, over the correlated zone (C, 20-30 um)
and the two control stretches (NC, 5-14 and 36-45 um) of Fig 5. Bottom: Ca
and free active IRSp53 along the dendrite (the run's _fields.npz, every
0.5 s), with a tick for every burst since the last frame (blue in the
correlated zone, orange elsewhere).

The time step per frame grows (0.5 s up to 60 s, 1 s up to 200 s, then 3 s),
as the paper's movie sped up after the first minutes.

Reads data/prod1 here (the run's Ca and active IRSp53 fields, pulses, traj
rows and runs.csv, from Fig5/store_fig5_data.py), or a full prod1 run folder
with --folder (needs the run's _fields.npz).

Usage:  python3 make_movie4.py [--kcat 50] [--pattern corr|pois] [--seed 5]
        writes Supp_mov_4.mp4 and .gif here
"""
import argparse
import glob
import os
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FIG5 = os.path.join(os.path.dirname(HERE), "Fig5")
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--folder", default=os.path.join(HERE, "data", "prod1"))
ap.add_argument("--kcat", type=float, default=50.0)
ap.add_argument("--pattern", choices=("corr", "pois"), default="corr")
ap.add_argument("--seed", type=int, default=5)
ap.add_argument("--tmax", type=float, default=900.0)
ap.add_argument("--fps", type=float, default=10.0)
ap.add_argument("--out")
a = ap.parse_args()

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.animation import FFMpegWriter  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402

NA = 6.02214076e23
DIA, DX = 1e-6, 0.2e-6                                     # m (fig5_model DIA, CHEM_DX)
VOX = np.pi * (DIA / 2) ** 2 * DX                          # m^3
C_ZONE, NC_ZONES = (20.0, 30.0), [(5.0, 14.0), (36.0, 45.0)]

pat = "_P0.7j100_" if a.pattern == "corr" else "_P0j0_"
hits = [f for f in glob.glob(os.path.join(a.folder, f"main_kcat{a.kcat:g}_*_fields.npz"))
        if pat in f and f"_seed{a.seed}_" in f]
if len(hits) != 1:
    sys.exit(f"need one full _fields.npz for kcat {a.kcat:g} {a.pattern} seed {a.seed}, found {len(hits)}")
base = hits[0][:-len("_fields.npz")]
run = os.path.basename(base)
z = np.load(hits[0])
ft, fx = z["t"], z["x"] * 1e6                              # s, um
ca = z["Ca"] * 1e3                                         # mM -> uM
cyt = z["cytosol"] / (NA * VOX) * 1e3                      # molecules per voxel -> uM
pulses = pd.read_csv(base + "_pulses.csv")
pulses["x_um"] = pulses["x"] * 1e6
runs = pd.read_csv(os.path.join(a.folder, "runs.csv"))
rid = int(runs.loc[runs["run"].str.rstrip("_") == run.rstrip("_"), "run_id"].iloc[0])
tr = pd.concat(c[c["run_id"] == rid] for c in pd.read_csv(os.path.join(a.folder, "traj.csv.gz"),
                                                          chunksize=500_000))

times = np.concatenate([np.arange(0.5, 60.0, 0.5), np.arange(60.0, 200.0, 1.0),
                        np.arange(200.0, a.tmax + 1e-9, 3.0)])
times = times[times <= min(a.tmax, ft[-1])]

plt.rcParams.update({"font.size": 18, "axes.labelsize": 18, "xtick.labelsize": 15,
                     "ytick.labelsize": 15})
fig, (ax, bx) = plt.subplots(2, 1, figsize=(16, 8), dpi=100, sharex=True,
                             gridspec_kw=dict(height_ratios=[1.2, 1], hspace=0.12))
fig.subplots_adjust(left=0.07, right=0.88, top=0.9, bottom=0.1)
k_lab = f"Tiam kcat {a.kcat:g} /s"
p_lab = "correlated zone (P 0.7)" if a.pattern == "corr" else "Poisson input everywhere (control)"
fig.suptitle(rf"{k_lab}, {p_lab}, seed {a.seed};  $\hat k$ 80 $K_BT$, $\mu_0$ -6 kcal/mol, edge 2 $K_BT$",
             fontsize=18)
for x0, x1 in [C_ZONE]:
    for w in (ax, bx):
        w.axvspan(x0, x1, color="tab:blue", alpha=0.08, lw=0)
for x0, x1 in NC_ZONES:
    for w in (ax, bx):
        w.axvspan(x0, x1, color="tab:orange", alpha=0.08, lw=0)
ax.set_xlim(0, 50)
ax.set_ylim(0, 0.26)
ax.set_ylabel(r"height ($\mu m$)")
ax.spines[["right", "top"]].set_visible(False)
domes = LineCollection([], cmap="viridis", linewidths=2.5)
domes.set_clim(0, 1)
ax.add_collection(domes)
cax = fig.add_axes([0.895, 0.52, 0.012, 0.36])
cb = fig.colorbar(domes, cax=cax)
cb.set_label("aged (GDP) fraction", fontsize=15)
t_txt = ax.text(0.01, 0.92, "", transform=ax.transAxes, fontsize=20)
n_txt = ax.text(0.99, 1.01, "", transform=ax.transAxes, fontsize=16, ha="right", va="bottom")
ax.text(25, 0.245, "C", color="tab:blue", ha="center", fontsize=16)
for x0, x1 in NC_ZONES:
    ax.text(0.5 * (x0 + x1), 0.245, "NC", color="tab:orange", ha="center", fontsize=16)

ca_max = max(1.0, np.percentile(ca.max(axis=1), 99.5))
cyt_max = max(0.05, 1.1 * np.percentile(cyt.max(axis=1), 99.5))
bx.set_ylim(0, ca_max * 1.25)
bx.set_ylabel(r"Ca ($\mu M$)", color="r")
bx.set_xlabel(r"position ($\mu m$)")
bx.spines[["top"]].set_visible(False)
ca_line, = bx.plot([], [], color="r", lw=2)
bx2 = bx.twinx()
bx2.set_ylim(0, cyt_max * 1.25)
bx2.set_ylabel(r"active IRSp53 ($\mu M$)", color="g")
bx2.spines[["top"]].set_visible(False)
cyt_line, = bx2.plot([], [], color="g", lw=2)
tick_c, = bx.plot([], [], "|", color="tab:blue", ms=22, mew=3)
tick_n, = bx.plot([], [], "|", color="tab:orange", ms=22, mew=3)
y_tick = ca_max * 1.15


def cap(xc, a_um, h_um, n=40):
    """Spherical cap of base radius a and height h (um), centred at xc: the arc
    of the sphere through the base circle and the apex (past a hemisphere when
    h > a)."""
    if h_um < 1e-4:
        return np.column_stack([xc + np.linspace(-a_um, a_um, n), np.zeros(n)])
    r = (a_um ** 2 + h_um ** 2) / (2 * h_um)
    yc = h_um - r                                   # sphere centre above the base when h > a
    p0 = np.arcsin(np.clip(-yc / r, -1, 1))         # where the arc meets y = 0
    ph = np.linspace(p0, np.pi - p0, n)
    return np.column_stack([xc + r * np.cos(ph), yc + r * np.sin(ph)])


def draw(i):
    t = times[i]
    t_prev = times[i - 1] if i else 0.0
    near = tr[(tr["t"] - t).abs() <= 0.6]
    near = near.loc[(near["t"] - t).abs().groupby(near["uid"]).idxmin()] if len(near) else near
    domes.set_segments([cap(r.x, r.r_base, r.height) for r in near.itertuples()])
    domes.set_array(near["f"].to_numpy(float))
    k = int(np.abs(ft - t).argmin())
    ca_line.set_data(fx, ca[k])
    cyt_line.set_data(fx, cyt[k])
    p = pulses[(pulses["t"] > t_prev) & (pulses["t"] <= t)].drop_duplicates("x_um")
    inz = p["x_um"].between(*C_ZONE)
    tick_c.set_data(p.loc[inz, "x_um"], np.full(inz.sum(), y_tick))
    tick_n.set_data(p.loc[~inz, "x_um"], np.full((~inz).sum(), y_tick))
    step = t - t_prev
    t_txt.set_text(f"t = {t:.1f} s")
    n_txt.set_text(f"{len(near)} domes;  {step * a.fps:g} s of model time per s")


out = a.out or os.path.join(HERE, "Supp_mov_4")
writer = FFMpegWriter(fps=a.fps, codec="libx264", extra_args=["-pix_fmt", "yuv420p"])
with writer.saving(fig, out + ".mp4", dpi=100):
    for i in range(len(times)):
        draw(i)
        writer.grab_frame()
subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", out + ".mp4", "-vf",
                f"fps={a.fps:g},scale=800:-1:flags=lanczos", out + ".gif"], check=True)
print(f"{len(times)} frames, t {times[0]:g}-{times[-1]:g} s -> {out}.mp4, .gif")
