"""Plot Fig 3 from the data written by make_fig3_data.py.

  A     final number of spines from 4 seeds, over spacing x concentration
  B     the minimum-energy shapes of 4, 2 and 1 spines on 20 um at CONC_SHAPES,
        with their total energies
  C     the same shapes overlaid
  D, F  bound IRSp53 along the dendrite against time, 2 seeds 25 s apart at
        0.4 uM, spacing 0.3 / 1.0 um. F: dome shapes when the second seed is
        created and 25 s later
  E     how a dome is lost: two pre-formed domes (k_agg -35, 0.6 uM, 1 um),
        bulk IRSp53 halved at 150 s; dome shapes every E_SNAP s and just
        before one dome is lost
  G     the same for two spines merging (0.8 uM, 0.5 um, 5 s), with the shapes
        just before the merge and 5 s after it
  H     cytosolic IRSp53 against distance from a single spine at H_TIME
  I     the smallest spacing at which both of 2 seeds survive, over
        concentration x delay (white: no spacing tested)

Usage:
  python3 plot_fig3.py                      # data/ -> Fig3.png
  python3 plot_fig3.py --data data_quick --out /tmp/Fig3_quick.png
"""
import argparse
import os
import sys

import matplotlib
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--data", default=os.path.join(HERE, "data"))
ap.add_argument("--out", default=os.path.join(HERE, "Fig3.png"))
ap.add_argument("--show", action="store_true")
args = ap.parse_args()
if not os.path.isabs(args.data):
    args.data = os.path.join(HERE, args.data)
if not args.show:
    matplotlib.use("Agg")
import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

import landscape as L  # noqa: E402
from make_fig3_data import (COMPETE, CONC_A, CONC_H, CONC_I, COUNT, DELAY_I, E_SNAP,  # noqa: E402
                            H_TIME, KAGG, KHAT, KYMO, SETTLE, SPACING_A, SPACING_I,
                            kymo_name, profile_name, sim_name)
from protospine_2nd_order.energy import ProtoSpine  # noqa: E402

plt.rcParams.update({"font.size": 20, "axes.labelsize": 20, "axes.titlesize": 20,
                     "xtick.labelsize": 18, "ytick.labelsize": 18, "legend.fontsize": 16})
P = L.params(KAGG, KHAT)
CONC_SHAPES = 0.4                                  # uM, panels B, C
MID = 10.0                                         # um, centre of the dendrite


def final_count(df):
    return int(df[df["time"] == df["time"].max()]["n_spines"].iloc[0])


def count_of(path):
    """Final number of spines, or NaN if the run is missing (not run yet)."""
    return final_count(pd.read_csv(path)) if os.path.exists(path) else np.nan


def profile_of(r):
    sp = ProtoSpine(location=r["location"], params=P, phitot=r["phitot"], theta=r["theta"],
                    rm=1.0 / r["hmean"], rp=r["rp"])
    x, y = sp.profile()
    return x * 1e6, y * 1e6


def label(a, s, dx=-0.2):
    a.text(dx, 1.06, s, weight="bold", ha="left", va="bottom", transform=a.transAxes, fontsize=24)


fig = plt.figure(figsize=(18, 15))
gs = fig.add_gridspec(3, 3, hspace=0.55, wspace=0.45, left=0.07, right=0.95, bottom=0.07, top=0.95)
ax = {(r, c): fig.add_subplot(gs[r, c]) for r in range(3) for c in range(3)}
for (r, c), s in zip(sorted(ax), "ABCDEFGHI"):
    label(ax[r, c], s)

# ------------------------------------------------------------------ A: number of spines
counts = np.full((len(SPACING_A), len(CONC_A)), np.nan)
for i, sp in enumerate(SPACING_A):
    for j, c in enumerate(CONC_A):
        counts[i, j] = count_of(sim_name(args.data, COUNT["ns"], c, COUNT["delay"], sp))
cmap = mcolors.ListedColormap(["#000000", "#E69F00", "#56B4E9", "#009E73", "#CC79A7"])
a = ax[0, 0]
cmap.set_bad("0.9")                                # not run
pc = a.pcolormesh(np.arange(len(CONC_A) + 1), np.arange(len(SPACING_A) + 1),
                  np.ma.masked_invalid(counts), cmap=cmap,
                  norm=mcolors.BoundaryNorm(np.arange(6) - 0.5, 5), edgecolors="0.85", linewidth=0.5)
cb = fig.colorbar(pc, ax=a, ticks=range(5))
cb.set_label("Final N spines")
a.set_xticks(np.arange(len(CONC_A)) + 0.5, [f"{c:g}" for c in CONC_A], rotation=90)
a.set_yticks(np.arange(len(SPACING_A)) + 0.5,
             [f"{s:g}" if i % 2 else "" for i, s in enumerate(SPACING_A)])   # label 0.2, 0.4, ...
a.set_xlabel(r"IRSp53 ($\mu M$)")
a.set_ylabel(r"Seed spacing ($\mu m$)")
a.set_title(f"{COUNT['ns']} seeds, t = {SETTLE + 3 * COUNT['delay'] + COUNT['extra']:.0f} s",
            fontsize="small")
pd.DataFrame(counts, index=SPACING_A, columns=CONC_A).to_csv(os.path.join(HERE, "panelA_counts.csv"))

# ------------------------------------------------------------------ B, C: N-spine minima
mins = pd.read_csv(os.path.join(args.data, "analytic_minima.csv"))
a = ax[0, 1]
a.set_axis_off()
cols = {4: "C0", 2: "C1", 1: "C2"}
shp = {}
for n in (4, 2, 1):
    m = mins[(mins["N"] == n) & (mins["conc"] == CONC_SHAPES)].iloc[0]
    if np.isfinite(m.get("phitot", np.nan)):
        sp = ProtoSpine(location=0.0, params=P, phitot=m["phitot"], theta=m["theta"], rm=m["rm"],
                        rp=m["rp"])
        x, y = sp.profile()
        shp[n] = ((x - x.min()) * 1e6, y * 1e6, m["energy_all"])
w = max(v[0].max() for v in shp.values())          # widest dome, um
ytop = max(v[1].max() for v in shp.values()) / 0.8   # tallest (N = 1) fills 80% of the height
for k, n in enumerate((4, 2, 1)):
    sub = a.inset_axes([0.0, 0.7 - 0.33 * k, 1.0, 0.28])
    sub.set_axis_off()
    if n in shp:
        x, y, e = shp[n]
        for i in range(n):
            sub.plot(x + i * 1.2 * w, y, color=cols[n], lw=2)
        sub.plot([-0.1 * w, 4 * 1.2 * w], [0, 0], color="0.5", lw=1)
        sub.text(4 * 1.2 * w, 0.0, f"N = {n}\n{e:.0f} kT", ha="left", va="bottom", fontsize="small")
        sub.set_xlim(-0.1 * w, 5.6 * w)
        sub.set_ylim(0, ytop)
    else:
        sub.text(0.5, 0.5, f"N = {n}: no minimum", ha="center", transform=sub.transAxes)
a.set_title(rf"{CONC_SHAPES:g} $\mu M$ on 20 $\mu m$", fontsize="small")
a = ax[0, 2]
for n in (4, 2, 1):
    m = mins[(mins["N"] == n) & (mins["conc"] == CONC_SHAPES)].iloc[0]
    if np.isfinite(m.get("phitot", np.nan)):
        sp = ProtoSpine(location=0.0, params=P, phitot=m["phitot"], theta=m["theta"], rm=m["rm"],
                        rp=m["rp"])
        x, y = sp.profile()
        a.plot(x * 1e6, y * 1e6, color=cols[n], label=f"N: {n}")
a.set_xlabel(r"x $\mu m$")
a.set_ylabel(r"height $\mu m$")
a.legend(frameon=False)
a.spines[["right", "top"]].set_visible(False)


# ------------------------------------------------------------------ D-G: kymographs
def shapes_at(df, t):
    """Spines at the shape update closest to t."""
    times = df["time"].unique()
    return df[df["time"] == times[np.argmin(np.abs(times - t))]]


def shape_inset(a, rows, rect, color, ytop):
    sub = a.inset_axes(rect)
    for _, r in rows.iterrows():
        if r["n_spines"] > 0:
            x, y = profile_of(r)
            sub.plot(x, y, color=color, lw=2)
    sub.set_xlim(MID - 1.0, MID + 1.0)
    sub.set_ylim(0, ytop)
    sub.set_axis_off()
    sub.patch.set_alpha(0)
    return sub


# (conc, delay, spacing, tag) of each kymograph panel
runs = {"D": KYMO["D"] + ("",), "E": (COMPETE["conc"], COMPETE["delay"], COMPETE["spacing"], COMPETE["tag"]),
        "F": KYMO["F"] + ("",), "G": KYMO["G"] + ("",)}
kym = {k: np.load(kymo_name(args.data, 2, *v)) for k, v in runs.items()}
vmax = max(np.percentile(z["membrane"], 99.5) for z in kym.values())
kcmap = matplotlib.colormaps["cividis"].copy()
kcmap.set_bad("white")
for key, a in (("D", ax[1, 0]), ("E", ax[1, 1]), ("F", ax[1, 2]), ("G", ax[2, 0])):
    c, d, sp, tag = runs[key]
    z = kym[key]
    im = a.pcolormesh(z["x"], z["t"], np.ma.masked_less(z["membrane"], 0.01), cmap=kcmap,
                      vmin=0, vmax=vmax, shading="nearest", rasterized=True)   # white: no bound IRSp53
    a.set_xlim(MID - 1.0, MID + 1.0)
    a.set_xticks([MID - 1.0, MID - 0.5, MID, MID + 0.5, MID + 1.0])
    a.set_xlabel(r"x ($\mu m$)")
    a.set_ylabel("t (s)")
    df = pd.read_csv(sim_name(args.data, 2, c, d, sp, tag))
    n_end = final_count(df)
    if key == "E":
        a.set_title(rf"{c:g} $\mu M$, {sp:g} $\mu m$, $K_{{agg}}$ {COMPETE['kagg']:g}", fontsize="small")
    else:
        a.set_title(rf"{c:g} $\mu M$, {sp:g} $\mu m$, delay {d:g} s: {n_end} left", fontsize="small")
    tmax = z["t"].max()
    if key == "E":                                 # every E_SNAP s, and just before the loss
        a.axhline(COMPETE["halve_at"], color="r", lw=2.5)
        a.text(MID + 0.98, COMPETE["halve_at"], "bulk halved", color="r", ha="right", va="bottom",
               fontsize="x-small")
        two = df[df["n_spines"] == 2]["time"]
        marks = [t for t in np.arange(E_SNAP, tmax - 0.5 * E_SNAP, E_SNAP)   # room for the profile
                 if abs(t - COMPETE["halve_at"]) > 1]
        if len(two) and two.max() < tmax - 1:      # replace the nearest snapshot by the last
            marks = sorted([t for t in marks if abs(t - two.max()) > 15.0] + [two.max()])
        cols = matplotlib.colormaps["plasma"](np.linspace(0, 0.85, len(marks)))
        y0, y1 = a.get_ylim()
        hgt = 0.9 * min(np.diff([y0] + marks)) / (y1 - y0)    # fits below the next line
        rects = [[0.02, (t - y0) / (y1 - y0), 0.96, hgt] for t in marks]   # sits on its line
    elif key in ("F", "G"):
        if key == "G":                             # merging: just before the merge, and 5 s later
            two = df[df["n_spines"] == 2]["time"]
            one = df[(df["n_spines"] == 1) & (df["time"] > (two.max() if len(two) else 0))]["time"]
            marks = [two.max(), one.min() + 5.0] if len(two) and len(one) else []
        else:                                      # second seed created, and 25 s later
            t2 = SETTLE + d
            marks = [t2 + 0.5, t2 + 25.0]
        cols = ["k", "m"]
        rects = [[0.02, 0.1, 0.96, 0.3], [0.02, 0.55, 0.96, 0.3]]
    else:
        marks, cols, rects = [], [], []
    rows = [shapes_at(df, t) for t in marks]
    ytop = 1.1 * max([r["height"].max() * 1e6 for r in rows if r["n_spines"].max() > 0] + [1e-3])
    for t, r, col, rect in zip(marks, rows, cols, rects):
        a.axhline(t, color=col, ls="--", lw=1.5)
        shape_inset(a, r, rect, col, ytop)         # one height scale within a panel
fig.colorbar(im, ax=[ax[1, 2]], label="bound IRSp53 per voxel")

# ------------------------------------------------------------------ H: cytosol profile
a = ax[2, 1]
for c, col in zip(CONC_H, ("b", "r", "k")):
    pr = pd.read_csv(profile_name(args.data, c))
    df = pd.read_csv(sim_name(args.data, 1, c, 0.0, 0.5))
    s = shapes_at(df, H_TIME)
    centre = s["location"].iloc[0] * 1e6 if s["n_spines"].iloc[0] > 0 else MID
    right = pr[pr["x"] >= centre]
    a.plot(right["x"] - centre, right["cytosol"], color=col, label=rf"{c:g} $\mu M$")
a.set_xlim(0, 10)
a.set_ylim(0, None)
a.set_xlabel("Distance from the spine ($\\mu m$)")
a.set_ylabel("Cytosolic IRSp53 ($\\mu M$)")
a.set_title(f"t = {H_TIME:g} s", fontsize="small")
a.legend(frameon=False, title="Total")
a.spines[["right", "top"]].set_visible(False)

# ------------------------------------------------------------------ I: minimum spacing
ms = np.full((len(CONC_I), len(DELAY_I)), np.nan)
for i, c in enumerate(CONC_I):
    for j, d in enumerate(DELAY_I):
        n = [count_of(sim_name(args.data, 2, c, d, sp)) for sp in SPACING_I]
        if np.isnan(n).all():
            ms[i, j] = -1                          # not run
            continue
        ok = [sp for sp, k in zip(SPACING_I, n) if k >= 2]
        ms[i, j] = min(ok) if ok else np.nan
a = ax[2, 2]
cm = matplotlib.colormaps["cividis"].copy()
cm.set_bad("white")
cm.set_under("0.9")                                 # not run
pc = a.pcolormesh(np.arange(len(DELAY_I) + 1), np.arange(len(CONC_I) + 1), np.ma.masked_invalid(ms),
                  cmap=cm, vmin=min(SPACING_I), vmax=max(SPACING_I), edgecolors="0.85", linewidth=0.5)
fig.colorbar(pc, ax=a, label=r"Minimum spacing $\mu m$")
a.set_xticks(np.arange(len(DELAY_I)) + 0.5, [f"{d:g}" for d in DELAY_I])
a.set_yticks(np.arange(len(CONC_I)) + 0.5, [f"{c:g}" for c in CONC_I])
a.set_xlabel("Time delay (s)")
a.set_ylabel(r"Total IRSp53 ($\mu M$)")
pd.DataFrame(ms, index=CONC_I, columns=DELAY_I).to_csv(os.path.join(HERE, "panelI_min_spacing.csv"))

print("Panel A (final spines; rows spacing, cols conc):")
print(pd.DataFrame(counts, index=SPACING_A, columns=CONC_A).to_string())
print("Panel I (min spacing for 2 spines; rows conc, cols delay):")
print(pd.DataFrame(ms, index=CONC_I, columns=DELAY_I).to_string())
print("Panels B, C:")
print(mins.to_string(index=False))
fig.savefig(args.out, dpi=150)
print("wrote", args.out)
if args.show:
    plt.show()
