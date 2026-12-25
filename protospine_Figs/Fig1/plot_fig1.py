# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Fig 1, panels C-J, from the second-order model data (make_fig1_data.py).

Port of Fig1/plot_essentials.py + plot_heat_kagg_khat.py (origin/main).  The
layout, panels and selected parameters are those of the paper figure; the
data are read from data/landscape_*.csv.  Panels A and B (schematics) are left
empty as before.

Changes from the paper script
  * Branch minima are read from the rows kind = min_low / min_high (refined in
    N) instead of the last two rows of the geom_param tables.
  * No Savitzky-Golay smoothing: the energies are the lowest minimum found,
    not an average over random starts, and are smooth.
  * A branch with no interior minimum (possible in the second-order model,
    e.g. the shallow branch at k_agg -100, khat 120) is plotted as absent and
    labelled, instead of failing.
  * --energy cN plots the paper's definition of the energy (partition term at
    the current bulk concentration) instead of the closed-system free energy.

Usage:  python3 plot_fig1.py [--data data] [--energy closed|cN] [--show]
        writes Fig1.png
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

ap = argparse.ArgumentParser()
ap.add_argument("--data", default=os.path.join(HERE, "data"))
ap.add_argument("--energy", choices=("closed", "cN"), default="closed")
ap.add_argument("--out", default=os.path.join(HERE, "Fig1.png"))

ap.add_argument("--show", action="store_true")
ap.add_argument("--select", help="k_agg,khat for panels E, G, H, J (default: make_fig1_data.SELECT)")
ap.add_argument("--select-i", help="k_agg,khat for panel I (default: make_fig1_data.SELECT_I)")
ap.add_argument("--insets", default="70,-20;70,-40;110,-80",
                help="three khat,k_agg points for the panel C insets: default one yellow (shallow "
                     "minimum only), one grey (both), one dark (sharp only) cell at 0.2 uM "
                     "(paper: 40,-100;70,-80;80,-40)")
args = ap.parse_args()
if not args.show:
    matplotlib.use("Agg")

import matplotlib.patches as mpatches  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

import dendShape  # noqa: E402
import landscape as L  # noqa: E402
from make_fig1_data import CONC_CD, CONC_EF, CONC_GH, KAGG, KHAT, SELECT, SELECT_I, ntot  # noqa: E402

# seaborn's "poster" context (fonts x2 of the "notebook" defaults), without seaborn
plt.rcParams.update({"font.size": 24, "axes.labelsize": 24, "axes.titlesize": 24,
                     "xtick.labelsize": 22, "ytick.labelsize": 22, "legend.fontsize": 22,
                     "lines.linewidth": 3.0, "lines.markersize": 12})
SUF = "" if args.energy == "closed" else "_cN"
LOWE, HIGHE = "lowTotal" + SUF, "highTotal" + SUF
select_kagg, select_khat = (tuple(float(x) for x in args.select.split(",")) if args.select
                            else SELECT)
select_i = (tuple(float(x) for x in args.select_i.split(",")) if args.select_i else SELECT_I)
INSETS = [tuple(float(x) for x in p.split(",")) for p in args.insets.split(";")]
INSET_KHAT, INSET_KAGG = [p[0] for p in INSETS], [p[1] for p in INSETS]
N_CD, N_EF = ntot(CONC_CD), ntot(CONC_EF)
N_GH = [ntot(c) for c in CONC_GH]
# phase codes and colours (paper legend: dark = only the high-phi branch has a
# minimum, grey = both, yellow = only the low-phi branch); white = neither
PHASES = {(False, True): 0, (True, True): 1, (True, False): 2, (False, False): 3}
PHASE_COLORS = ["#00224e", "#7c7b78", "#fee838", "#ffffff"]


def cell(khat, kagg):
    """Heatmap coordinates of a grid point (rows: k_agg ascending from the top)."""
    return KHAT.index(khat) + 0.5, sorted(KAGG).index(kagg) + 0.5


def conc_uM(n_tot):
    return 1e3 * L.conc_of(L.params(*SELECT), n_tot)


def load(kagg, khat, n_tot):
    f = os.path.join(args.data, f"landscape_kagg{kagg}_khat{khat}_ntot{n_tot}.csv")
    df = pd.read_csv(f)
    return df[df["kind"] == "scan"].reset_index(drop=True), df[df["kind"] != "scan"].set_index("kind")


# ------------------------------------------------------------------ phase diagram
def has_min(e, upto_end=False):
    """plot_heat_kagg_khat.isLow: the branch has a minimum away from both ends
    (0.5 kT below each end).

    upto_end: the branch reaches n_tot (the sharp branch).  G(N) rises steeply
    as the bulk empties (dG/dN -> +inf as n_b -> 0), so a branch still falling
    near the last grid points has its minimum between them and n_tot: the dome
    takes up nearly all the IRSp53.  Only the left end is tested.
    """
    e = np.asarray(e, float)
    e = e[np.isfinite(e)]
    if len(e) < 3:
        return False
    if e[0] <= e.min() + 0.5:
        return False
    return upto_end or e[-1] > e.min() + 0.5


def plot_heat(axis_heat, axis_plot, n_tot, khat_select, kagg_select, line_plots):
    rows, samples = [], {}
    for khat in KHAT:
        for kagg in KAGG:
            df, _ = load(kagg, khat, n_tot)
            lo = has_min(df[LOWE])
            hi = has_min(df[HIGHE], upto_end=np.isfinite(df[HIGHE].iloc[-1]))
            rows.append(dict(kagg=kagg, khat=khat, low_min=lo, high_min=hi,
                             phase=PHASES[(lo, hi)]))
            for i in range(3):
                if kagg == kagg_select[i] and khat == khat_select[i]:
                    samples[i] = df
    res = pd.DataFrame(rows).pivot(index="kagg", columns="khat", values="phase")
    # as sns.heatmap: cell (i, j) spans [j, j+1] x [i, i+1], first row at the top
    from matplotlib.colors import ListedColormap
    axis_heat.pcolormesh(np.arange(res.shape[1] + 1), np.arange(res.shape[0] + 1),
                         res.to_numpy(float), cmap=ListedColormap(PHASE_COLORS), vmin=-0.5,
                         vmax=3.5, edgecolors="0.85", linewidth=0.5)
    axis_heat.set_xlim(0, res.shape[1])
    axis_heat.set_ylim(res.shape[0], 0)
    axis_heat.set_xticks(np.arange(res.shape[1]) + 0.5, [f"{v:g}" for v in res.columns], rotation=90)
    axis_heat.set_yticks(np.arange(res.shape[0]) + 0.5, [f"{v:g}" for v in res.index])
    axis_heat.set_ylabel("$K_{agg}$")
    axis_heat.set_xlabel(r"$\hat{k}$")
    pd.DataFrame(rows).to_csv(os.path.join(HERE, f"phase_{conc_uM(n_tot):.2f}uM.csv"), index=False)
    if not line_plots:
        return
    axis_plot.spines[["top", "bottom", "left", "right"]].set_visible(False)
    axis_plot.set_xticks([])
    axis_plot.set_yticks([])
    # stack the three landscapes in the order of their rows on the heatmap (most
    # negative k_agg at the top), so the linking arrows do not cross; all three
    # stay inside axis_plot, below its panel label
    order = sorted(range(3), key=lambda i: (kagg_select[i], khat_select[i]))
    slots = (0.72, 0.36, 0.0)                      # top, middle, bottom (axes fraction)
    insets = [None] * 3
    for slot, i in enumerate(order):
        ax = axis_plot.inset_axes([0.0, slots[slot], 1.0, 0.26])
        insets[i] = ax
        df = samples[i]
        ax.plot(df["phitot"], df[HIGHE] / 1e3, "magenta",
                label=f"({khat_select[i]}, {kagg_select[i]})")
        ax.plot(df["phitot"], df[LOWE] / 1e3, "b", linestyle="-.")
        if not np.isfinite(df[LOWE]).any():
            ax.text(0.98, 0.9, "no shallow branch", color="b", ha="right", va="top",
                    fontsize="xx-small", transform=ax.transAxes)
        ax.spines[["top", "right"]].set_visible(False)
        if slot < 2:
            ax.set_xticks([])
        else:
            ax.set_xlabel(r"$\phi_{tot}$")
        if slot == 1:
            ax.set_ylabel("$10^{3} * K_{B}T$")
            ax.yaxis.set_label_coords(-0.22, 0.5)
    return insets


# ------------------------------------------------------------------ figure layout
figH = plt.figure(figsize=(14, 28))
# row C/D is a little taller than the rest, to hold the three landscapes of C
gs = figH.add_gridspec(5, 2, height_ratios=[1, 1.4, 1, 1, 1], hspace=0.5, wspace=0.3,
                       left=0.1, right=0.88, bottom=0.04, top=0.98)
ax = {(r, c): figH.add_subplot(gs[r, c]) for r in range(5) for c in range(2)}
for (r, c), lab in zip(sorted(ax), "ABCDEFGHIJ"):
    ax[r, c].text(-0.18 if c == 0 else -0.1, 1.06, lab, weight="bold", ha="left", va="bottom",
                  transform=ax[r, c].transAxes)
for a in (ax[0, 0], ax[0, 1], ax[1, 0]):
    a.spines[["right", "top", "bottom", "left"]].set_visible(False)
    a.set_xticks([])
    a.set_yticks([])

# C, D: phase diagram at CONC_CD with three example landscapes
d_insets = plot_heat(ax[1, 1], ax[1, 0], N_CD, INSET_KHAT, INSET_KAGG, True)
ax[1, 1].set_title(f"{conc_uM(N_CD):.2f}" + r"$\mu M$")
marker_xy = [cell(*p) for p in INSETS]
conn_colors = ["limegreen", "orange", "magenta"]
for xy, col in zip(marker_xy, conn_colors):
    ax[1, 1].plot(*xy, marker="o", color=col, markersize=10, markerfacecolor="none",
                  markeredgewidth=2)

# F: phase diagram at CONC_EF
plot_heat(ax[2, 1], None, N_EF, INSET_KHAT, INSET_KAGG, False)
ax[2, 1].set_title(f"{conc_uM(N_EF):.2f}" + r"$\mu M$")
sel_xy = cell(select_khat, select_kagg)
ax[2, 1].plot(*sel_xy, marker="o", color="red", markersize=10, markerfacecolor="none",
              markeredgewidth=2)
for a in (ax[1, 1], ax[2, 1]):
    a.yaxis.tick_right()
    a.yaxis.set_label_position("right")
    plt.setp(a.get_yticklabels(), rotation=0)

# E: both branches at the selected parameters, CONC_EF
df, mins = load(select_kagg, select_khat, N_EF)
aE = ax[2, 0]
aE.plot(df["phitot"], df[HIGHE] / 1e3, "magenta", label="$E_{Sharp}$")
aE.plot(df["phitot"], df[LOWE] / 1e3, "b", linestyle="--", label="$E_{Shallow}$")
for kind, col in (("min_high", "magenta"), ("min_low", "b")):
    if kind in mins.index:
        e = mins.loc[kind, HIGHE if kind == "min_high" else LOWE]
        aE.plot(mins.loc[kind, "phitot"], e / 1e3, marker="X", color=col)
aE.set_ylabel("$10^{3} * K_{B}T$")
aE.set_xlabel(r"$\phi_{tot}$")
aE.set_xlim([0, df["phitot"].max()])
aE.spines[["right", "top"]].set_visible(False)
axin = aE.inset_axes([0.55, 0.65, 0.42, 0.38])
small = df[df["phitot"] <= 150]
if np.isfinite(small[LOWE]).any():
    axin.plot(small["phitot"], small[LOWE] / 1e3, "b", linestyle="--")
    if "min_low" in mins.index:
        axin.plot(mins.loc["min_low", "phitot"], mins.loc["min_low", LOWE] / 1e3, marker="X", color="k")
else:
    axin.text(0.5, 0.5, "no shallow\nminimum", color="b", ha="center", va="center",
              fontsize="x-small", transform=axin.transAxes)
axin.set_xlim([0, 150])
axin.set_xlabel(r"$\phi_{tot}$")
axin.spines[["right", "top"]].set_visible(False)
aE.legend(frameon=False, loc="lower left")

# G, H: energy terms at each branch minimum vs concentration
pes = N_GH
terms = [("ME", "Mismatch", "o"), ("AG", "Aggregation", "x"), ("EN", "Entropy", "*"),
         ("CON", "Constraint", "v")]
conc = [conc_uM(pe) for pe in pes]
for a, kind, pre, col in ((ax[3, 0], "min_low", "L", "b"), (ax[3, 1], "min_high", "H", "magenta")):
    vals = {k: [] for k, _, _ in terms}
    for pe in pes:
        _, m = load(select_kagg, select_khat, pe)
        for k, _, _ in terms:
            vals[k].append(m.loc[kind, pre + k] if kind in m.index else np.nan)
    for k, lab, mk in terms:
        a.plot(conc, np.asarray(vals[k]) / 1e3, col, label=lab, marker=mk, mfc=col, mec=col)
    a.plot(conc, [0] * len(conc), "k", linestyle="--")
    a.set_xlabel(r"Conc $\mu M$")
    a.spines[["right", "top"]].set_visible(False)
    if not np.isfinite(vals["ME"]).any():
        a.text(0.5, 0.5, "no shallow minimum", color=col, ha="center", transform=a.transAxes)
ax[3, 0].set_ylabel("$10^{3} * K_{B}T$")


# I, J: shapes at the branch minima, CONC_CD (I) and CONC_EF (J)
def centred_shape(m, pre):
    x, y = dendShape.get_shape([0e-6], [m[pre + "Theta"]], [1 / m[pre + "Rm"]], [m[pre + "Rp"]])
    x = np.asarray(x)
    mid = np.abs(x - 0.5 * (x[-1] - x[0])).argmin()
    return x - x[mid], np.asarray(y) * 1e3


for a, pe, kinds, (kg, kh) in ((ax[4, 0], N_CD, ("min_low", "min_high"), select_i),
                               (ax[4, 1], N_EF, ("min_high",), (select_kagg, select_khat))):
    _, m = load(kg, kh, pe)
    for kind in kinds:
        pre, col, ls, lab = (("L", "b", "--", "$E_{Shallow}$") if kind == "min_low"
                             else ("H", "magenta", "-", "$E_{Sharp}$"))
        if kind in m.index:
            x, y = centred_shape(m.loc[kind], pre)
            a.plot(x, y, color=col, linestyle=ls, label=lab)
        else:
            a.plot([], [], color=col, linestyle=ls, label=lab + " (none)")
    a.set_ylabel("Height nm")
    a.set_xlabel(r"x $\mu m$")
    a.set_title(rf"$\hat{{k}}$ {kh:g}, $K_{{agg}}$ {kg:g}", fontsize="small")
    a.legend(frameon=False)
    a.spines[["right", "top"]].set_visible(False)

# ------------------------------------------------------------------ final layout
figH.add_artist(mpatches.ConnectionPatch(
    xyA=sel_xy, coordsA="data", axesA=ax[2, 1], xyB=(1.0, 0.5), coordsB="axes fraction",
    axesB=aE, arrowstyle="->", color="red", lw=1.5, zorder=5, clip_on=False))
for inset, col, xy in zip(d_insets, conn_colors, marker_xy):
    figH.add_artist(mpatches.ConnectionPatch(
        xyA=xy, coordsA="data", axesA=ax[1, 1], xyB=(1.0, 0.5), coordsB="axes fraction",
        axesB=inset, arrowstyle="->", color=col, lw=1.5, zorder=5, clip_on=False))

figH.savefig(args.out, dpi=200)
print("wrote", args.out)
if args.show:
    plt.show()
