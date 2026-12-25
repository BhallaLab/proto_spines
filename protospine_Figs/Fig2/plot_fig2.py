# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Fig 2 from the second-order model data (make_fig2_data.py) and stored data.

Port of Fig2/fig2_data/fig2.py (origin/main); same layout.
  A, B  wave-pinning vs Turing patterns: stored/ (pattern_maker.py output, not recomputed)
  C     schematic, left empty
  D     two spines merging (new driver): the last shape update with two domes; the merged
        dome right after the merge and every 10 s until it settles. Midpoint at x = 10 um
  E     wave speed W_s against phi_tot at CONC_E
  F     energy of the steady state against concentration: simulation started
        from a pre-formed dome, landscape minimum (E_min) and W_s = 0 (W_s analysis)
  G, H  phi_tot and dome size of the simulated spine, started from a critical
        nucleus, over (k_agg, concentration); white = no spine formed

Changes from the paper script: no seaborn; zero crossings of W_s are
interpolated and marked on every curve; the panel F points all come from
this model (the paper's three methods differed in their rate laws).

Usage:  python3 plot_fig2.py [--data data] [--show]     writes Fig2.png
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
ap.add_argument("--out", default=os.path.join(HERE, "Fig2.png"))
ap.add_argument("--show", action="store_true")
args = ap.parse_args()
if not args.show:
    matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
from mpl_toolkits.axes_grid1.inset_locator import inset_axes  # noqa: E402

import landscape as L  # noqa: E402
from make_fig2_data import (CONC_E, CONC_F, CONC_SIM, KHAT, READ_TIME, SELECT_KAGG,  # noqa: E402
                            SIM_KAGG, landscape_name, merge_name, sim_name, wavespeed_name)

# seaborn's "poster" context, without seaborn
plt.rcParams.update({"font.size": 24, "axes.labelsize": 24, "axes.titlesize": 24,
                     "xtick.labelsize": 22, "ytick.labelsize": 22, "legend.fontsize": 22,
                     "lines.linewidth": 3.0, "lines.markersize": 12})
STORED = os.path.join(HERE, "stored")
P = L.params(SELECT_KAGG, KHAT)

fig = plt.figure(figsize=(11.4, 24))
ax = {(r, c): plt.subplot2grid((4, 2), (r, c)) for r in range(4) for c in range(2)}
for (r, c), lab in zip(sorted(ax), "ABCDEFGH"):
    ax[r, c].text(-0.1, 1.1, lab, weight="bold", ha="left", va="bottom", transform=ax[r, c].transAxes)
for k in ((0, 0), (0, 1), (1, 0), (1, 1)):
    ax[k].spines[["top", "right", "bottom", "left"]].set_visible(False)
    ax[k].set_xticks([])
    ax[k].set_yticks([])


# ------------------------------------------------------------------ A, B (stored)
def marker_stim(a, mag, num_stim):
    a.plot(60, 13, marker="v", color="red", markersize=8 * mag)
    if num_stim > 1:
        for x in (80, 100):
            a.plot(x, 13, marker="v", color="red", markersize=8)


def stored(name):
    return pd.read_csv(os.path.join(STORED, name))


a11 = inset_axes(ax[0, 0], width="50%", height="75%", bbox_to_anchor=(0, .6, 1.8, .5),
                 bbox_transform=ax[0, 0].transAxes, loc=3)
a12 = inset_axes(ax[0, 0], width="50%", height="75%", bbox_to_anchor=(0, 0.0, 1.8, .5),
                 bbox_transform=ax[0, 0].transAxes, loc=3)
ax[0, 0].set_xlabel(r"x $\mu m$", labelpad=15)
ax[0, 0].set_ylabel(r"Conc $\mu M$", labelpad=15)
t = stored("Turing_50_6e-05_1_1_5000.0.csv")
w = stored("wave_50_6e-05_1_1.csv")
a11.plot(t["x"] * 1e6, t["A"])
a11.set_title("Turing")
a12.plot(w["x"] * 1e6, w["A"], color="k")
a12.set_title("Wave pinning")
a11.set_xticks([])
for a in (a11, a12):
    a.spines[["top", "right"]].set_visible(False)
    marker_stim(a, 1, 1)

ins = []
for i, y0 in enumerate((0.7, 0.35, 0.0)):
    a = inset_axes(ax[0, 1], width="50%", height="75%", bbox_to_anchor=(0, y0, 1.8, .3),
                   bbox_transform=ax[0, 1].transAxes, loc=3)
    w = stored(f"wave_50_6e-05_3_{i + 1}.csv")
    a.plot(w["x"] * 1e6, w["A"], "k")
    a.set_ylim([0.01, 15])
    a.spines[["top", "right"]].set_visible(False)
    if i < 2:
        a.set_xticks([])
    marker_stim(a, i + 1, 3)
    ins.append(a)
ins[0].set_title("Wave pinning")
ax[0, 1].set_xlabel(r"x $\mu m$", labelpad=15)

# ------------------------------------------------------------------ D: merging
from protospine_2nd_order.energy import ProtoSpine  # noqa: E402

mg = pd.read_csv(merge_name(args.data, SELECT_KAGG, KHAT))
times = mg["time"].unique()
two = [t for t in times if (mg["time"] == t).sum() == 2]
x_mid = mg[mg["time"] == two[0]]["location"].mean() * 1e6    # midpoint of the two domes
SHIFT = 10.0 - x_mid                                         # plot with the midpoint at 10 um
SNAP_DT, SETTLE = 10.0, 0.005        # snapshot every 10 s until phi_tot changes < 0.5% in 10 s
t_merge = times[times > two[-1]][0]                          # first update after the merge
ph = mg.groupby("time")["phitot"].sum()
snaps = [t_merge]
while True:
    want = snaps[-1] + SNAP_DT
    if want > times[-1]:
        break
    t = times[np.argmin(np.abs(times - want))]
    snaps.append(t)
    if abs(ph[t] - ph[snaps[-2]]) < SETTLE * ph[t]:
        break


def draw_dome(a, r, **kw):
    sp = ProtoSpine(location=r["location"], params=P, phitot=r["phitot"], theta=r["theta"],
                    rm=1.0 / r["hmean"], rp=r["rp"])
    x, y = sp.profile()
    return a.plot(x * 1e6 + SHIFT, y * 1e6, **kw)


d_ax = [inset_axes(ax[1, 1], width="50%", height="75%", bbox_to_anchor=(0, y0, 1.8, .5),
                   bbox_transform=ax[1, 1].transAxes, loc=3) for y0 in (.6, 0.0)]
# top: the last update with two domes, and the saddle where they meet
a = d_ax[0]
rows = mg[mg["time"] == two[-1]].sort_values("location")
for _, r in rows.iterrows():
    draw_dome(a, r, color="C0")
xs = rows.iloc[1]["sstart"] * 1e6 + SHIFT
a.plot([xs, xs], [0, rows["height"].max() * 1e6], "k", linestyle="-.")
a.set_title(f"t = {two[-1]:.2f} s", fontsize="small")
# bottom: the merged dome right after the merge, then every 10 s until it settles
a = d_ax[1]
cols = matplotlib.colormaps["viridis"](np.linspace(0, 0.9, len(snaps)))
for t, c in zip(snaps, cols):
    draw_dome(a, mg[mg["time"] == t].iloc[0], color=c, lw=1.2)
sm = matplotlib.cm.ScalarMappable(cmap=matplotlib.colors.ListedColormap(cols),
                                  norm=matplotlib.colors.Normalize(snaps[0], snaps[-1]))
cax = inset_axes(a, width="4%", height="100%", loc=3, bbox_to_anchor=(1.04, 0, 1, 1),
                 bbox_transform=a.transAxes, borderpad=0)
cb = fig.colorbar(sm, cax=cax)
cb.set_label("t (s)", fontsize="small")
cb.ax.tick_params(labelsize="small")
a.set_title(f"merged, every {SNAP_DT:.0f} s", fontsize="small")
ytop = 1.15 * max(mg[mg["time"].isin(snaps + [two[-1]])]["height"]) * 1e6
for a in d_ax:
    a.set_xlim([9.0, 11.0])
    a.set_xticks(np.arange(9.0, 11.01, 0.5))
    a.set_ylim([0, ytop])
    a.set_ylabel(r"$\mu m$")
    a.spines[["top", "right"]].set_visible(False)
d_ax[0].set_xticklabels([])
d_ax[1].set_xlabel(r"x $\mu m$")
print(f"Panel D: merge after {two[-1]:.2f} s; {len(snaps)} snapshots {snaps[0]:.1f}-{snaps[-1]:.1f} s, "
      f"phi_tot {ph[snaps[0]]:.0f} -> {ph[snaps[-1]]:.0f}")

# ------------------------------------------------------------------ E: wave speed
def zero_crossing(df):
    """phi_tot and energy where W_s changes sign from + to - (the stable point)."""
    s, n, e = df["speed"].to_numpy(), df["phitot"].to_numpy(), df["energy"].to_numpy()
    ok = np.isfinite(s)
    s, n, e = s[ok], n[ok], e[ok]
    idx = np.where((s[:-1] > 0) & (s[1:] <= 0))[0]
    if not len(idx):
        return np.nan, np.nan
    i = idx[-1]
    f = s[i] / (s[i] - s[i + 1])
    return n[i] + f * (n[i + 1] - n[i]), e[i] + f * (e[i + 1] - e[i])


aE = ax[2, 0]
nmax = 0
for c in CONC_E:
    n_tot = L.ntot_of(P, c)
    df = pd.read_csv(wavespeed_name(args.data, SELECT_KAGG, KHAT, n_tot))
    aE.plot(df["phitot"], df["speed"] * 1e9, label=f"{c:g}" + (r" $\mu M$" if c == CONC_E[0] else ""))
    n0, _ = zero_crossing(df)
    if np.isfinite(n0):
        aE.plot(n0, 0, marker="o", color="k")
    nmax = max(nmax, df["phitot"].max())
aE.axhline(0, color="k", linestyle="--")
aE.set_ylabel("$W_{s}$ nm/s")
aE.set_xlabel(r"$\phi_{tot}$")
aE.set_xlim(0, nmax)
aE.legend(frameon=False)
aE.spines[["top", "right"]].set_visible(False)


# ------------------------------------------------------------------ F: energies
def sim_state(kagg, c, preformed=False):
    df = pd.read_csv(sim_name(args.data, kagg, KHAT, c, preformed))
    return df.iloc[int(np.searchsorted(df["time"].to_numpy(), READ_TIME, side="right")) - 1]


e_sim, e_min, e_ws = [], [], []
for c in CONC_F:
    n_tot = L.ntot_of(P, c)
    s = sim_state(SELECT_KAGG, c, preformed=True)
    e_sim.append(s["energy"] if s["phitot"] > 0 else np.nan)     # no spine left: no point
    lm = pd.read_csv(landscape_name(args.data, SELECT_KAGG, KHAT, n_tot)).set_index("kind")
    e_min.append(lm.loc["min_high", "highTotal"] if "min_high" in lm.index else np.nan)
    e_ws.append(zero_crossing(pd.read_csv(wavespeed_name(args.data, SELECT_KAGG, KHAT, n_tot)))[1])
aF = ax[2, 1]
aF.plot(CONC_F, np.asarray(e_sim) / 1e3, marker="+", label="Sim.")
aF.plot(CONC_F, np.asarray(e_min) / 1e3, "k", marker="o", label="$E_{min}$")
aF.plot(CONC_F, np.asarray(e_ws) / 1e3, marker="X", linestyle=":", label="$W_{s}$ analysis")
aF.set_xlabel(r"Conc $\mu M$")
aF.set_ylabel("E ($10^{3} K_{B}T$)")
aF.set_xlim([0, 1])
aF.legend(frameon=False)
aF.spines[["top", "right"]].set_visible(False)
pd.DataFrame(dict(conc=CONC_F, sim=e_sim, E_min=e_min, Ws=e_ws)).to_csv(
    os.path.join(HERE, f"panelF_energies.csv"), index=False)

# ------------------------------------------------------------------ G, H: heatmaps
rows = []
for kagg in SIM_KAGG:
    for c in CONC_SIM:
        s = sim_state(kagg, c)
        rows.append(dict(agg=kagg, conc=c, phitot=s["phitot"], size=s["dome_size"] * 1e6))
hm = pd.DataFrame(rows)
hm.to_csv(os.path.join(HERE, f"df_heatmap.csv"), index=False)


def heat(a, col, title):
    res = hm.pivot(index="agg", columns="conc", values=col).sort_index()
    z = res.to_numpy(float)
    cmap = matplotlib.colormaps["cividis"].copy()
    cmap.set_bad("white")                            # no spine formed
    zm = np.ma.masked_where(~(z > 0), z)
    pc = a.pcolormesh(np.arange(z.shape[1] + 1), np.arange(z.shape[0] + 1), zm, cmap=cmap,
                      edgecolors="0.85", linewidth=0.5)
    a.set_xlim(0, z.shape[1])
    a.set_ylim(z.shape[0], 0)
    a.set_xticks(np.arange(z.shape[1]) + 0.5, [f"{v:g}" for v in res.columns], rotation=90)
    a.set_yticks(np.arange(z.shape[0]) + 0.5, [f"{v:g}" for v in res.index])
    a.set_title(title)
    a.set_xlabel(r"Conc. $\mu M$")
    fig.colorbar(pc, ax=a)
    return res


heat(ax[3, 0], "phitot", r"$\phi_{tot}$")
ax[3, 0].set_ylabel("$K_{agg}$")
res = heat(ax[3, 1], "size", r"Dome size $(\mu m)$")
ax[3, 1].set_yticks([])
print("Panel H data (dome size um, rows: K_agg, cols: conc)")
print(res.round(3).to_string())

plt.subplots_adjust(top=0.95, bottom=0.06, hspace=0.4, wspace=0.4)
fig.savefig(args.out, dpi=200)
print("wrote", args.out)
if args.show:
    plt.show()
