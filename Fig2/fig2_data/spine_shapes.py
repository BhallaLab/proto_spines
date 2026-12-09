"""Optimal spine shapes for k_agg = -100 and -110.

Reads ../<phi_entire>_<k_agg>geom_param.csv (written by Fig1/compute_geom.py,
khat = 120 KBT). The last row of each file is the high-phi solution at the
energy-landscape optimum phitot. Profiles are drawn with
../compute_geom/dendShape.py from (HRm, HTheta, HRp).
"""
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "compute_geom"))
import dendShape  # noqa: E402

geom_dir = os.path.join(HERE, "..")
kagg_list = [-100.0, -110.0]
phi_entire_list = [1000.0, 2000.0, 3000.0, 4000.0, 5000.0, 7000.0, 8000.0]
saddle_start = 0.2e-6  # m of flat membrane drawn either side of the spine

# One hue, light -> dark with phi_entire (skip the near-white end of the ramp).
cmap = plt.get_cmap("Blues")
colors = cmap(np.linspace(0.35, 1.0, len(phi_entire_list)))


def optimal_geom(phi_entire, k_agg):
    f = os.path.join(geom_dir, str(phi_entire) + "_" + str(k_agg) + "geom_param.csv")
    if not os.path.exists(f):
        return None
    row = pd.read_csv(f).iloc[-1]
    return row["phitot"], row["HRm"], row["HTheta"], row["HRp"]


def profile(rm, theta, rp):
    # dendShape takes saddle start in m and rm, rp in um; returns x, y in um.
    x, y, _, _ = dendShape.dendShape(saddle_start, theta, rm * 1e6, rp * 1e6)
    return x - 0.5 * (x[0] + x[-1]), y  # centre the spine on x = 0


fig, axes = plt.subplots(1, len(kagg_list), sharex=True, sharey=True,
                         figsize=(4 * len(kagg_list), 3.5))
rows = []
for ax, k_agg in zip(axes, kagg_list):
    for pe, col in zip(phi_entire_list, colors):
        g = optimal_geom(pe, k_agg)
        if g is None:
            print("missing geometry: k_agg=%s phi_entire=%s" % (k_agg, pe))
            continue
        phitot, rm, theta, rp = g
        x, y = profile(rm, theta, rp)
        ax.plot(x, y, lw=1.5, color=col, label="%g" % pe)
        rows.append(dict(k_agg=k_agg, phi_entire=pe, phitot=phitot,
                         Rm_um=rm * 1e6, theta=theta, Rp_um=rp * 1e6,
                         height_um=y.max(), r0_um=(rm + rp) * np.sin(theta) * 1e6))
    ax.set_title("$k_{agg}$ = %g" % k_agg)
    ax.set_xlabel("x $\\mu m$")
    ax.set_aspect("equal")
    ax.spines[["right", "top"]].set_visible(False)
axes[0].set_ylabel("Height $\\mu m$")
handles, labels = max((ax.get_legend_handles_labels() for ax in axes),
                      key=lambda hl: len(hl[0]))
axes[-1].legend(handles, labels, title="$\\phi_{entire}$", frameon=False, fontsize=8,
                title_fontsize=8, loc="upper left", bbox_to_anchor=(1.0, 1.0))

summary = pd.DataFrame(rows)
print(summary.to_string(index=False))
fig.tight_layout()
fig.savefig(os.path.join(HERE, "spine_shapes.png"), dpi=200)
plt.show()
