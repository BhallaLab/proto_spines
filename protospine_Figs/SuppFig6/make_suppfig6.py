#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Supp Fig 6: proto-spine diameter and height, correlated (C) vs
non-correlated (NC) input, at Tiam kcat 20, 50 and 200 (the Fig 5 runs).

Per dome: the largest base diameter 2 r_base (r_base = R_d sin(theta)) and
the largest height over its life, for every dome Fig 5 I counts (alive >= 5 s,
born after 200 s, correlated-input runs, dome records stitched as in Fig 5).
Tests as Fig 5 G-I: Mann-Whitney per dome.

    python3 make_suppfig6.py                  # from data/dome_size.csv.gz (stored)
    python3 make_suppfig6.py --rebuild        # remake it from ../Fig5/runs/prod1/traj.csv.gz
"""
import argparse, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "Fig5"))
import make_fig5 as F                                            # noqa: E402

SIZE = os.path.join(HERE, "data", "dome_size.csv.gz")


def build(traj):
    """Largest diameter (um) and height (nm) per dome, from a screen's traj.csv.gz."""
    parts = []
    for c in pd.read_csv(traj, chunksize=2_000_000, usecols=["run_id", "uid", "r_base", "height"]):
        c["dia"] = 2 * c.r_base
        c["height"] = c.height * 1e3
        parts.append(c.groupby(["run_id", "uid"])[["dia", "height"]].max())
    a = pd.concat(parts).groupby(level=[0, 1]).max().reset_index()
    os.makedirs(os.path.dirname(SIZE), exist_ok=True)
    a.to_csv(SIZE, index=False, float_format="%.6g")
    return a


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--folder", default=os.path.join(HERE, "..", "Fig5", "data", "prod1"),
                    help="Fig 5 prod1 data (summary, runs, domes)")
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--traj", default=os.path.join(HERE, "..", "Fig5", "runs", "prod1", "traj.csv.gz"))
    ap.add_argument("--kcats", type=float, nargs="+", default=[20.0, 50.0, 200.0])
    ap.add_argument("--t0", type=float, default=200.0)
    ap.add_argument("--out", default=os.path.join(HERE, "SuppFig6.png"))
    a = ap.parse_args()
    size = build(a.traj) if a.rebuild or not os.path.exists(SIZE) else pd.read_csv(SIZE)
    s, d = F.load(a.folder, extra=size)
    s = s[np.isclose(s.edge, 2.0)]
    corr = s[s["corr-p"] > 0]
    _, real = F.per_dome(d, a.t0)

    plt.rcParams.update({"font.size": F.FS, "axes.labelsize": F.FS, "xtick.labelsize": F.FS,
                         "ytick.labelsize": F.FS})
    fig, axs = plt.subplots(1, 2, figsize=(16, 8))
    print("median C / NC:")
    for j, (col, yl) in enumerate((("dia", "diameter (µm)"), ("height", "height (nm)"))):
        groups = []
        for kc in a.kcats:
            r = real[real.key.isin(corr[np.isclose(corr.kcat, kc)].key)]
            groups.append((f"{kc:g}", r[col][r.region == "C"], r[col][r.region == "NC"]))
            print(f"  kcat {kc:g} {col}: {r[col][r.region == 'C'].median():.3g} / "
                  f"{r[col][r.region == 'NC'].median():.3g}")
        F.split_panel(axs[j], groups, yl)
        axs[j].set_xlabel("Tiam kcat (/s)", color=F.INK)
        F.letter(axs[j], "AB"[j], dx=1.5, dy=1.0)
    fig.legend(handles=[matplotlib.patches.Patch(color=F.C_COL, label="C: Correlated"),
                        matplotlib.patches.Patch(color=F.NC_COL, label="NC: Non-correlated")],
               loc="lower center", ncol=2, frameon=False, fontsize=F.FS)
    fig.subplots_adjust(left=0.1, right=0.98, top=0.78, bottom=0.28, wspace=0.35)
    fig.savefig(a.out, dpi=110)
    print(a.out)


if __name__ == "__main__":
    main()
