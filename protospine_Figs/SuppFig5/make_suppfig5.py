#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Supp Fig 5: Fig 5 A with 3-8 bursts at site 2.

The pair protocol of Fig 5 A (screen pairA4: spine 1 a preformed 1000-dimer
dome with no input; site 2 gets bursts of 4 pulses at 100 Hz from 25 s, an
infusion of active IRSp53 and a 15-dimer nucleus at 30 s; background Kb
0.005 /s), with 3-7 bursts (screen suppS5) and 8 (Fig 5 A's own runs), over
spine spacing x inter-burst interval. Top: outcome at 85 s (60 s after site
2's input starts); bottom: spine 2 lifetime from its nucleation.

    python3 make_suppfig5.py                          # stored data
    python3 make_suppfig5.py --runs ../Fig5/runs/suppS5   # remake data/suppS5 from the runs
"""
import argparse, os, shutil, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FIG5 = os.path.join(HERE, "..", "Fig5")
sys.path.insert(0, FIG5)
import make_fig5 as F                                    # noqa: E402
import make_fig5A as A                                   # noqa: E402

DATA = os.path.join(HERE, "data", "suppS5")
FOLDERS = [DATA, os.path.join(FIG5, "data", "pairA4")]
KB, VARY, T = 0.005, {"vary0": "inf150", "vary1": "it5"}, 85.0


def store(runs):
    """params.csv and the per-run lifetimes table (as Fig 5's data/pairA4)."""
    os.makedirs(DATA, exist_ok=True)
    L = F.pair_lifetimes_one(runs)
    L[["tag", "born2", "t_end", "end0", "why0", "end1", "why1"]].to_csv(
        os.path.join(DATA, "pair_lifetimes.csv"), index=False, float_format="%.6g")
    shutil.copy(os.path.join(runs, "params.csv"), DATA)
    print(f"{len(L)} runs -> {DATA}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs", help="suppS5 run folder: remake data/suppS5 from it")
    ap.add_argument("--out", default=os.path.join(HERE, "SuppFig5.png"))
    a = ap.parse_args()
    if a.runs:
        store(a.runs)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    plt.rcParams.update({"font.size": A.FS, "font.family": "DejaVu Sans"})
    g = A.select(FOLDERS, KB, VARY)
    sp = sorted(g.spacing.unique())
    ibis = sorted({round(1.0 / f, 2) for f in g[g.nb > 0].freq})
    nbs = sorted(int(n) for n in g.nb.unique() if n > 0)
    idx = {o[0]: i for i, o in enumerate(A.OUT)}
    cm = ListedColormap([o[1] for o in A.OUT])
    lives = {nb: A.grid(g, nb, lambda r: (r.end1 if r.end1 == r.end1 else r.t_end) - r.born2,
                        sp, ibis).astype(float) for nb in nbs}
    life_max = max(np.nanmax(v) for v in lives.values())

    fig = plt.figure(figsize=(24, 21))
    axc = fig.add_axes([0.01, 0.56, 0.17, 0.4])
    A.cartoons(axc)
    x0, y_out, y_life, w, h, gx, gy = 0.25, 0.555, 0.05, 0.21, 0.155, 0.035, 0.065
    for j, nb in enumerate(nbs):
        c, r = j % 3, j // 3
        x = x0 + c * (w + gx)
        M = A.grid(g, nb, lambda rr: F.pair_outcome(rr, T), sp, ibis)
        Z = np.vectorize(lambda o: idx.get(o, np.nan), otypes=[float])(M)
        ax = fig.add_axes([x, y_out + (1 - r) * (h + gy), w, h])
        ax.imshow(Z, cmap=cm, vmin=-0.5, vmax=len(A.OUT) - 0.5, aspect="auto",
                  interpolation="nearest", origin="lower")
        A.style(ax, sp, ibis, xl=r == 1, yl=c == 0)
        ax.set_title(f"{nb} bursts", color=A.INK, fontsize=A.FS)
        print(f"{nb} bursts: " + ", ".join(f"{o[0]} {int((M == o[0]).sum())}" for o in A.OUT))
        ax2 = fig.add_axes([x, y_life + (1 - r) * (h + gy), w, h])
        im = ax2.imshow(lives[nb], cmap="Oranges", vmin=0, vmax=life_max, aspect="auto",
                        interpolation="nearest", origin="lower")
        A.style(ax2, sp, ibis, xl=r == 1, yl=c == 0)
        ax2.set_title(f"{nb} bursts", color=A.INK, fontsize=A.FS)
    top = 2 * h + gy + 0.03                    # panel letters just above each block's titles
    fig.text(x0 - 0.05, y_out + top, "A", fontsize=30, fontweight="bold", va="bottom")
    fig.text(x0 - 0.05, y_life + top, "B", fontsize=30, fontweight="bold", va="bottom")
    cax = fig.add_axes([x0 + 3 * (w + gx) - gx + 0.01, y_life, 0.01, 2 * h + gy])
    cb = fig.colorbar(im, cax=cax)
    cb.outline.set_visible(False)
    fig.savefig(a.out, dpi=100)
    print(a.out)


if __name__ == "__main__":
    main()
