#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Fig 5 panel A on its own, laid out and coloured as the paper's panel A
(of the first submission): cartoons of the outcomes on the left, heatmaps of
spine spacing (x) by inter-burst interval (y) on the right, one per burst
count at site 2.

Data: a pair screen (make_pairA_screen.py; data/pairA4 by default, 8 bursts only). Spine 1 is a 1000-dimer
seed at 20 s with no input; site 2 gets a burst train from 25 s, an infusion
of active IRSp53 and a 15-dimer nucleus (at 30 s with --pair-vary
vary1=it5). Top row: outcome at --t; bottom row: spine 2 lifetime from its
nucleation.

  python3 make_fig5A.py [data/pairA4] [--kb 0.005] [--vary vary0=inf150 vary1=it5]
                        [--t 85] [--out Fig5A.png]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
import numpy as np                                       # noqa: E402
from matplotlib.colors import ListedColormap             # noqa: E402
from matplotlib.patches import Rectangle                 # noqa: E402

import make_fig5 as F                                    # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
# colours of the original panel A; 'spine 2 only' is new (same palette)
OUT = [("site1", "#004949", "spine 1 only"),
       ("site2", "#009292", "spine 2 only"),
       ("both", "#006ddb", "both"),
       ("merged", "#b66dff", "merged"),
       ("none", "#808080", "none")]
RED, GREEN, INK = "#e20000", "#27e424", "#111111"
FS = 18


ASP = 1.0          # cartoon axes: y units (inches) per x unit (set by cartoons())
S1, S2 = 0.3, 0.7  # spine sites along a cartoon dendrite
BUMP = 0.32        # spine icon height (in)


def dendrite(ax, x0, y0, w, h, bumps=(), stim=None):
    """Cartoon dendrite: a rounded bar with a green end, red bumps (x, height);
    x in axes fraction, y and heights in inches."""
    rx = 0.5 * h / ASP                     # round right end, in x units
    th = np.linspace(np.pi / 2, -np.pi / 2, 40)
    px = np.r_[x0, x0 + w - rx + rx * np.cos(th), x0]
    py = np.r_[y0 + h, y0 + h / 2 + h / 2 * np.sin(th), y0]
    ax.add_patch(matplotlib.patches.Polygon(np.c_[px, py], closed=True, fc="white", ec=INK,
                                            lw=1.5, zorder=2))
    ax.add_patch(matplotlib.patches.Ellipse((x0 + 0.008, y0 + h / 2), 0.016, h * 0.9, fc=GREEN,
                                            ec=INK, lw=1.2, zorder=3))
    for bx, bh in bumps:
        xs = np.linspace(-0.07, 0.07, 60)
        ax.plot(x0 + bx * w + xs, y0 + h + bh * np.exp(-(xs / 0.022) ** 2), color=RED, lw=1.5,
                zorder=3)
    if stim is not None:                   # input at site 2: a dot over arcs, as the original
        sx, sy = x0 + stim * w, y0 + h + 0.5
        ax.plot(sx, sy, "o", ms=7, color=GREEN, mec=INK, mew=0.8, zorder=3)
        t = np.linspace(np.pi * 1.25, np.pi * 1.75, 30)
        for r in (0.03, 0.05, 0.07):
            ax.plot(sx + r * np.cos(t), sy + 0.05 + ASP * r * np.sin(t), color=INK, lw=1.3)


def cartoons(ax, keys=None, box_h=1.08, gap=0.22):
    """The protocol at the top, then one boxed cartoon per outcome in `keys`
    (default all), stacked so the last box ends at the bottom of the axes.
    Each box's label sits above the dendrite, beside its spine icon(s)."""
    fig = ax.figure
    pos = ax.get_position()
    w_in, h_in = pos.width * fig.get_figwidth(), pos.height * fig.get_figheight()
    global ASP
    ASP = w_in
    ax.set_xlim(0, 1)
    ax.set_ylim(0, h_in)
    ax.axis("off")
    # protocol: spine 1 pre-formed, input (+ infusion) at site 2
    top = h_in
    ax.text(0.05 + S2 * 0.9, top, "stimulus", ha="center", va="top", fontsize=0.9 * FS, color=INK)
    yd = top - 1.25
    dendrite(ax, 0.05, yd, 0.9, 0.26, bumps=[(S1, 0.4)], stim=S2)
    ax.annotate("", xy=(0.05 + S2 * 0.9, yd - 0.2), xytext=(0.05 + S1 * 0.9, yd - 0.2),
                arrowprops=dict(arrowstyle="<->", color=INK, lw=1.2))
    ax.text(0.5, yd - 0.32, "spine spacing", ha="center", va="top", fontsize=0.9 * FS, color=INK)
    shapes = {"site1": [(S1, BUMP)], "site2": [(S2, BUMP)], "both": [(S1, BUMP), (S2, BUMP)],
              "merged": [(0.5, 1.3 * BUMP)], "none": []}
    lab_x = {"site1": 0.72, "site2": 0.3, "both": 0.5, "merged": 0.2, "none": 0.5}
    outs = [o for o in OUT if keys is None or o[0] in keys]
    y = (len(outs) - 1) * (box_h + gap)
    for key, col, lab in outs:
        ax.add_patch(Rectangle((0.005, y), 0.985, box_h, fc="none", ec=col, lw=3))
        ax.add_patch(Rectangle((0.005, y), 0.06, box_h, fc=col, ec=col, lw=3))
        yd = y + 0.22
        dendrite(ax, 0.12, yd, 0.84, 0.21, bumps=shapes[key])
        ax.text(0.12 + lab_x[key] * 0.84, yd + 0.21 + 0.06, lab, ha="center", va="bottom",
                fontsize=0.8 * FS, color=INK)
        y -= box_h + gap


def grid(g, nb, val, sp, ibis):
    M = np.full((len(ibis), len(sp)), np.nan, dtype=object)
    for _, r in g[g.nb == nb].iterrows():
        M[ibis.index(round(1.0 / r.freq, 2)), sp.index(r.spacing)] = val(r)
    return M


def style(ax, sp, ibis, xl, yl):
    ax.set_xticks(range(len(sp)), [f"{v:g}" for v in sp], rotation=90)
    ax.set_yticks(range(len(ibis)), [f"{v:g}" for v in ibis] if yl else [])
    ax.set_xlim(-0.5, len(sp) - 0.5)
    ax.set_ylim(-0.5, len(ibis) - 0.5)             # 0.2 s at the bottom, as the original
    if xl:
        ax.set_xlabel("spine spacing (µm)", color=INK, labelpad=10)
    if yl:
        ax.set_ylabel("inter-burst interval (s)", color=INK)
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.tick_params(colors=INK, length=4)


def select(folder, kb, vary):
    L = F.pair_lifetimes(folder)
    g = L[np.isclose(L.basal_tiam, kb)]
    for k, v in vary.items():
        g = g[g[k] == v]
    return g


def draw_outcome(ax, folder, kb, vary, t, nb, title=True):
    """Outcome heatmap at time t for nb bursts at site 2; returns a summary line."""
    g = select(folder, kb, vary)
    sp = sorted(g.spacing.unique())
    ibis = sorted({round(1.0 / f, 2) for f in g[g.nb > 0].freq})
    M = grid(g, nb, lambda r: F.pair_outcome(r, t), sp, ibis)
    idx = {o[0]: i for i, o in enumerate(OUT)}
    Z = np.vectorize(lambda o: idx.get(o, np.nan), otypes=[float])(M)
    ax.imshow(Z, cmap=ListedColormap([o[1] for o in OUT]), vmin=-0.5, vmax=len(OUT) - 0.5,
              aspect="auto", interpolation="nearest", origin="lower")
    style(ax, sp, ibis, xl=True, yl=True)
    if title:
        ax.set_title(f"{nb} bursts, {t:g} s", color=INK, fontsize=FS)
    return (f"A: {nb} bursts at {t:g} s, Kb {kb:g} {vary}: "
            + ", ".join(f"{o[0]} {int((M == o[0]).sum())}" for o in OUT))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("folder", nargs="*", default=[os.path.join(HERE, "data", "pairA4")])
    ap.add_argument("--kb", type=float, default=0.005)
    ap.add_argument("--vary", nargs="*", default=["vary0=inf150", "vary1=it5"])
    ap.add_argument("--t", type=float, default=85.0, help="outcome time (s)")
    ap.add_argument("--out", default=os.path.join(HERE, "Fig5A.png"))
    a = ap.parse_args()
    plt.rcParams.update({"font.size": FS, "font.family": "DejaVu Sans"})
    L = F.pair_lifetimes(a.folder)
    g = L[np.isclose(L.basal_tiam, a.kb)]
    for kv in a.vary:
        k, v = kv.split("=", 1)
        g = g[g[k] == v]
    sp = sorted(g.spacing.unique())
    ibis = sorted({round(1.0 / f, 2) for f in g[g.nb > 0].freq})
    nbs = sorted(int(n) for n in g.nb.unique() if n > 0)

    W, H = 17.0, 10.0
    fig = plt.figure(figsize=(W, H))
    axc = fig.add_axes([0.01, 0.04, 0.25, 0.88])
    cartoons(axc)
    fig.text(0.005, 0.975, "A", fontsize=30, fontweight="bold", va="top")
    x0, w, gap, cw = 0.35, 0.165, 0.025, 0.012
    idx = {o[0]: i for i, o in enumerate(OUT)}
    cm = ListedColormap([o[1] for o in OUT])
    life_max = 0
    lives = {}
    for nb in nbs:
        lv = grid(g, nb, lambda r: (r.end1 if r.end1 == r.end1 else r.t_end) - r.born2, sp, ibis)
        lives[nb] = lv.astype(float)
        life_max = max(life_max, np.nanmax(lives[nb]))
    counts = {o[0]: 0 for o in OUT}
    for j, nb in enumerate(nbs):
        x = x0 + j * (w + gap)
        ax = fig.add_axes([x, 0.61, w, 0.29])
        M = grid(g, nb, lambda r: F.pair_outcome(r, a.t), sp, ibis)
        for o in counts:
            counts[o] += int((M == o).sum())
        Z = np.vectorize(lambda o: idx.get(o, np.nan), otypes=[float])(M)
        ax.imshow(Z, cmap=cm, vmin=-0.5, vmax=len(OUT) - 0.5, aspect="auto",
                  interpolation="nearest", origin="lower")
        style(ax, sp, ibis, xl=False, yl=j == 0)
        ax.set_title(f"{nb} bursts", color=INK, fontsize=FS)
        ax2 = fig.add_axes([x, 0.13, w, 0.29])
        im = ax2.imshow(lives[nb], cmap="Oranges", vmin=0, vmax=life_max, aspect="auto",
                        interpolation="nearest", origin="lower")
        for (i, k), v in np.ndenumerate(lives[nb]):
            if v == v:
                ax2.text(k, i, f"{v:.0f}", ha="center", va="center", fontsize=FS - 8,
                         color="white" if v > 0.6 * life_max else INK)
        style(ax2, sp, ibis, xl=j == 1, yl=j == 0)
    fig.text(x0 - 0.06, 0.965, f"outcome at {a.t:g} s", fontsize=FS, color=INK, ha="left")
    fig.text(x0 - 0.06, 0.475, "spine 2 lifetime (s)", fontsize=FS, color=INK, ha="left")
    cax = fig.add_axes([x0 + len(nbs) * (w + gap) - gap + 0.01, 0.13, cw, 0.29])
    cb = fig.colorbar(im, cax=cax)
    cb.outline.set_visible(False)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    fig.savefig(a.out, dpi=110)
    print(a.out)
    print(f"Kb {a.kb:g} {a.vary}, outcome at {a.t:g} s: "
          + ", ".join(f"{k} {v}" for k, v in counts.items()))


if __name__ == "__main__":
    main()
