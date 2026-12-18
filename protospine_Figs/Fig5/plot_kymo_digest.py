#!/usr/bin/env python3
"""Kymograph of bound IRSp53 rebuilt from a screen digest (digest_runs.py),
with the birth and the end of every dome.

Each dome is drawn as a column of its true base width (2 r_base, from the
trajectory samples), shaded by its number of dimers. Markers: birth, death
of age, absorbed by a neighbour; domes that lived < MIN_LIFE s (nuclei
absorbed at birth) are in the kymograph but not marked.

Position across, time up, over --zoom t0 t1 (default 300-420 s). If the
run's pulses.csv is in the folder, synchronous zone events (>= 5 zone
synapses starting a burst within EV_WIN = 0.5 s, so jittered correlated
input counts too) are drawn as blue lines across the zone.

Usage: python3 plot_kymo_digest.py runs/screen7 <run-tag substrings> [--zoom t0 t1] [--out f.png]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
import numpy as np                                       # noqa: E402
import pandas as pd                                      # noqa: E402

DL, LENGTH = 0.2, 50.0          # um
MIN_LIFE = 5.0                  # s
INK, INK2 = "#191919", "#666666"
# domes in cividis, as the Fig 3 kymographs (white where there is none);
# markers chosen to stand off it, each with a white halo
BIRTH, AGED, ABSORBED = "#191919", "#ec4647", "#00b894"
EVENT = "#257de0"
DOMES = matplotlib.colormaps["cividis"]
HALO = None                     # set in main (needs matplotlib.patheffects)


def panel(ax, tr, d, t0, t1, ms, zone, title, events=()):
    """Position across, time up. Each dome is drawn at its true base width
    (2 r_base) over each sampling interval, shaded by its number of dimers."""
    from matplotlib.collections import PolyCollection
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    w = tr[(tr.t >= t0 - 1.0) & (tr.t <= t1)].sort_values(["uid", "t"])
    dt = np.median(np.diff(np.sort(tr.t.unique())))
    nxt = w.groupby("uid").t.shift(-1)
    t_hi = np.minimum(nxt.fillna(w.t + dt).values, w.t.values + dt)     # to the next sample of the dome
    xl, xr = (w.x - w.r_base).values, (w.x + w.r_base).values
    tl = w.t.values
    polys = np.stack([np.c_[xl, tl], np.c_[xr, tl], np.c_[xr, t_hi], np.c_[xl, t_hi]], axis=1)
    norm = Normalize(0, np.percentile(tr.N, 99))
    pc = PolyCollection(polys, array=w.N.values, cmap=DOMES, norm=norm, edgecolors="none")
    ax.add_collection(pc)
    im = ScalarMappable(norm=norm, cmap=DOMES)
    for zx in zone:
        ax.axvline(zx, color=INK2, lw=0.8, ls=(0, (4, 3)))
    ev = [e for e in events if t0 <= e <= t1]
    if ev:
        ax.hlines(ev, zone[0], zone[1], color=EVENT, lw=2.0, zorder=2.5, label="correlated event (>= 5 synapses in 0.5 s)")
    real = d[(d.life >= MIN_LIFE)]
    b = real[(real.birth >= t0) & (real.birth <= t1)]
    ax.scatter(b.x_birth, b.birth, s=ms, marker="o", facecolor="none", edgecolor=BIRTH, lw=1.2,
               label="birth", zorder=3, path_effects=HALO)
    for end, c, m in (("aged", AGED, "x"), ("absorbed", ABSORBED, "s")):
        e = real[(real.end == end) & (real["last"] >= t0) & (real["last"] <= t1)]
        lab = "death of age" if end == "aged" else "absorbed by a neighbour"
        kw = dict(facecolor="none", edgecolor=c) if m == "s" else dict(color=c)
        ax.scatter(e.x_last, e["last"], s=ms, marker=m, lw=1.4, label=lab, zorder=3,
                   path_effects=HALO, **kw)
    ax.set_ylim(t0, t1)
    ax.set_xlim(0, LENGTH)
    ax.set_xlabel("position (µm)", color=INK)
    ax.set_ylabel("time (s)", color=INK)
    ax.set_title(title, loc="left", fontsize=10, color=INK)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2)
    return im


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder")
    ap.add_argument("match", nargs="+", help="substrings all in the run tag")
    ap.add_argument("--zoom", type=float, nargs=2, default=(300.0, 420.0))
    ap.add_argument("--out")
    a = ap.parse_args()
    global HALO
    import matplotlib.patheffects as pe
    EV_WIN = 0.5
    HALO = [pe.withStroke(linewidth=3.2, foreground="white")]
    runs = pd.read_csv(os.path.join(a.folder, "runs.csv"))
    hit = runs[runs.run.apply(lambda s: all(m in s for m in a.match))]
    if len(hit) != 1:
        raise SystemExit(f"{len(hit)} runs match: {hit.run.tolist()[:5]}")
    rid, run = int(hit.run_id.iloc[0]), hit.run.iloc[0]
    tr = pd.concat(c[c.run_id == rid] for c in pd.read_csv(os.path.join(a.folder, "traj.csv.gz"),
                                                            chunksize=2_000_000))
    d = pd.concat(c[c.run == run] for c in pd.read_csv(os.path.join(a.folder, "domes.csv.gz"),
                                                        chunksize=500_000))
    zone = (20.0, 30.0) if "_ru" in run else (25.0, 35.0)
    events = []
    pf = os.path.join(a.folder, run.rstrip("_") + "_pulses.csv")
    if os.path.exists(pf):
        p = pd.read_csv(pf)
        z = p[(p.x * 1e6 >= zone[0]) & (p.x * 1e6 < zone[1])]
        # burst onsets (first pulse per synapse); an event is >= 5 onsets
        # within EV_WIN s (synchronous or jittered input), drawn at the first
        z = z.sort_values(["x", "t"])
        on = np.sort(z.t[(z.x != z.x.shift()) | (z.t - z.t.shift() > 0.05)].values)
        i = 0
        while i < len(on):
            k = np.searchsorted(on, on[i] + EV_WIN, side="right")
            if k - i >= 5:
                events.append(on[i])
                i = k
            else:
                i += 1
    fig, ax = plt.subplots(figsize=(15, 7.5))             # image 2:1 (2250 x 1125 px)
    im = panel(ax, tr, d, *a.zoom, 34, zone, "", events)
    fig.subplots_adjust(left=0.06, right=0.99, top=0.89, bottom=0.15)
    cb = fig.colorbar(im, ax=ax, shrink=0.8, pad=0.015)
    cb.set_label("dimers in the dome", color=INK)
    cb.outline.set_edgecolor(INK2)
    h, l = ax.get_legend_handles_labels()
    ax.legend(h, l, loc="upper left", bbox_to_anchor=(0, -0.09), ncol=4, frameon=False)
    real = d[d.life >= MIN_LIFE]
    late = real[(real.birth > 60) & (real.end == "aged")]
    fig.suptitle(f"{run}\nreal domes (life ≥ {MIN_LIFE:g} s): {len(real)}; died of age "
                 f"{(real.end == 'aged').sum()}, absorbed {(real.end == 'absorbed').sum()}; "
                 f"lifetime of deaths of age born after 60 s: median {late.life.median():.0f} s "
                 f"(10-90%: {late.life.quantile(.1):.0f}-{late.life.quantile(.9):.0f} s).  "
                 f"\nDashed lines: correlated input zone", fontsize=8.5, color=INK2, x=0.06, ha="left")
    out = a.out or os.path.join(os.path.dirname(os.path.abspath(__file__)), "figs",
                                "kymo_" + "_".join(a.match) + ".png")
    fig.savefig(out, dpi=150)                              # no tight bbox: keep 2:1
    print(out)


if __name__ == "__main__":
    main()
