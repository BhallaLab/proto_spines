#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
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

Usage: python3 plot_kymo_digest.py runs/prod1 <run-tag substrings> [--zoom t0 t1] [--out f.png]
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


def panel(ax, tr, d, t0, t1, ms, zone, title, events=(), shade=(), markers=True):
    """Position across, time up. Each dome is drawn at its true base width
    (2 r_base) over each sampling interval, shaded by its number of dimers.
    shade: (x0, x1, colour) regions, tinted and marked by a bar on the axis.
    markers: draw the birth and end markers."""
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
    for x0, x1, c in shade:
        ax.axvspan(x0, x1, color=c, alpha=0.08, lw=0, zorder=0)
        ax.axvspan(x0, x1, ymin=0, ymax=0.012, color=c, alpha=0.9, lw=0, zorder=4)
    for zx in zone:
        ax.axvline(zx, color=INK2, lw=0.8, ls=(0, (4, 3)))
    ev = [e for e in events if t0 <= e <= t1]
    if ev:
        ax.hlines(ev, zone[0], zone[1], color=EVENT, lw=2.0, zorder=2.5, label="correlated event (>= 5 synapses in 0.5 s)")
    real = d[(d.life >= MIN_LIFE)] if markers else d.iloc[:0]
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


def zone_events(folder, run, zone, ev_win=0.5):
    """Correlated zone events: >= 5 zone burst onsets (first pulse per
    synapse) within ev_win s, at the first onset; [] without pulses.csv."""
    pf = os.path.join(folder, run.rstrip("_") + "_pulses.csv")
    if not os.path.exists(pf):
        return []
    p = pd.read_csv(pf)
    z = p[(p.x * 1e6 >= zone[0]) & (p.x * 1e6 < zone[1])].sort_values(["x", "t"])
    on = np.sort(z.t[(z.x != z.x.shift()) | (z.t - z.t.shift() > 0.05)].values)
    events, i = [], 0
    while i < len(on):
        k = np.searchsorted(on, on[i] + ev_win, side="right")
        if k - i >= 5:
            events.append(on[i])
            i = k
        else:
            i += 1
    return events


# Stitching: the driver re-identifies domes from the bound-membrane profile at
# each shape update. When a stochastic nucleus appears next to an old dome, the
# old dome can be folded into the nucleus's new uid (logged as a drop,
# reason 'absorbed'): the new uid starts with the old dome's dimers and age,
# so one dome is recorded as two, the second short-lived. A record born with
# more than STITCH_N dimers within STITCH_DT s and STITCH_DX um of a dome that
# was just absorbed is joined to it.
STITCH_N, STITCH_DT, STITCH_DX = 100.0, 0.5, 0.6


def stitch(d):
    """Join continuation records into their predecessors (see STITCH_N);
    returns (d, number of records joined)."""
    keep, joined = [], 0
    for _, g in d.groupby("key", sort=False):
        g = g.sort_values("birth")
        recs = g.to_dict("records")
        open_ = []                                 # absorbed records, by end time
        alias = {}                                 # index in recs -> index of the chain head
        for i, r in enumerate(recs):
            if r["N_birth"] > STITCH_N:
                for j in reversed(open_):
                    a = recs[j]
                    if (r["birth"] - STITCH_DT <= a["last"] <= r["birth"]
                            and abs(a["x_last"] - r["x_birth"]) <= STITCH_DX):
                        h = alias.get(j, j)
                        head = recs[h]
                        w0, w1 = head["life"], r["life"]
                        head["x_mean"] = (head["x_mean"] * w0 + r["x_mean"] * w1) / max(w0 + w1, 1e-9)
                        for k in ("last", "alive", "end", "N_last", "f_last", "core", "rim", "x_last"):
                            head[k] = r[k]
                        head["life"] = head["last"] - head["birth"]
                        head["N_max"] = max(head["N_max"], r["N_max"])
                        for k in ("area", "dia", "height"):      # largest over the chain
                            if k in head:
                                head[k] = np.fmax(head[k], r[k])
                        alias[i] = h
                        open_.remove(j)
                        joined += 1
                        break
            if r["end"] == "absorbed":
                open_.append(i)
            open_ = [j for j in open_ if recs[j]["last"] >= r["birth"] - STITCH_DT]
        keep += [r for i, r in enumerate(recs) if i not in alias]
    return pd.DataFrame(keep), joined


def load_run(folder, run):
    """Trajectory samples and dome table of one run (run tag without the
    trailing underscore or with it)."""
    runs = pd.read_csv(os.path.join(folder, "runs.csv"))
    key = run.rstrip("_")
    rid = int(runs.run_id[runs.run.str.rstrip("_") == key].iloc[0])
    tr = pd.concat(c[c.run_id == rid] for c in pd.read_csv(os.path.join(folder, "traj.csv.gz"),
                                                            chunksize=2_000_000))
    d = pd.concat(c[c.run.str.rstrip("_") == key] for c in pd.read_csv(
        os.path.join(folder, "domes.csv.gz"), chunksize=500_000))
    d["key"] = key
    d, _ = stitch(d)
    return tr, d


def set_halo():
    global HALO
    import matplotlib.patheffects as pe
    HALO = [pe.withStroke(linewidth=3.2, foreground="white")]


def standalone(tr, d, run, zoom, zone, events, out, title=None):
    """One kymograph, 2:1 (2250 x 1125 px), with colour bar, legend and a
    summary line."""
    set_halo()
    fig, ax = plt.subplots(figsize=(15, 7.5))
    im = panel(ax, tr, d, *zoom, 34, zone, "", events)
    fig.subplots_adjust(left=0.06, right=0.99, top=0.89, bottom=0.15)
    cb = fig.colorbar(im, ax=ax, shrink=0.8, pad=0.015)
    cb.set_label("dimers in the dome", color=INK)
    cb.outline.set_edgecolor(INK2)
    h, l = ax.get_legend_handles_labels()
    ax.legend(h, l, loc="upper left", bbox_to_anchor=(0, -0.09), ncol=4, frameon=False)
    real = d[d.life >= MIN_LIFE]
    late = real[(real.birth > 60) & (real.end == "aged")]
    fig.suptitle((title or run) + f"\nreal domes (life ≥ {MIN_LIFE:g} s): {len(real)}; died of age "
                 f"{(real.end == 'aged').sum()}, absorbed {(real.end == 'absorbed').sum()}; "
                 f"lifetime of deaths of age born after 60 s: median {late.life.median():.0f} s "
                 f"(10-90%: {late.life.quantile(.1):.0f}-{late.life.quantile(.9):.0f} s).  "
                 f"\nDashed lines: correlated input zone", fontsize=8.5, color=INK2, x=0.06, ha="left")
    fig.savefig(out, dpi=150)                              # no tight bbox: keep 2:1
    plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder")
    ap.add_argument("match", nargs="+", help="substrings all in the run tag")
    ap.add_argument("--zoom", type=float, nargs=2, default=(300.0, 420.0))
    ap.add_argument("--out")
    a = ap.parse_args()
    runs = pd.read_csv(os.path.join(a.folder, "runs.csv"))
    hit = runs[runs.run.apply(lambda s: all(m in s for m in a.match))]
    if len(hit) != 1:
        raise SystemExit(f"{len(hit)} runs match: {hit.run.tolist()[:5]}")
    run = hit.run.iloc[0]
    tr, d = load_run(a.folder, run)
    zone = (20.0, 30.0) if "_ru" in run else (25.0, 35.0)
    events = zone_events(a.folder, run, zone)
    out = a.out or os.path.join(os.path.dirname(os.path.abspath(__file__)), "figs",
                                "kymo_" + "_".join(a.match) + ".png")
    print(standalone(tr, d, run, a.zoom, zone, events, out))


if __name__ == "__main__":
    main()
