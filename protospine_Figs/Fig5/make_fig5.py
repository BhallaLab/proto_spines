#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Draw Fig 5 from the stored data (data/prod1, data/pairA4; see
store_fig5_data.py) or from the full run folders (runs/prod1, runs/pairA4).

  A    pair screen (make_pairA_screen.py pairA4): spine 1 is a preformed
       1000-dimer seed with no input; site 2 gets 8 bursts at 0.2-4 s
       intervals and an infusion of active IRSp53 + a 15-dimer nucleus 5 s
       after its first burst. Outcome at --pair-t (spine 1 only, spine 2
       only, both, merged) by spacing x inter-burst interval. make_fig5A.py
       draws it alone, with the spine 2 lifetimes.
  B    lifetime with Poisson input (P 0), inside the zone (C, 20-30 um) vs
       outside (NC, 5-14 and 36-45 um), at --kcat-ref; split violin
  C    intervals between successive burst onsets within the zone (C) and
       within each NC block (NC), correlated runs at --kcat-ref
  D-F  kymographs of one correlated run (--seed) at each of --kcats, over
       --zoom (also written as separate 2:1 images, from --zoom t0 to the
       end, with the zone input events and the birth and end markers)
  G-I  lifetime, density and area, C vs NC, correlated runs, over --kcats

Selection: domes that lived >= 5 s (MIN_LIFE). Lifetime: domes born in
[t0, T - 150 s] that ended (t0 = 200 s skips the warm-up of active IRSp53).
Density: time-averaged domes per um over [t0, T], one value per seed. Area:
the largest cap area pi (r_base^2 + h^2) over the dome's life, per dome.
Region by the dome's mean position. Tests: Mann-Whitney for per-dome values
(life, area), Wilcoxon signed-rank over seeds for density.

Usage:
  python3 make_fig5.py                         # data/prod1, data/pairA4 -> Fig5.png
  python3 make_fig5.py runs/prod1 --pair runs/pairA4 [--kcats 20 50 200] [--seed 5]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
import numpy as np                                       # noqa: E402
import pandas as pd                                      # noqa: E402
from scipy import stats                                  # noqa: E402

import plot_kymo_digest as K                             # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ZONE = (20.0, 30.0)
NC = [(5.0, 14.0), (36.0, 45.0)]
MIN_LIFE = 5.0
C_COL, NC_COL = "#1f77b4", "#ff7f0e"          # C / NC as in the paper's Fig 5
INK, INK2 = K.INK, K.INK2


def region(x):
    """'C', 'NC' or None for positions x (um)."""
    x = np.asarray(x)
    out = np.full(len(x), None, dtype=object)
    out[(x >= ZONE[0]) & (x < ZONE[1])] = "C"
    out[np.any([(x >= a) & (x < b) for a, b in NC], axis=0)] = "NC"
    return out


def dome_area(folder):
    """Largest cap area per dome (um^2), cached in <folder>/dome_area.csv.gz."""
    f = os.path.join(folder, "dome_area.csv.gz")
    if os.path.exists(f):
        return pd.read_csv(f)
    parts = []
    for c in pd.read_csv(os.path.join(folder, "traj.csv.gz"), chunksize=2_000_000,
                         usecols=["run_id", "uid", "r_base", "height"]):
        c["area"] = np.pi * (c.r_base ** 2 + c.height ** 2)
        parts.append(c.groupby(["run_id", "uid"]).area.max())
    a = pd.concat(parts).groupby(level=[0, 1]).max().reset_index()
    a.to_csv(f, index=False)
    return a


def load(folder, extra=None):
    """(summary, per-dome table) of a prod screen; extra: more per-dome
    columns (run_id, uid, ...), merged before stitching."""
    s = pd.read_csv(os.path.join(folder, "summary.csv"))
    s["key"] = s.run.str.rstrip("_")
    runs = pd.read_csv(os.path.join(folder, "runs.csv"))
    runs["key"] = runs.run.str.rstrip("_")
    s = s.merge(runs[["key", "run_id"]], on="key")
    d = pd.read_csv(os.path.join(folder, "domes.csv.gz"))
    d["key"] = d.run.str.rstrip("_")
    d = d.merge(s[["key", "run_id", "t_end"]], on="key")
    d = d.merge(dome_area(folder), on=["run_id", "uid"], how="left")
    if extra is not None:
        d = d.merge(extra, on=["run_id", "uid"], how="left")
    d, n = K.stitch(d)
    print(f"stitched {n} continuation records into their domes ({len(d)} domes)")
    d["region"] = region(d.x_mean)
    return s, d


def per_dome(d, t0):
    real = d[(d.life >= MIN_LIFE) & (d.birth >= t0)]
    life = real[(real.birth <= real.t_end - 150) & ~real.alive.astype(bool)]
    return life, real


def density(d, runs, t0):
    """Time-averaged domes per um in C and NC, one row per run."""
    rows = []
    for _, r in runs.iterrows():
        x = d[(d.key == r.key) & (d.life >= MIN_LIFE)]
        T = r.t_end
        occ = (np.clip(x["last"], t0, T) - np.clip(x.birth, t0, T)).clip(lower=0)
        row = dict(key=r.key, seed=r.seed)
        for reg, L in (("C", ZONE[1] - ZONE[0]), ("NC", sum(b - a for a, b in NC))):
            row[reg] = occ[x.region == reg].sum() / (T - t0) / L
        rows.append(row)
    return pd.DataFrame(rows)


def half_violin(ax, pos, v, side, color, width=0.4):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if len(v) < 3 or np.ptp(v) == 0:
        if len(v):
            ax.scatter([pos + (-0.1 if side < 0 else 0.1)] * len(v), v, s=10, color=color)
        return
    y = np.linspace(v.min(), v.max(), 200)
    k = stats.gaussian_kde(v)(y)
    k = k / k.max() * width
    ax.fill_betweenx(y, pos, pos + side * k, color=color, alpha=0.75, lw=0)
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    ax.plot([pos, pos + side * width * 0.6], [med, med], color=INK, lw=1.5)
    ax.plot([pos + side * 0.03] * 2, [q1, q3], color=INK, lw=3, solid_capstyle="butt")


def p_text(p):
    if not np.isfinite(p):
        return "n/a"
    star = "n.s." if p >= 0.05 else "*" if p >= 0.01 else "**" if p >= 0.001 else "***"
    return f"{star}\np = {p:.1e}"


PINK, NC_DARK = "#c2185b", "#b35400"          # p-value inks: C vs NC; NC between kcats


def compare(x, y, paired):
    """p for two samples: Wilcoxon signed-rank (paired, e.g. per seed) or
    Mann-Whitney; nan if too few values."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    try:
        if paired:
            ok = np.isfinite(x) & np.isfinite(y)
            if ok.sum() > 2 and np.any(x[ok] != y[ok]):
                return stats.wilcoxon(x[ok], y[ok]).pvalue
            return np.nan
        x, y = x[np.isfinite(x)], y[np.isfinite(y)]
        return stats.mannwhitneyu(x, y).pvalue if min(len(x), len(y)) > 2 else np.nan
    except ValueError:
        return np.nan


def stars(p):
    if not np.isfinite(p):
        return "n/a"
    return "n.s." if p >= 0.05 else "*" if p >= 0.01 else "**" if p >= 0.001 else "***"


FS = 30                 # base font size (pt)
FS_SMALL = 22           # p-values, legends
FS_LETTER = 36          # panel letters


def bracket(ax, x1, x2, y, h, text, color):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], color=color, lw=1.5, clip_on=False)
    ax.text(0.5 * (x1 + x2), y + h, text, color=color, fontsize=FS_SMALL, ha="center", va="bottom")


def split_panel(ax, groups, ylabel, paired=False):
    """groups: list of (label, C values, NC values). C vs NC p per group in
    pink above the axes (paired: per-seed values); between neighbouring
    groups, p for C (blue) and NC (orange) as brackets above the data."""
    top = 0.0
    for i, (lab, c, nc) in enumerate(groups):
        half_violin(ax, i, c, -1, C_COL)
        half_violin(ax, i, nc, +1, NC_COL)
        c, nc = np.asarray(c, float), np.asarray(nc, float)
        p = compare(c, nc, paired)
        top = max(top, np.nanmax(np.r_[c, nc, 0]))
        txt = "n/a" if not np.isfinite(p) else f"{stars(p)}\n{p:.0e}"
        print(f"  {ylabel}, {lab}: C vs NC p {p:.2e}, n {len(c)} / {len(nc)}")
        ax.text(i, 1.0, txt, transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=FS_SMALL, color=PINK)
    h = 0.03 * top
    y = 1.04 * top
    for col, j in ((C_COL, 1), (NC_DARK, 2)):           # each bracket on its own level
        for i in range(len(groups) - 1):
            p = compare(groups[i][j], groups[i + 1][j], paired)
            lab = stars(p) + ("" if not np.isfinite(p) else f" ({p:.0e})")
            bracket(ax, i + (-0.12 if j == 1 else 0.12), i + 1 + (-0.12 if j == 1 else 0.12), y, h, lab, col)
            y += 0.14 * top
    ax.set_xticks(range(len(groups)), [g[0] for g in groups])
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_ylim(0, y + 0.06 * top if len(groups) > 1 else 1.08 * top)
    ax.set_ylabel(ylabel, color=INK)
    style(ax)


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2)


def intervals(folder, keys):
    """Intervals (s) between successive burst onsets (any synapse) within the
    zone (C) and within each NC block (5-14, 36-45 um), pooled over runs; and
    each region's mean burst rate (/s) for the Poisson expectation."""
    out = {"C": [], "NC": []}
    rate = {"C": [], "NC": []}
    for k in keys:
        p = pd.read_csv(os.path.join(folder, k + "_pulses.csv"))
        p["x"] *= 1e6
        p = p.sort_values(["x", "t"])
        on = p[(p.x != p.x.shift()) | (p.t - p.t.shift() > 0.05)].sort_values("t")
        for reg, (a, b) in [("C", ZONE)] + [("NC", r) for r in NC]:
            o = on[(on.x >= a) & (on.x < b)].t.values
            if len(o) > 1:
                out[reg] += list(np.diff(o))
                rate[reg].append((len(o) - 1) / (o[-1] - o[0]))
    return out, {r: float(np.mean(v)) for r, v in rate.items()}


def letter(ax, s, dx=1.0, dy=0.25):
    """Panel letter dx inches left of and dy inches above the axes' top left."""
    from matplotlib.transforms import ScaledTranslation
    tr = ax.transAxes + ScaledTranslation(-dx, dy, ax.figure.dpi_scale_trans)
    ax.text(0, 1, s, transform=tr, fontsize=FS_LETTER, fontweight="bold",
            color=INK, va="bottom", ha="left")


# ------------------------------------------------------------------ panel A
def pair_lifetimes(folder):
    """As pair_lifetimes_one, over one folder or a list of them (e.g. pairA3
    and its double-resolution fill-in pairA4)."""
    if isinstance(folder, (list, tuple)):
        return pd.concat([pair_lifetimes_one(f) for f in folder], ignore_index=True)
    return pair_lifetimes_one(folder)


def pair_lifetimes_one(folder):
    """One row per pair run (params.csv of make_pairA_screen.py): end time of
    spine 1 (uid 0) and spine 2 (uid 1), how each ended, and spine 2's birth.
    A dome still present at the end has end NaN and reason 'alive'."""
    P = pd.read_csv(os.path.join(folder, "params.csv"))
    cache = os.path.join(folder, "pair_lifetimes.csv")
    if os.path.exists(cache):                     # stored data (store_fig5_data.py)
        return P.merge(pd.read_csv(cache), on="tag")
    rows = []
    for tag in P.tag:
        e = pd.read_csv(os.path.join(folder, tag + "events.csv"))
        ends = e[e.event.isin(["dissolution", "drop"])].sort_values("time")
        nuc = e[(e.event == "nucleation") & (e.ok == True)].sort_values("time")   # noqa: E712
        r = dict(tag=tag, born2=float(nuc.time.iloc[1]) if len(nuc) > 1 else np.nan,
                 t_end=float(pd.read_csv(os.path.join(folder, tag + "shapeTimes.csv")).iloc[-1, -1])
                 if os.path.exists(os.path.join(folder, tag + "shapeTimes.csv")) else np.nan)
        for u in (0, 1):
            x = ends[ends.uid == u]
            r[f"end{u}"] = float(x.time.iloc[0]) if len(x) else np.nan
            r[f"why{u}"] = x.reason.iloc[0] if len(x) else "alive"
        rows.append(r)
    return P.merge(pd.DataFrame(rows), on="tag")


def pair_outcome(r, t):
    a1, a2 = not r.end0 <= t, not r.end1 <= t
    if r.why1 == "absorbed" and r.end1 <= t:
        return "merged" if a1 else "none"          # the merged dome is uid 0
    return {(1, 1): "both", (1, 0): "site1", (0, 1): "site2", (0, 0): "none"}[(a1, a2)]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("folder", nargs="?", default=os.path.join(HERE, "data", "prod1"),
                    help="prod1 data: data/prod1 (stored) or runs/prod1 (full)")
    ap.add_argument("--edge", type=float, default=2.0)
    ap.add_argument("--kcat-ref", type=float, default=50.0, help="kcat for panels B and C")
    ap.add_argument("--kcats", type=float, nargs="+", default=[20.0, 50.0, 200.0])
    ap.add_argument("--seed", type=int, default=5, help="run shown in D-F")
    ap.add_argument("--t0", type=float, default=200.0)
    ap.add_argument("--zoom", type=float, nargs=2, default=(200.0, 500.0), help="kymograph time window (s)")
    ap.add_argument("--out")
    ap.add_argument("--pair", nargs="*",
                    default=[os.path.join(HERE, "data", "pairA4")],
                    help="panel A: pair screen folder(s) (make_pairA_screen.py); none to leave A blank")
    ap.add_argument("--pair-kb", type=float, default=0.005, help="panel A background Kb")
    ap.add_argument("--pair-vary", nargs="*", default=["vary0=inf150", "vary1=it5"],
                    help="panel A: params.csv column=value selections")
    ap.add_argument("--pair-t", type=float, default=85.0, help="panel A outcome time (s)")
    ap.add_argument("--pair-nb", type=int, default=8, help="panel A: site 2 bursts")
    a = ap.parse_args()
    K.set_halo()
    s, d = load(a.folder)
    s = s[np.isclose(s.edge, a.edge)]
    if s.empty:
        raise SystemExit("no runs at this edge")
    corr, pois = s[s["corr-p"] > 0], s[s["corr-p"] == 0]
    out = a.out or os.path.join(HERE, "Fig5.png")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    life, real = per_dome(d, a.t0)
    nk = len(a.kcats)

    plt.rcParams.update({"font.size": FS, "axes.labelsize": FS, "xtick.labelsize": FS,
                         "ytick.labelsize": FS})
    # layout in inches, from the top. Top row as the paper's all_plot.py: a
    # blank column (schematic), A over two columns, B above C in the last.
    W, L, R = 20.0, 2.2, 0.3
    TOP, ROW0 = 0.4, 10.2
    KYM_T, KYM_H, KYM_B = 0.7, 2.6, 0.55                  # kymograph: title, axes, tick labels
    KYM_XL = 0.65                                         # x label, under F only
    KYM_LAB = 0.6                                         # region names above D
    LEG_K = 0.0
    GHI_T, GHI_H, GHI_B, LEG = 1.6, 5.0, 1.2, 1.1
    H = TOP + ROW0 + KYM_LAB + nk * (KYM_T + KYM_H + KYM_B) + KYM_XL + LEG_K + GHI_T + GHI_H + GHI_B + LEG
    fig = plt.figure(figsize=(W, H))

    def axes(x, y_top, w, h):
        """Axes at x inches from the left, top y_top inches from the top."""
        return fig.add_axes([x / W, 1 - (y_top + h) / H, w / W, h / H])

    c3 = (W - L - R) / 3                # top row: three equal columns
    y = TOP
    summ = []

    # A: a pair screen (pre-seeded spine 1, input + infusion at site 2):
    # outcome cartoons (the key) in the first column, the outcome heatmap
    # (spacing x inter-burst interval) in the second
    import make_fig5A as FA
    # cartoons narrow, the heatmap over the rest of the two columns and the
    # full height of the row (title above, rotated tick labels below)
    cart_w = 4.6
    hx, h_top = 0.4 + cart_w + 2.0, y + 1.0
    h_h = ROW0 - 1.0 - 1.75                              # leave room for rotated ticks + label
    axh = axes(hx, h_top, L + 2 * c3 - 0.4 - hx, h_h)
    axc = axes(0.4, y + 0.3, cart_w, h_top + h_h - (y + 0.3))   # last box ends with the heatmap
    FA.FS = FS
    if a.pair:
        summ.append(FA.draw_outcome(axh, a.pair, a.pair_kb,
                                    dict(kv.split("=", 1) for kv in a.pair_vary), a.pair_t, a.pair_nb))
        FA.cartoons(axc, keys=("site1", "site2", "both", "merged"))
    else:
        axh.axis("off")
        axc.axis("off")
    letter(axc, "A", dx=0.3, dy=0.0)

    # B above C in the third column (the upper and lower halves)
    bx, bw = L + 2 * c3 + 1.4, c3 - 1.6
    bh = 3.1
    axB = axes(bx, y + 1.0, bw, bh)
    axC = axes(bx, h_top + h_h - bh, bw, bh)           # x axis level with the heatmap's bottom

    # B: Poisson input, C vs NC lifetime at kcat-ref
    kp = pois[np.isclose(pois.kcat, a.kcat_ref)].key
    lb = life[life.key.isin(kp)]
    split_panel(axB, [(f"Poisson, kcat {a.kcat_ref:g}", lb.life[lb.region == "C"],
                       lb.life[lb.region == "NC"])], "lifetime (s)")
    axB.legend(handles=[matplotlib.patches.Patch(color=C_COL, label="C"),
                        matplotlib.patches.Patch(color=NC_COL, label="NC")],
               frameon=False, fontsize=FS_SMALL, labelcolor=INK, loc="upper left",
               bbox_to_anchor=(-0.02, 1.0), handlelength=1.0)
    letter(axB, "B", dx=1.6, dy=0.7)                    # level with A's letter
    summ.append(f"B: Poisson kcat {a.kcat_ref:g}: life median C {lb.life[lb.region == 'C'].median():.0f} s, "
                f"NC {lb.life[lb.region == 'NC'].median():.0f} s (n {(lb.region == 'C').sum()}/{(lb.region == 'NC').sum()})")

    # C: inter-burst intervals, correlated runs. Within an event the bursts at
    # the zone's synapses come within ~0.1 s (jitter), which shows as an excess
    # of short intervals in C; NC is close to Poisson (summary line).
    kc = corr[np.isclose(corr.kcat, a.kcat_ref)].key
    di, rt = intervals(a.folder, kc)
    bins = np.arange(0.0, 2.0 + 1e-9, 0.05)
    for reg, col, al in (("C", C_COL, 0.8), ("NC", NC_COL, 0.5)):
        v = np.asarray(di[reg])                # density over all intervals, not just those < 2 s
        axC.hist(v, bins=bins, weights=np.full(len(v), 1.0 / (len(v) * (bins[1] - bins[0]))),
                 color=col, alpha=al, label=reg)
    axC.set_xlim(0, 2)
    axC.set_yscale("log")
    axC.set_ylim(0.05, 20)
    axC.set_xlabel("inter-burst interval (s)", color=INK)
    axC.set_ylabel("density (1/s)", color=INK)
    axC.legend(frameon=False, fontsize=FS - 2, labelcolor=INK)
    style(axC)
    letter(axC, "C", dx=1.6, dy=0.3)
    fC = {r: np.mean(np.asarray(di[r]) < 0.1) for r in di}
    summ.append(f"C: intervals < 0.1 s: C {100 * fC['C']:.0f}% (n {len(di['C'])}, rate {rt['C']:.2f}/s; "
                f"Poisson {100 * (1 - np.exp(-0.1 * rt['C'])):.0f}%), NC {100 * fC['NC']:.0f}% "
                f"(n {len(di['NC'])}, rate {rt['NC']:.2f}/s; Poisson {100 * (1 - np.exp(-0.1 * rt['NC'])):.0f}%)")
    y += ROW0 + KYM_LAB

    # D-F: kymographs, full width with a colour bar, 5-45 um (the C and NC
    # regions); the region names above D
    for i, kc_ in enumerate(a.kcats):
        ax = axes(L, y + KYM_T, W - L - R - 2.2, KYM_H)
        cax = axes(W - R - 1.9, y + KYM_T, 0.25, KYM_H)
        y += KYM_T + KYM_H + KYM_B + (KYM_XL if i == nk - 1 else 0.0)
        r = corr[np.isclose(corr.kcat, kc_) & (corr.seed == a.seed)]
        letter(ax, "DEFGHIJ"[i], dx=1.9, dy=0.15)
        if r.empty:
            ax.axis("off")
            cax.axis("off")
            continue
        run = r.key.iloc[0]
        tr, dd = K.load_run(a.folder, run)
        ev = K.zone_events(a.folder, run, ZONE)
        shade = [(ZONE[0], ZONE[1], C_COL)] + [(x0, x1, NC_COL) for x0, x1 in NC]
        im = K.panel(ax, tr, dd, *a.zoom, 30, ZONE, "", (), shade=shade, markers=False)
        n_real = ((dd.life >= MIN_LIFE) & (dd.birth <= a.zoom[1]) & (dd["last"] >= a.zoom[0])).sum()
        ax.set_xlim(NC[0][0], NC[1][1])
        ax.set_title(f"kcat={kc_:g}/s", loc="left", fontsize=FS, color=INK)
        if i < nk - 1:
            ax.set_xlabel("")                            # position label under the last only
        summ.append(f"D-F kcat {kc_:g}: {n_real} domes in {a.zoom[0]:g}-{a.zoom[1]:g} s")
        if i == 0:
            from matplotlib.transforms import blended_transform_factory
            tb = blended_transform_factory(ax.transData, ax.transAxes)
            for (x0_, x1_), lab_, col_ in ((NC[0], "Non-Correl", NC_COL), (ZONE, "Correl", C_COL),
                                            (NC[1], "Non-Correl", NC_COL)):
                ax.text(0.5 * (x0_ + x1_), 1.0 + (KYM_T + 0.15) / KYM_H, lab_, transform=tb,
                        ha="center", va="bottom", fontsize=FS, color=col_, fontweight="bold")
        cb = fig.colorbar(im, cax=cax)
        cb.set_label("dimers", color=INK)
        cb.outline.set_edgecolor(INK2)
        with plt.rc_context({k: matplotlib.rcParamsDefault[k] for k in
                             ("font.size", "axes.labelsize", "xtick.labelsize", "ytick.labelsize")}):
            K.standalone(tr, dd, run, (a.zoom[0], r.t_end.iloc[0]), ZONE, ev,
                         out.replace(".png", f"_kymo_kcat{kc_:g}.png"),
                         title=f"{run}  (Fig 5 {'DEF'[i] if i < 3 else ''}, kcat {kc_:g})")
    y += LEG_K

    # G-I: lifetime, density, area over kcat, correlated runs
    groups_l, groups_d, groups_a = [], [], []
    for kc_ in a.kcats:
        keys = corr[np.isclose(corr.kcat, kc_)]
        l_ = life[life.key.isin(keys.key)]
        r_ = real[real.key.isin(keys.key)]
        de = density(d, keys, a.t0)
        lab = f"kcat {kc_:g}"
        groups_l.append((lab, l_.life[l_.region == "C"], l_.life[l_.region == "NC"]))
        groups_d.append((lab, de.C, de.NC))
        groups_a.append((lab, r_.area[r_.region == "C"], r_.area[r_.region == "NC"]))
        summ.append(f"kcat {kc_:g}: life C {l_.life[l_.region == 'C'].median():.0f} / NC "
                    f"{l_.life[l_.region == 'NC'].median():.0f} s; density C {de.C.mean():.2f} / NC "
                    f"{de.NC.mean():.2f} /um; area C {r_.area[r_.region == 'C'].median():.3f} / NC "
                    f"{r_.area[r_.region == 'NC'].median():.3f} um2")
    gw = (W - L - R) / 3
    for j, (g, yl, pr) in enumerate(((groups_l, "lifetime (s)", False),
                                     (groups_d, "density (/µm)", True),
                                     (groups_a, "area (µm²)", False))):
        ax = axes(L + j * gw, y + GHI_T, gw - 1.8, GHI_H)
        split_panel(ax, g, yl, paired=pr)
        ax.set_xticks(range(len(g)), [f"{k:g}" for k in a.kcats])
        ax.set_xlabel("Tiam kcat (/s)", color=INK)
        letter(ax, "GHI"[j] if nk == 3 else "GHIJKL"[j], dx=1.9, dy=1.0)
    fig.legend(handles=[matplotlib.patches.Patch(color=C_COL, label="C: Correlated"),
                        matplotlib.patches.Patch(color=NC_COL, label="NC: Non-correlated")],
               loc="lower center", ncol=2, frameon=False, fontsize=FS)
    fig.savefig(out, dpi=110)
    print(out)
    print("\n".join(summ))


if __name__ == "__main__":
    main()
