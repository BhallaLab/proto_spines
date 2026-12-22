#!/usr/bin/env python3
"""Draw Fig 5 panels B-I from a screen (make_screen.py / run_screen.sh,
packed with pack_screenN.bat and unpacked in runs/<screen>).

One dataset is one (edge, camoff) slice of the screen:
  B    lifetime with Poisson input (P 0), inside the zone (C, 20-30 um) vs
       outside (NC, 5-14 and 36-45 um), at --kcat-ref; split violin
  C    displacement between successive input bursts 0.1-2 s apart, within
       the zone (C) and within each NC block (NC), correlated runs at
       --kcat-ref; histograms with fitted normals, as corr.py of the paper
       (input statistics)
  D-F  kymographs of one correlated run (--seed) at each of --kcats, over
       --zoom, without the input events and the birth/end markers (the
       standalone kymographs keep both and run from --zoom t0 to the end)

Layout as the paper's all_plot.py: top row a blank column (schematic), A
over two columns, B above C; then D-F full width, G-I in one row. Fonts
FS = 20 pt.
  G-I  lifetime, density and area, C vs NC, correlated runs, over --kcats
Panel A (spacing x inter-burst interval) needs its own runs and is not drawn.

Selection: domes that lived >= 5 s (MIN_LIFE). Lifetime: domes born in
[t0, T - 150 s] that ended (t0 = 200 s skips the warm-up of active IRSp53).
Density: time-averaged domes per um over [t0, T], one value per seed. Area:
the largest cap area pi (r_base^2 + h^2) over the dome's life, per dome.
Region by the dome's mean position. Tests: Mann-Whitney for per-dome values
(life, area), Wilcoxon signed-rank over seeds for density.

Also writes the D-F kymographs as separate 2:1 images.

Usage:
  python3 make_fig5.py runs/screen13 --edge 2.25 --camoff 7 --kcat-ref 100 \\
      [--kcats 20 50 200] [--seed 5] [--zoom 200 500] [--out figs/fig5_e2.25.png]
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


def load(folder):
    s = pd.read_csv(os.path.join(folder, "summary.csv"))
    s["key"] = s.run.str.rstrip("_")
    runs = pd.read_csv(os.path.join(folder, "runs.csv"))
    runs["key"] = runs.run.str.rstrip("_")
    s = s.merge(runs[["key", "run_id"]], on="key")
    d = pd.read_csv(os.path.join(folder, "domes.csv.gz"))
    d["key"] = d.run.str.rstrip("_")
    d = d.merge(s[["key", "run_id", "t_end"]], on="key")
    d = d.merge(dome_area(folder), on=["run_id", "uid"], how="left")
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


FS = 20                 # base font size (pt)
FS_SMALL = 15           # p-values, legends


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
    for col, j in ((C_COL, 1), (NC_DARK, 2)):
        for i in range(len(groups) - 1):
            p = compare(groups[i][j], groups[i + 1][j], paired)
            lab = stars(p) + ("" if not np.isfinite(p) else f" ({p:.0e})")
            bracket(ax, i + (-0.12 if j == 1 else 0.12), i + 1 + (-0.12 if j == 1 else 0.12), y, h, lab, col)
            y += 0.09 * top if i == len(groups) - 2 else 0
        y += 0.0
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


def displacements(folder, keys, lo=0.1, hi=2.0):
    """delta x (um) between successive burst onsets lo <= dt < hi apart,
    within the zone (C) and within each NC block (5-14, 36-45 um; successive
    inputs in the same block, so a jump across the zone does not count),
    pooled over runs."""
    out = {"C": [], "NC": []}
    for k in keys:
        p = pd.read_csv(os.path.join(folder, k + "_pulses.csv"))
        p["x"] *= 1e6
        p = p.sort_values(["x", "t"])
        on = p[(p.x != p.x.shift()) | (p.t - p.t.shift() > 0.05)].sort_values("t")
        for reg, (a, b) in [("C", ZONE)] + [("NC", r) for r in NC]:
            o = on[(on.x >= a) & (on.x < b)]
            dt, dx = np.diff(o.t.values), np.diff(o.x.values)
            out[reg] += list(dx[(dt >= lo) & (dt < hi)])
    return out


def hist_fit(ax, v, bins, color, label, alpha):
    """Histogram with a fitted normal curve, as corr.py of the paper."""
    v = np.asarray(v, float)
    ax.hist(v, bins=bins, color=color, alpha=alpha, label=label)
    if len(v) > 2:
        mu, sd = stats.norm.fit(v)
        x = np.linspace(bins[0], bins[-1], 300)
        ax.plot(x, stats.norm.pdf(x, mu, sd) * len(v) * (bins[1] - bins[0]), color=color, lw=2.5)


def letter(ax, s, dx=1.0, dy=0.25):
    """Panel letter dx inches left of and dy inches above the axes' top left."""
    from matplotlib.transforms import ScaledTranslation
    tr = ax.transAxes + ScaledTranslation(-dx, dy, ax.figure.dpi_scale_trans)
    ax.text(0, 1, s, transform=tr, fontsize=2 * FS - 4, fontweight="bold",
            color=INK, va="bottom", ha="left")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("folder")
    ap.add_argument("--edge", type=float, required=True)
    ap.add_argument("--camoff", type=float,
                    help="select runs with this --camoff (screens 1-13, old .g); runs with "
                         "IRSp53_activation.g have 1")
    ap.add_argument("--kcat-ref", type=float, required=True, help="kcat for panels B and C")
    ap.add_argument("--kcats", type=float, nargs="+", default=[20.0, 50.0, 200.0])
    ap.add_argument("--seed", type=int, default=5, help="run shown in D-F")
    ap.add_argument("--t0", type=float, default=200.0)
    ap.add_argument("--zoom", type=float, nargs=2, default=(200.0, 500.0), help="kymograph time window (s)")
    ap.add_argument("--out")
    a = ap.parse_args()
    K.set_halo()
    s, d = load(a.folder)
    s = s[np.isclose(s.edge, a.edge)]
    if a.camoff is not None:
        s = s[np.isclose(s.camoff, a.camoff)]
    if s.empty:
        raise SystemExit("no runs at this edge (and camoff)")
    corr, pois = s[s["corr-p"] > 0], s[s["corr-p"] == 0]
    tag = f"e{a.edge:g}" + (f"_co{a.camoff:g}" if a.camoff is not None else "")
    out = a.out or os.path.join(HERE, "figs", f"fig5_{os.path.basename(a.folder.rstrip('/'))}_{tag}.png")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    life, real = per_dome(d, a.t0)
    nk = len(a.kcats)

    plt.rcParams.update({"font.size": FS, "axes.labelsize": FS, "xtick.labelsize": FS,
                         "ytick.labelsize": FS})
    # layout in inches, from the top. Top row as the paper's all_plot.py: a
    # blank column (schematic), A over two columns, B above C in the last.
    W, L, R = 20.0, 1.5, 0.3
    TOP, ROW0 = 1.0, 9.0
    KYM_T, KYM_H, KYM_B = 0.7, 2.6, 1.0                   # kymograph: title, axes, x label
    LEG_K = 0.0
    GHI_T, GHI_H, GHI_B, LEG = 1.4, 4.0, 0.8, 0.8
    H = TOP + ROW0 + nk * (KYM_T + KYM_H + KYM_B) + LEG_K + GHI_T + GHI_H + GHI_B + LEG
    fig = plt.figure(figsize=(W, H))

    def axes(x, y_top, w, h):
        """Axes at x inches from the left, top y_top inches from the top."""
        return fig.add_axes([x / W, 1 - (y_top + h) / H, w / W, h / H])

    cw = (W - L - R) / 4
    y = TOP
    summ = []

    # A: not from the screen (the paper: spacing x inter-burst interval)
    axA = axes(L + cw + 0.4, y + 0.8, 2 * cw - 1.2, ROW0 - 2.0)
    axA.axis("off")
    axA.text(0.0, 0.5, "A: spacing x inter-burst interval\n(separate runs; not in this screen)",
             color=INK2, fontsize=FS, va="center")
    letter(axA, "A", dx=0.0)

    # B above C, each as tall as wide (the paper: ef_spec in the last column)
    bx, bw = L + 3 * cw + 0.6, cw - 0.6
    bh = 2.9
    axB = axes(bx, y + 0.9, bw, bh)
    axC = axes(bx, y + 0.9 + bh + 1.9, bw, bh)

    # B: Poisson input, C vs NC lifetime at kcat-ref
    kp = pois[np.isclose(pois.kcat, a.kcat_ref)].key
    lb = life[life.key.isin(kp)]
    split_panel(axB, [(f"Poisson, kcat {a.kcat_ref:g}", lb.life[lb.region == "C"],
                       lb.life[lb.region == "NC"])], "lifetime (s)")
    letter(axB, "B", dx=1.4, dy=0.6)
    summ.append(f"B: Poisson kcat {a.kcat_ref:g}: life median C {lb.life[lb.region == 'C'].median():.0f} s, "
                f"NC {lb.life[lb.region == 'NC'].median():.0f} s (n {(lb.region == 'C').sum()}/{(lb.region == 'NC').sum()})")

    # C: input displacement, correlated runs
    kc = corr[np.isclose(corr.kcat, a.kcat_ref)].key
    dc = displacements(a.folder, kc)
    bins = np.arange(-10, 10.5, 1.0)
    hist_fit(axC, dc["C"], bins, C_COL, "C", 0.8)
    hist_fit(axC, dc["NC"], bins, NC_COL, "NC", 0.5)
    axC.set_xlabel("δx (µm)", color=INK)
    axC.set_ylabel("count", color=INK)
    style(axC)
    letter(axC, "C", dx=1.4, dy=0.3)
    summ.append(f"C: |dx| median C {np.median(np.abs(dc['C'])):.1f} um (n {len(dc['C'])}), "
                f"NC {np.median(np.abs(dc['NC'])):.1f} um (n {len(dc['NC'])})")
    y += ROW0

    # D-F: kymographs, full width with a colour bar
    for i, kc_ in enumerate(a.kcats):
        ax = axes(L, y + KYM_T, W - L - R - 2.2, KYM_H)
        cax = axes(W - R - 1.9, y + KYM_T, 0.25, KYM_H)
        y += KYM_T + KYM_H + KYM_B
        r = corr[np.isclose(corr.kcat, kc_) & (corr.seed == a.seed)]
        letter(ax, "DEFGHIJ"[i], dx=1.3, dy=0.15)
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
        ax.set_title(f"kcat {kc_:g} /s: {n_real} domes in {a.zoom[0]:g}-{a.zoom[1]:g} s",
                     loc="left", fontsize=FS, color=INK)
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
        ax = axes(L + j * gw, y + GHI_T, gw - 1.5, GHI_H)
        split_panel(ax, g, yl, paired=pr)
        ax.set_xticks(range(len(g)), [f"{k:g}" for k in a.kcats])
        ax.set_xlabel("Tiam kcat (/s)", color=INK)
        letter(ax, "GHI"[j] if nk == 3 else "GHIJKL"[j], dx=1.3, dy=1.0)
    fig.legend(handles=[matplotlib.patches.Patch(color=C_COL, label="C: correlated zone 20-30 µm"),
                        matplotlib.patches.Patch(color=NC_COL, label="NC: 5-14 and 36-45 µm")],
               loc="lower center", ncol=2, frameon=False, fontsize=FS)
    fig.text(L / W, 1 - 0.35 / H, f"Fig 5 from {a.folder}: edge {a.edge:g} kT"
             + (f", camoff x{a.camoff:g}" if a.camoff is not None else "") + f"; B and C at kcat "
             f"{a.kcat_ref:g}; D-F seed {a.seed}, correlated zone (P 0.7, jitter 100 ms); analysis "
             f"from {a.t0:g} s; domes with life ≥ {MIN_LIFE:g} s",
             fontsize=FS_SMALL, color=INK2, ha="left", va="top")
    fig.savefig(out, dpi=110)
    print(out)
    print("\n".join(summ))


if __name__ == "__main__":
    main()
