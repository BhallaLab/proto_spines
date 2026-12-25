#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""
protrusion_figure.py
Height and width of a membrane protrusion, measured the same way in two images and
plotted in one figure:

  U2OS cell : Prevost et al. 2015, Supp. Fig. 8, IRSp53-GFP frame at 24 s
              (a crop of that frame alone, or the crop with all four frames).
  Neuron    : Mancinelli et al. 2021, SI Fig. S1A, SEM strip of a dendrite
              (panel 1 by default).

Method (identical for both)
  1. Trace the edge: U2OS = outline of the cell (Otsu threshold); SEM = top edge of
     the dendrite (walked up from the shaft's bright rim).
  2. Baseline = straight line joining the two feet of the bump. The feet start at the
     lowest points either side of the bump and are moved until the line rests on the
     edge (no part of the edge between the feet lies below it). For the SEM the feet
     are then moved in to where the curvature of the bump's flanks ends (last zero
     of the second derivative before the shoulder), lifting the baseline slightly.
  3. Height = perpendicular distance of the edge above the baseline (peak);
     width  = full width at half height, measured along the baseline;
     base   = distance between the feet.
  The profile is shown only between the feet, with the peak at 0.

Scale
  SEM  : from the 1 um scale bar in the first SEM panel.
  U2OS : the crops have no scale bar; one frame is 8.4 um wide in the original figure
         (168-px frames, 1 um bar = 20 px). Change with --prevost-frame-um.

Requirements: numpy, scipy, matplotlib, pillow   (scikit-image optional)

Usage
  python protrusion_figure.py --prevost input_U2OS_prevost_24s.png --mancinelli input_Neuron_mancinelli_SEM.png
  options: --sem-panel 1..8   --prevost-time 0|24|32|50 (four-frame crop only)
           --smooth-um 0.1    --sem-smooth-um 0.02    -o SuppFig7.png
"""
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
from scipy import ndimage as ndi
from scipy.stats import theilslopes

try:                                                   # optional
    from skimage.filters import threshold_otsu
    from skimage.measure import find_contours as _sk_find_contours
    HAVE_SKIMAGE = True
except ImportError:
    HAVE_SKIMAGE = False

PREVOST_TIMES = [0, 24, 32, 50]
FS = 2                                                 # font-size multiplier
plt.rcParams["font.size"] = 10 * FS


# ================================================================== helpers ==
def load_rgb(path):
    return np.array(Image.open(path).convert("RGB")).astype(float)


def runs(mask, minlen=1):
    """(start, stop) of runs of True values at least `minlen` long."""
    out, inside = [], False
    for i, v in enumerate(mask):
        if v and not inside:
            s, inside = i, True
        elif not v and inside:
            out.append((s, i)); inside = False
    if inside:
        out.append((s, len(mask)))
    return [r for r in out if r[1] - r[0] >= minlen]


def otsu(img):
    """Otsu threshold; the NumPy fallback reproduces scikit-image's 256-bin result."""
    if HAVE_SKIMAGE:
        return threshold_otsu(img)
    hist, edges = np.histogram(img.ravel(), bins=256)
    c = (edges[:-1] + edges[1:]) / 2
    hist = hist.astype(float)
    w1 = np.cumsum(hist); w2 = np.cumsum(hist[::-1])[::-1]
    m1 = np.cumsum(hist * c) / np.maximum(w1, 1e-12)
    m2 = (np.cumsum((hist * c)[::-1]) / np.maximum(np.cumsum(hist[::-1]), 1e-12))[::-1]
    return c[:-1][np.argmax(w1[:-1] * w2[1:] * (m1[:-1] - m2[1:]) ** 2)]


def longest_contour_xy(mask):
    """Longest sub-pixel outline (level 0.5) of a binary mask, (N, 2) as (x, y)."""
    if HAVE_SKIMAGE:
        return max(_sk_find_contours(mask.astype(float), 0.5), key=len)[:, ::-1]
    import contourpy                                   # ships with matplotlib
    return max(contourpy.contour_generator(z=mask.astype(float)).lines(0.5),
               key=len).astype(float)


def inpaint_mask(gray, mask):
    """Fill masked pixels (the red arrow) with the median of nearby pixels."""
    out = gray.copy()
    ring = ndi.binary_dilation(mask, iterations=4) & ~mask
    out[mask] = np.median(gray[ring]) if ring.any() else np.median(gray)
    return ndi.median_filter(out, 3) * mask + gray * ~mask


def smooth_profile(pos, h, sigma_um, step_um=0.01):
    """Resample onto a uniform grid and Gaussian-smooth (sigma in um)."""
    o = np.argsort(pos)
    p, v = np.asarray(pos)[o], np.asarray(h)[o]
    p, idx = np.unique(p, return_index=True)
    v = v[idx]
    grid = np.arange(p[0], p[-1] + step_um / 2, step_um)
    vi = np.interp(grid, p, v)
    if sigma_um > 0:
        vi = ndi.gaussian_filter1d(vi, sigma_um / step_um, mode="nearest")
    return grid, vi


def initial_feet(pos, h, k, noise, search_um):
    """Lowest point of h on each side of the peak k within `search_um`; the search
    stops once the profile climbs again by more than max(noise, 15 % of the peak)."""
    rise_stop = max(noise, 0.15 * h[k])
    feet = []
    for step in (-1, 1):
        i, best = k, k
        while 0 < i < len(h) - 1 and abs(pos[i + step] - pos[k]) <= search_um:
            i += step
            if h[i] < h[best]:
                best = i
            elif h[i] - h[best] > rise_stop:
                break
        feet.append(pos[best])
    return feet


def fwhm(pos, h, k):
    """Positions where h falls to half of h[k] on each side of k."""
    half = h[k] / 2
    l = k
    while l > 0 and h[l] > half:
        l -= 1
    r = k
    while r < len(h) - 1 and h[r] > half:
        r += 1
    xl = np.interp(half, [h[l], h[l + 1]], [pos[l], pos[l + 1]]) if l < k else pos[l]
    xr = np.interp(half, [h[r], h[r - 1]], [pos[r], pos[r - 1]]) if r > k else pos[r]
    return xl, xr


# ===================================================== common bump measure ==
def measure_bump(P, um, img, ia, ib, sigma_um, rest=True):
    """P: ordered edge points (x, y) in pixels; ia, ib: initial foot indices.
    rest=False keeps the given feet instead of letting the line rest on the edge.
    Returns the baseline (feet), height, width and the profile between the feet."""
    H, W = img.shape

    def frame_of(F1, F2):
        e = (F2 - F1) / np.linalg.norm(F2 - F1)
        n = np.array([-e[1], e[0]])
        mid = (F1 + F2) / 2
        pix = lambda p: img[int(np.clip(p[1], 0, H - 1)), int(np.clip(p[0], 0, W - 1))]
        if pix(mid + n * 5) > pix(mid - n * 5):        # outward = towards background
            n = -n
        return e, n

    ia, ib = min(ia, ib), max(ia, ib)
    for _ in range(20 if rest else 0):                  # let the line rest on the edge
        e, n = frame_of(P[ia], P[ib])
        seg = np.arange(ia, ib + 1)
        vv = (P[seg] - P[ia]) @ n
        kp = np.argmax(vv)
        na = seg[:kp][np.argmin(vv[:kp])] if kp > 0 else ia
        nb = seg[kp + 1:][np.argmin(vv[kp + 1:])] if kp < len(seg) - 1 else ib
        if (na, nb) == (ia, ib):
            break
        ia, ib = na, nb
    F1, F2 = P[ia], P[ib]
    e, n = frame_of(F1, F2)

    seg = P[ia:ib + 1]
    arc = np.r_[0, np.cumsum(np.hypot(*np.diff(seg, axis=0).T))] * um
    u = (seg - F1) @ e * um                            # along the baseline
    v = (seg - F1) @ n * um                            # height above the baseline
    step = 0.005 if um < 0.04 else 0.01
    grid = np.arange(0, arc[-1] + step / 2, step)
    vs = ndi.gaussian_filter1d(np.interp(grid, arc, v), sigma_um / step, mode="nearest") \
        if sigma_um > 0 else np.interp(grid, arc, v)
    us = np.interp(grid, arc, u)
    k = np.argmax(vs)
    xl, xr = fwhm(us, vs, k)
    p0 = us[k]
    base = np.linalg.norm(F2 - F1) * um
    return dict(ia=ia, ib=ib, arc=arc, grid=grid, F1=F1, F2=F2, e=e, n=n, raw_u=u - p0, raw_v=v, u=us - p0, v=vs,
                height=vs[k], width=xr - xl, xl=xl - p0, xr=xr - p0, base=base,
                feet=(-p0, base - p0),
                peak_xy=F1 + e * (p0 / um) + n * (vs[k] / um),
                peak_foot_xy=F1 + e * (p0 / um),
                half_l=F1 + e * (xl / um) + n * (vs[k] / 2 / um),
                half_r=F1 + e * (xr / um) + n * (vs[k] / 2 / um))


# =============================================================== U2OS cell ==
def measure_u2os(rgb, t_req=24, frame_um=8.4, sigma_um=0.1):
    g = rgb.mean(2)
    rows = runs((g > 245).mean(1) < 0.9, 10)
    cols = runs((g > 245).mean(0) < 0.9, 10)
    big_cols = [c for c in cols if c[1] - c[0] >= 40]
    (y0, y1) = max(rows, key=lambda r: r[1] - r[0])
    if len(big_cols) > 1:                              # crop with several frames
        rows40 = runs((g > 245).mean(1) < 0.9, 40)
        y0, y1 = rows40[0]
        ci = int(np.argmin([abs(t - t_req) for t in PREVOST_TIMES]))
        t_used = PREVOST_TIMES[ci]
        x0, x1 = runs((g[y0:y1] > 245).mean(0) < 0.9, 40)[ci]
    else:                                               # a single cropped frame
        x0, x1 = max(cols, key=lambda c: c[1] - c[0])
        t_used = t_req
    size = min(y1 - y0, x1 - x0)
    um = frame_um / (x1 - x0)
    f = rgb[y0:y0 + size, x0:x0 + size]
    red = (f[..., 0] > 170) & (f[..., 1] < 90) & (f[..., 2] < 90)
    if not red.any():
        raise SystemExit("No red arrow found in the U2OS frame.")
    gray = inpaint_mask(f.mean(2), ndi.binary_dilation(red, iterations=2))
    s = ndi.gaussian_filter(gray, 1.5 * size / 168)
    th = otsu(s)
    cell = s > th
    lab, _ = ndi.label(cell)
    cell = lab == np.bincount(lab.ravel())[1:].argmax() + 1
    cont = longest_contour_xy(cell)
    ry, rx = np.where(red)
    k0 = np.hypot(cont[:, None, 0] - rx[None], cont[:, None, 1] - ry[None]).min(1).argmin()
    arc = np.r_[0, np.cumsum(np.hypot(*np.diff(cont, axis=0).T))] * um
    arc -= arc[k0]
    # initial feet: profile against a line through the edge 1-2 um either side
    win = np.abs(arc) <= 2.5
    P, a = cont[win], arc[win]
    sh = (np.abs(a) >= 1.0) & (np.abs(a) <= 2.0)
    m = P[sh].mean(0)
    _, _, vt = np.linalg.svd(P[sh] - m)
    nrm = vt[1]
    probe = m + nrm * 6 * size / 168
    if s[int(np.clip(probe[1], 0, size - 1)), int(np.clip(probe[0], 0, size - 1))] > th:
        nrm = -nrm
    h = (P - m) @ nrm * um
    h -= np.median(h[sh])
    noise = h[sh].std()
    a2, h2 = smooth_profile(a, h, sigma_um)
    core = np.where(np.abs(a2) <= 0.75)[0]
    k = core[np.argmax(h2[core])]
    fa, fb = initial_feet(a2, h2, k, noise, 2.0)
    ia, ib = np.abs(arc - fa).argmin(), np.abs(arc - fb).argmin()
    r = measure_bump(cont, um, gray, ia, ib, sigma_um)
    r.update(img=gray, edge=cont, um=um, t=t_used, label=f"IRSp53-GFP, t = {t_used} s",
             site=cont[k0])
    return r


# =========================================================== Neuron (SEM) ==
def curvature_end_feet(r, sigma_um=0.02, frac=0.15):
    """Move the feet in to where the bump's concave-up 'knee' ends on each side.
    Walking outwards from the half-height points, the foot is the last zero crossing
    of the second derivative before it turns clearly negative (< -frac * max|d2|),
    i.e. where the flank stops curving and the flat (or convex) shoulder begins."""
    u, v = r["u"], r["v"]
    step = u[1] - u[0]
    vs = ndi.gaussian_filter1d(v, sigma_um / step, mode="nearest")
    d2 = np.gradient(np.gradient(vs, step), step)
    lim = -frac * np.abs(d2).max()
    k = np.argmax(vs)
    out = []
    for step_dir, start in ((-1, np.searchsorted(u, r["xl"])),
                            (1, np.searchsorted(u, r["xr"]))):
        i, last0 = start, None
        while 0 < i < len(u) - 1 and d2[i] > lim:
            if d2[i] >= 0 > d2[i + step_dir]:           # + to - going outwards
                last0 = i
            i += step_dir
        out.append(last0 if last0 is not None else (0 if step_dir < 0 else len(u) - 1))
    # grid index -> edge-point index
    return [r["ia"] + int(np.abs(r["arc"] - r["grid"][g]).argmin()) for g in out]


def measure_sem(rgb, panel=1, sigma_um=0.02):
    g = rgb.mean(2)
    y0, y1 = runs((g < 200).mean(1) > 0.5, 30)[0]       # dark strip of SEM panels
    cols = runs((g[y0 + 5:y1 - 5] > 235).mean(0) < 0.6, 30)
    px0, px1 = cols[0]
    bar = 0                                              # 1 um bar in panel 1
    for y in range(y0, y0 + (y1 - y0) // 4):
        for r0, r1 in runs(g[y, px0:px1] > 190):
            bar = max(bar, r1 - r0)
    if bar < 15:
        raise SystemExit("SEM scale bar not found")
    um = 1.0 / bar
    x0, x1 = cols[panel - 1]
    x0, x1 = x0 + 6, x1 - 4                              # skip panel borders
    img = g[y0 + 2:y1 - 2, x0:x1]
    Pm = ndi.gaussian_filter(img, 1.0)
    Hh, Ww = Pm.shape
    G = np.diff(Pm, axis=0)
    lo = int(0.55 * Hh)
    st = np.array([np.argmax(G[lo:, c]) + lo for c in range(Ww)])   # shaft top edge
    bg = np.median(Pm[: Hh // 3])
    edge = []
    for c in range(Ww):                                   # walk up the protrusion
        r = int(st[c]) + 1
        rim = Pm[r:r + 4, c].max()
        thr = bg + 0.4 * (rim - bg)
        while r > 1 and Pm[r - 1, c] > thr:
            r -= 1
        edge.append(r - (Pm[r - 1, c] - thr) / (Pm[r, c] - Pm[r - 1, c] + 1e-9) if r > 1 else r)
    edge = ndi.median_filter(np.array(edge, float), 3)
    x = np.arange(Ww)
    sl, ic, _, _ = theilslopes(st, x)
    h = ((ic + sl * x) - edge) * um
    pos = x * um
    inner = (pos > 0.1) & (pos < pos[-1] - 0.1)
    k = np.where(inner)[0][np.argmax(ndi.median_filter(h, 3)[inner])]
    flank = inner & (np.abs(pos - pos[k]) > 0.5)
    noise = h[flank].std()
    gp, gh = smooth_profile(pos, h, sigma_um)
    kg = np.abs(gp - pos[k]).argmin()
    fa, fb = initial_feet(gp, gh, kg, noise, 0.6)
    P = np.stack([x.astype(float), edge], 1)
    r = measure_bump(P, um, Pm, int(round(fa / um)), int(round(fb / um)), sigma_um)
    ia, ib = curvature_end_feet(r)                       # raise the feet to the knees
    r = measure_bump(P, um, Pm, ia, ib, sigma_um, rest=False)
    r.update(img=img, edge=P, um=um, label=f"SEM, dendrite (Fig. S1A, panel {panel})",
             bar_px=bar)
    return r


# ==================================================================== plot ==
def draw(sub, r, title, crop_lower=False, letter=None):
    sub.suptitle(title, fontsize=18*FS, fontweight="bold", y=0.985)
    if letter:
        sub.text(0.01, 0.99, letter, fontsize=22*FS, fontweight="bold", va="top", ha="left")
    ax_i, ax_p = sub.subplots(1, 2, gridspec_kw={"width_ratios": [1, 1.45]})
    sub.subplots_adjust(left=0.03, right=0.98, top=0.80, bottom=0.27, wspace=0.28)
    img = r["img"]
    H, W = img.shape
    ax_i.imshow(img, cmap="gray")
    E = r["edge"].copy()
    E[(E[:, 0] < 2) | (E[:, 1] < 2) | (E[:, 0] > W - 4) | (E[:, 1] > H - 4)] = np.nan
    ax_i.plot(E[:, 0], E[:, 1], color="#ff9f1c", lw=1.4, label="edge")
    ext = 0.25 * np.linalg.norm(r["F2"] - r["F1"])
    L = np.array([r["F1"] - r["e"] * ext, r["F2"] + r["e"] * ext])
    ax_i.plot(L[:, 0], L[:, 1], color="cyan", lw=1.6, label="baseline (0)")
    for F in (r["F1"], r["F2"]):
        ax_i.plot(*F, "o", ms=8, mfc="none", mec="cyan", mew=2)
    ax_i.annotate("", xy=r["peak_xy"], xytext=r["peak_foot_xy"],
                  arrowprops=dict(arrowstyle="<->", color="r", lw=1.6))
    ax_i.plot([r["half_l"][0], r["half_r"][0]], [r["half_l"][1], r["half_r"][1]],
              color="#e9c46a", lw=2, label="width at half height")
    bar = 1 / r["um"]
    if crop_lower:                                        # SEM: show the dendrite
        y_top = max(0, r["peak_xy"][1] - 0.9 / r["um"])
        ax_i.set_ylim(H, y_top)
        ax_i.plot([W - 4 - bar, W - 4], [y_top + 0.12 / r["um"]] * 2, "w", lw=3)
    else:                                                 # U2OS: zoom on the bump
        cx, cy = (r["F1"] + r["F2"]) / 2
        half = 2.6 / r["um"]
        ax_i.set_xlim(max(0, cx - half), min(W, cx + half))
        ax_i.set_ylim(min(H, cy + half), max(0, cy - half))
        xr_, yb = min(W, cx + half) - 3, min(H, cy + half) - 3
        ax_i.plot([xr_ - bar, xr_], [yb, yb], "w", lw=3)
    ax_i.legend(fontsize=8*FS, loc="upper center", bbox_to_anchor=(0.5, -0.02),
                frameon=False)
    ax_i.set_title(f"{r['label']}\n(white bar = 1 µm)", fontsize=10*FS)
    ax_i.axis("off")

    ax = ax_p
    inside = (r["raw_u"] >= r["feet"][0] - 1e-9) & (r["raw_u"] <= r["feet"][1] + 1e-9)
    ax.plot(r["raw_u"][inside], r["raw_v"][inside] * 1000, color="0.6", lw=0.8, label="raw")
    ax.plot(r["u"], r["v"] * 1000, "k-", lw=1.9, label="smoothed")
    ax.axhline(0, color="cyan", lw=1.6, label="baseline (0)")
    for f in r["feet"]:
        ax.axvline(f, color="cyan", ls="--", lw=0.9)
    hgt = r["height"] * 1000
    ax.plot([0, 0], [0, hgt], "r-", lw=1.4)
    ax.annotate("", xy=(r["xr"], hgt / 2), xytext=(r["xl"], hgt / 2),
                arrowprops=dict(arrowstyle="<->", color="#e9a400", lw=1.6))
    unit_h = f"{hgt:.0f} nm"
    ax.text(0.02, 0.97, f"height {unit_h}\nwidth (FWHM) {r['width']:.2f} µm\n"
            f"base {r['base']:.2f} µm", transform=ax.transAxes, va="top", fontsize=11*FS,
            color="r", bbox=dict(fc="w", ec="none", alpha=0.8))
    ax.set_xlim(*r["feet"])
    ax.set_ylim(-0.05 * hgt, hgt * 1.8)
    ax.set_xlabel("distance along the baseline from the peak (µm)")
    ax.set_ylabel("height above baseline (nm)")
    ax.set_title("edge height above the baseline\n(between the cyan circles)", fontsize=10*FS)
    ax.legend(fontsize=8*FS, loc="upper right")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prevost", required=True, help="U2OS crop (24 s frame, or all 4)")
    ap.add_argument("--mancinelli", required=True, help="SEM strip, SI Fig. S1A")
    ap.add_argument("--prevost-time", type=int, default=24)
    ap.add_argument("--prevost-frame-um", type=float, default=8.4)
    ap.add_argument("--sem-panel", type=int, default=1)
    ap.add_argument("--smooth-um", type=float, default=0.1)
    ap.add_argument("--sem-smooth-um", type=float, default=0.02)
    ap.add_argument("-o", "--out", default="SuppFig7.png")
    a = ap.parse_args()

    u2 = measure_u2os(load_rgb(a.prevost), a.prevost_time, a.prevost_frame_um, a.smooth_um)
    ne = measure_sem(load_rgb(a.mancinelli), a.sem_panel, a.sem_smooth_um)
    for name, r in [("U2OS cell", u2), ("Neuron", ne)]:
        print(f"{name:10s} {r['label']}")
        print(f"   height {r['height'] * 1000:.0f} nm   width (FWHM) {r['width']:.2f} µm   "
              f"base {r['base']:.2f} µm   ({r['um'] * 1000:.0f} nm/px)")

    fig = plt.figure(figsize=(16, 19))
    top, bottom, foot = fig.subfigures(3, 1, height_ratios=[1, 1, 0.16])
    draw(top, u2, "U2OS cell", letter="A")
    draw(bottom, ne, "Neuron", crop_lower=True, letter="B")
    foot.text(0.5, 0.5, "Baseline = straight line joining the bump's feet (cyan circles), "
              "resting on the edge.\nHeight = peak above it; width = full width at half "
              "height; base = foot to foot.\nU2OS scale from the original figure "
              "(frame = 8.4 µm); SEM scale from its 1 µm bar.", ha="center", va="center",
              fontsize=9*FS)
    fig.savefig(a.out, dpi=120)
    print(f"saved {a.out}")


if __name__ == "__main__":
    main()
