#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Supp Fig 4: sensitivity of proto-spine size to the signalling pathway.

Site 2 of Fig 5 A alone (no spine at site 1): 8 bursts of 4 pulses at 100 Hz,
1 s apart, from 25 s, an infusion of active IRSp53 and a 15-dimer nucleus at
30 s; Tiam kcat 50 /s, background Kb 0.005 /s, 150 s. Screen suppS4
(make_pairA_screen.py): total Tiam 0.5-4 uM x Rac 0.5-4 uM x IRSp53 (dimer)
1, 2, 4 uM. Read: the largest diameter, height and cap area the dome reaches.

    python3 make_suppfig4.py                       # from data/peaks.csv (stored)
    python3 make_suppfig4.py --runs ../Fig5/runs/suppS4   # remake data/peaks.csv
"""
import argparse, glob, os, re
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PEAKS = os.path.join(HERE, "data", "peaks.csv")
LEVELS = (0.5, 1, 2, 4)
DIMERS = (1, 2, 4)


def _read(base, name):
    try:
        return pd.read_csv(base + name + ".csv", index_col=0).values
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return None


def peaks(folder):
    """Largest diameter (um), height (um), cap area (um^2) and N per run.
    r_base = r_m sin(theta), with r_m from height = (r_p + r_m)(1 - cos theta)."""
    rows = []
    for log in sorted(glob.glob(os.path.join(folder, "pairA_*_.log"))):
        base = log[:-4]
        m = re.search(r"tiam([\d.]+)_rac([\d.]+)_dim([\d.]+)_$", base)
        r = dict(tiam=float(m[1]), rac=float(m[2]), dimer=float(m[3]),
                 dia=0.0, height=0.0, area=0.0, N=0.0)
        th, H, rp, N = (_read(base, n) for n in ("theta", "height", "rp", "phitot"))
        if th is not None and th.size and H is not None and H.shape == th.shape:
            with np.errstate(invalid="ignore", divide="ignore"):
                rm = H / (1 - np.cos(th)) - rp
                rb = rm * np.sin(th) * 1e6
                Hu = H * 1e6
            r.update(dia=np.nanmax(np.r_[2 * rb.ravel(), 0]),
                     height=np.nanmax(np.r_[Hu.ravel(), 0]),
                     area=np.nanmax(np.r_[(np.pi * (rb ** 2 + Hu ** 2)).ravel(), 0]),
                     N=np.nanmax(np.r_[N.ravel(), 0]) if N is not None else np.nan)
        rows.append(r)
    d = pd.DataFrame(rows).sort_values(["dimer", "rac", "tiam"])
    os.makedirs(os.path.dirname(PEAKS), exist_ok=True)
    d.to_csv(PEAKS, index=False, float_format="%.5g")
    print(f"{len(d)} runs -> {PEAKS}")
    return d


def plot(d, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 15})
    rows = (("dia", "Diameter", "Diameter (µm)", "{:.2f}"),
            ("height", "Height", "Height (µm)", "{:.2f}"),
            ("area", "Area", "Area (µm²)", "{:.2f}"))
    fig = plt.figure(figsize=(14, 13.5))
    gs = fig.add_gridspec(3, 4, width_ratios=[1, 1, 1, 0.06], wspace=0.15, hspace=0.25,
                          left=0.12, right=0.92, top=0.93, bottom=0.07)
    for i, (col, name, unit, fmt) in enumerate(rows):
        vmax = d[col].max()
        for j, dim in enumerate(DIMERS):
            ax = fig.add_subplot(gs[i, j])
            g = d[d.dimer == dim].pivot(index="rac", columns="tiam", values=col)
            g = g.reindex(index=list(LEVELS), columns=list(LEVELS))
            im = ax.imshow(g.values, cmap="viridis", vmin=0, vmax=vmax, aspect="auto")
            for (a, b), v in np.ndenumerate(g.values):
                ax.text(b, a, fmt.format(v), ha="center", va="center", fontsize=13,
                        color="white" if v < 0.6 * vmax else "black")
            ax.set_xticks(range(4), [f"{v:g}" for v in LEVELS])
            ax.set_yticks(range(4), [f"{v:g}" for v in LEVELS] if j == 0 else [])
            for s in np.arange(-0.5, 4):
                ax.axhline(s, color="white", lw=1.5)
                ax.axvline(s, color="white", lw=1.5)
            ax.tick_params(length=0)
            if j == 0:
                ax.set_ylabel("Rac (µM)")
                ax.text(-0.42, 0.5, name, transform=ax.transAxes, rotation=90, ha="center",
                        va="center", fontsize=19, fontweight="bold")
            if i == 2:
                ax.set_xlabel("Tiam (µM)")
            if i == 0:
                ax.set_title(f"IRSp53 = {dim:g} µM")
                ax.text(-0.12, 1.06, "ABC"[j], transform=ax.transAxes, fontsize=22,
                        fontweight="bold", ha="right")
        fig.colorbar(im, cax=fig.add_subplot(gs[i, 3]), label=unit)
    fig.savefig(out, dpi=150)
    print(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs", help="suppS4 run folder: remake data/peaks.csv from it")
    ap.add_argument("--out", default=os.path.join(HERE, "SuppFig4.png"))
    a = ap.parse_args()
    d = peaks(a.runs) if a.runs else pd.read_csv(PEAKS)
    for col in ("dia", "height", "area", "N"):
        print(col)
        print(d.pivot_table(index=["dimer", "rac"], columns="tiam", values=col).round(3).to_string())
    plot(d, a.out)


if __name__ == "__main__":
    main()
