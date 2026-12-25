#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Supp Fig 3: signalling response to single pulses and bursts, against release height.

The chemistry of Fig 5 alone (no domes, no membrane binding): the
jardesigner/MOOSE cell of Fig 5 (../Fig5/fig5_model.py, JarRD) with the
kinetic model IRSp53_activation.g in every 0.2 um voxel, on a 10 um
dendrite. Glutamate is released at the middle of the dendrite (x = 5 um), at
height y above it, and reaches each compartment by the analytical 3-D
diffusion kernel with clearance (Eq. S36; glu_tau as Fig 5). Chemical
settings as the Fig 5 production runs (Tiam kcat 50, IRSp53_inactive 2 uM).

Three input patterns, each starting at SETTLE s and run to RUNTIME s:
  single  60 single pulses at 1 Hz
  b40     6 bursts of 10 pulses at 40 Hz (25 ms apart), one burst per second
  b100    15 bursts of 4 pulses at 100 Hz (10 ms apart), 5 bursts per second
          (Fig 5's burst)

A-C  Space-time maps of Ca, total active CaMKII (tot_act_CaMKII, as Fig 4), active Tiam (Tiam1),
     Rac_GTP and IRSp53_active, release at y = 0.25 um (Fig 5's height); one
     column per pattern.
D-I  Peak of the dendrite-mean Ca (D-F) and IRSp53_active (G-I) against
     release height y.

    python3 make_suppfig3.py              # -> SuppFig3.png, from data/
    python3 make_suppfig3.py --runs       # 3 patterns x 11 heights (~40 min on 14 cores)
"""
import argparse
import multiprocessing as mp
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(FIGS, "Fig5"))

DATA = os.path.join(HERE, "data")
LENGTH = 10e-6             # m
X_RELEASE = 5e-6           # m
SETTLE = 15.0              # s without input
RUNTIME = 200.0            # s
SAMPLE_DT = 0.1            # s, stored fields
CA_DT = 1e-3               # s, Ca sampling (its peaks last a few ms)
KCAT, DIMER, GLU_TAU = 50.0, 2e-3, 0.01      # as Fig 5 (prod1, kcat 50)
HEIGHTS = [0.1, 0.25, 0.5, 0.75, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]   # um
MAP_Y = 0.25               # um, the maps
PATTERNS = {               # n events, period (s), pulses per event, interval within (s)
    "single": dict(n=60, period=1.0, burst_n=1, burst_dt=0.0,
                   title="single pulses (60 at 1 Hz)"),
    "b40": dict(n=6, period=1.0, burst_n=10, burst_dt=0.025,
                title="6 bursts of 10 pulses at 40 Hz"),
    "b100": dict(n=15, period=0.2, burst_n=4, burst_dt=0.01,
                 title="15 bursts of 4 pulses at 100 Hz"),
}
SPECIES = {"Ca": "CaM_gr/Ca", "CaMKII": "CaMKII_gr/tot_act_CaMKII", "Tiam": "IRSp53_gr/Tiam1",
           "Rac": "IRSp53_gr/Rac_GTP", "IRSp53": "IRSp53_gr/IRSp53_active"}


def run_name(pat, y):
    return os.path.join(DATA, f"{pat}_y{y:g}.npz")


def pulses(pat, y):
    p = PATTERNS[pat]
    M = sys.modules["fig5_model"]
    return [(SETTLE + k * p["period"] + i * p["burst_dt"], X_RELEASE, y * 1e-6, M.SOURCE)
            for k in range(p["n"]) for i in range(p["burst_n"])]


def run_one(job):
    pat, y = job
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[v] = "1"
    import fig5_model as M
    M.LENGTH = LENGTH
    t0 = time.time()
    be = M.JarRD(kcat_tiam=KCAT, dimer_conc=DIMER)
    glu = M.GluInput(be, pulses(pat, y), glu_tau=GLU_TAU)
    moose = be.moose
    ca = moose.vec(be.chem + SPECIES["Ca"])
    tabs = []                                   # Ca in every voxel at CA_DT
    for i in range(be.n_vox):
        tab = moose.Table2(f"/model/catab{i}")
        moose.connect(tab, "requestOut", ca[i], "getConc")
        tabs.append(tab)
    moose.setClock(tabs[0].tick, CA_DT)
    moose.reinit()
    vecs = {k: moose.vec(be.chem + v) for k, v in SPECIES.items()}
    n_step = int(round(1.0 / SAMPLE_DT))
    T = [0.0]
    F = {k: [np.array(v.conc)] for k, v in vecs.items()}
    t = 0.0
    while t < RUNTIME - 1e-9:
        glu.fill(t, t + 1.0)
        for _ in range(n_step):
            be.advance(SAMPLE_DT)
            t = round(t + SAMPLE_DT, 6)
            T.append(t)
            for k, v in vecs.items():
                F[k].append(np.array(v.conc))
    ca_fine = np.array([tab.vector for tab in tabs])          # (n_vox, n_t)
    n = ca_fine.shape[1] // int(round(SAMPLE_DT / CA_DT)) * int(round(SAMPLE_DT / CA_DT))
    ca_bin = ca_fine[:, :n].reshape(be.n_vox, -1, int(round(SAMPLE_DT / CA_DT))).max(axis=2)
    out = dict(t=np.array(T), x=be.x * 1e6, ca_mean_fine=ca_fine.mean(axis=0) * 1e3,
               **{f"{k}_mean": np.array(F[k]).mean(axis=1) * 1e3 for k in SPECIES})
    if y == MAP_Y:                              # the maps: every voxel (uM)
        out.update({f"{k}_map": (np.array(F[k]) * 1e3).astype(np.float32) for k in SPECIES})
        out["Ca_map"] = (np.vstack([F["Ca"][0], ca_bin.T]) * 1e3).astype(np.float32)  # max over
                                                                  # the SAMPLE_DT bin ending at t
    np.savez_compressed(run_name(pat, y), **out)
    return job, time.time() - t0


def make_data(jobs, only=None):
    os.makedirs(DATA, exist_ok=True)
    todo = [(p, y) for p in PATTERNS for y in HEIGHTS if only is None or (p, y) in only]
    t0 = time.time()
    with mp.get_context("spawn").Pool(jobs, maxtasksperchild=1) as pool:   # one MOOSE model per process
        for i, (job, dt) in enumerate(pool.imap_unordered(run_one, todo), 1):
            print(f"[{i}/{len(todo)}] {job}: {dt:.0f} s (elapsed {time.time() - t0:.0f} s)", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs", action="store_true", help="redo the 33 runs")
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--maps", action="store_true", help="redo only the three runs of the maps")
    ap.add_argument("--test", action="store_true", help="one short run into data_test/ (timing)")
    ap.add_argument("--out", default=os.path.join(HERE, "SuppFig3.png"))
    a = ap.parse_args()
    global DATA, RUNTIME
    if a.test:
        DATA, RUNTIME = os.path.join(HERE, "data_test"), 20.0
        os.makedirs(DATA, exist_ok=True)
        print(run_one(("b100", MAP_Y)))
        return
    if a.runs:
        make_data(a.jobs)
    elif a.maps:
        make_data(a.jobs, only=[(p, MAP_Y) for p in PATTERNS])
    plot(a.out)


# Map time windows, from the first submission's heatmap script: chemistry to 180 s
# after the first pulse; Ca only to just past the input (60 s single, 12 s bursts).
MAP_TMAX = 180.0
CA_TMAX = {"single": 70.0, "b40": 12.0, "b100": 12.0}


def plot(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labels = {"Ca": "Ca", "CaMKII": "CaMKII$_{act}$", "Tiam": "Tiam$_{act}$", "Rac": "Rac-GTP",
              "IRSp53": "IRSp53$_{act}$"}
    plt.rcParams.update({"font.size": 18})
    fig = plt.figure(figsize=(18, 18))
    outer = fig.add_gridspec(2, 1, height_ratios=[5, 2.3], hspace=0.15,
                             left=0.07, right=0.96, top=0.94, bottom=0.035)
    gmap = outer[0].subgridspec(5, 3, hspace=0.3, wspace=0.42)
    gprof = outer[1].subgridspec(2, 3, hspace=0.55, wspace=0.42)
    rows = []
    for j, pat in enumerate(PATTERNS):
        z = np.load(run_name(pat, MAP_Y))
        on = z["t"] >= SETTLE
        t = z["t"][on] - SETTLE
        for i, k in enumerate(SPECIES):
            ax = fig.add_subplot(gmap[i, j])
            tmax = (CA_TMAX[pat] if k == "Ca" else MAP_TMAX)
            keep = t <= tmax
            m = z[f"{k}_map"][on][keep]
            im = ax.imshow(m, aspect="auto", origin="lower", cmap="cividis",
                           extent=(0, LENGTH * 1e6, t[keep][0], t[keep][-1]))
            cb = fig.colorbar(im, ax=ax, pad=0.02)
            cb.set_label("µM", fontsize=19)
            cb.ax.tick_params(labelsize=17.5)
            cb.locator = matplotlib.ticker.MaxNLocator(3); cb.update_ticks()
            ax.set_title(labels[k], fontsize=16.5)
            ax.set_ylabel("Time (s)", fontsize=19)
            ax.tick_params(labelsize=17.5)
            ax.set_xticks([0, 5, 10])
            if i == len(SPECIES) - 1:
                ax.set_xlabel("x (µm)", fontsize=19)
            else:
                ax.tick_params(labelbottom=False)
            if i == 0:
                ax.text(-0.3, 1.2, "ABC"[j], transform=ax.transAxes, fontsize=20, fontweight="bold")
                ax.text(0.5, 1.45, PATTERNS[pat]["title"], transform=ax.transAxes, ha="center",
                        fontsize=18)
        for y in HEIGHTS:
            z = np.load(run_name(pat, y))
            on = z["t"] >= SETTLE                       # peaks after the input starts
            rows.append(dict(pattern=pat, y=y,
                             Ca_peak=z["ca_mean_fine"][int(round(SETTLE / CA_DT)):].max(),
                             IRSp53_peak=z["IRSp53_mean"][on].max(),
                             IRSp53_end=z["IRSp53_mean"][-1]))
    import pandas as pd
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(HERE, "peaks.csv"), index=False, float_format="%.6g")
    for r, (col, colour, lab) in enumerate((("Ca_peak", "m", "peak Ca (µM)"),
                                            ("IRSp53_peak", "g", "peak IRSp53$_{act}$ (µM)"))):
        top = 1.1 * df[col].max()
        for j, pat in enumerate(PATTERNS):
            ax = fig.add_subplot(gprof[r, j])
            d = df[df.pattern == pat]
            ax.plot(d.y, d[col], "-*", color=colour, lw=2, ms=9)
            ax.set_ylim(0, top)
            ax.set_ylabel(lab, fontsize=16.5)
            ax.set_xlabel("Release height y (µm)", fontsize=16.5)
            ax.spines[["top", "right"]].set_visible(False)
            ax.text(-0.3, 1.1, "DEFGHI"[3 * r + j], transform=ax.transAxes, fontsize=20,
                    fontweight="bold")
    fig.savefig(out, dpi=150)
    print(out)
    print(df.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
