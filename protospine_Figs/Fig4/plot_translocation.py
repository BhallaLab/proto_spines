#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""A proxy for Camui-alpha translocation to the PSD, and the fluorescence it
leaves, for the single-voxel CaMKII runs at dendritic (CaMKII) and spine
(CaMKII_spine) Ca. Fits K_T and K_R for Fig 4 D. Writes Camui_translocation.png.

Camui-alpha reports CaMKII that is thr286-phosphorylated (without thr305) or
CaM-bound:  Camui = CaMKII_CaM + CaMKII_thr286_p_CaM + CaMKII_thr286.
Activated CaMKII translocates to the PSD, where its fluorescence signal is lost
(by quenching, clustering and the like; Otmakhov et al., PLoS ONE 2015). The proxy, computed from the recorded
trajectories (it does not feed back on the chemistry): the fraction f of the
Camui pool at the PSD follows
    df/dt = k_t * a * (1 - f) - k_r * f,   a = Camui / total CaMKII,
and the remaining signal is Camui * (1 - f). k_t and k_r are fitted to the
experiment (normalised as in Fig 4: RMSD of (x - min)/(max - min)). Fig 4 D
uses the spine-Ca fit (plot_fig4.py: K_T, K_R).

Usage: python3 plot_translocation.py [--data DIR] [--out FILE]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from make_fig4_data import RUNS, model_spec
from plot_fig4 import EXP, norm, pvalue, rmsd, translocated

HERE = os.path.dirname(os.path.abspath(__file__))
FORMS = ["CaMKII", "CaMKII_CaM", "CaMKII_thr286_p_CaM", "CaMKII_thr286", "CaMKII_p_p_p",
         "CaMK_thr306"]
KT = np.logspace(-2, 1, 61)      # 1/s, translocation rate at full activation
KR = np.logspace(-4, 0, 81)      # 1/s, return from the PSD
CASES = [("CaMKII", "dendritic Ca (1.6 uM peak)"), ("CaMKII_spine", "spine Ca (10 uM peak)")]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", default=os.path.join(HERE, "data"))
    ap.add_argument("--out", default=os.path.join(HERE, "Camui_translocation.png"))
    args = ap.parse_args()
    cell = model_spec()["cellProto"]
    uM = np.pi * (cell["dendDia"] / 2) ** 2 * cell["dendLen"] * 1e3 * 6.022e23 / 1e6
    ex = pd.read_csv(os.path.join(EXP, "collated_CaMKII_error.csv"))
    fig, ax = plt.subplots(2, 4, figsize=(26, 10))
    for row, (run, lab) in enumerate(CASES):
        d = pd.read_csv(os.path.join(args.data, f"fig4_{run}.csv"))
        t = (d["time"] - RUNS[run]["first"]).to_numpy()
        c = {k: d[k].to_numpy() / uM for k in FORMS}
        camui = c["CaMKII_CaM"] + c["CaMKII_thr286_p_CaM"] + c["CaMKII_thr286"]
        a = camui / sum(c.values())
        # fit: RMSD over the (kt, kr) grid
        err = np.full((len(KT), len(KR)), np.nan)
        for i, kt in enumerate(KT):
            for j, kr in enumerate(KR):
                y = norm(camui * (1 - translocated(t, a, kt, kr)))
                err[i, j] = rmsd(ex["time"], t, ex["life"], y)
        i, j = np.unravel_index(np.nanargmin(err), err.shape)
        kt, kr = KT[i], KR[j]
        f = translocated(t, a, kt, kr)
        sig = camui * (1 - f)
        y0, y = norm(camui), norm(sig)
        r0, p0 = rmsd(ex["time"], t, ex["life"], y0), pvalue(ex["time"], t, ex["life"], y0)
        r1, p1 = rmsd(ex["time"], t, ex["life"], y), pvalue(ex["time"], t, ex["life"], y)
        print(f"{run}: best k_t {kt:.3g}/s, k_r {kr:.3g}/s (1/k_r {1/kr:.0f} s); "
              f"Camui RMSD {r0:.2f} p {p0:.1e} -> remaining signal RMSD {r1:.2f} p {p1:.1e}; "
              f"signal peak at {t[np.argmax(sig)]:.1f} s; f at 13/50/89 s "
              + "/".join(f"{f[np.argmin(abs(t - x))]:.2f}" for x in (13, 50, 89))
              + f"; active fraction max {a.max():.2f}")
        # A: absolute
        q = ax[row, 0]
        q.plot(t, camui, "k", label="Camui (all)")
        q.plot(t, camui * f, "r", label="at the PSD")
        q.plot(t, sig, "g", lw=2.5, label="remaining signal")
        q.set(title=f"{lab}", ylabel=r"$\mu M$", xlim=(-2, 250))
        q.legend(frameon=False)
        # B: fraction translocated
        q = ax[row, 1]
        q.plot(t, f, "r")
        q.set(title="fraction of Camui at the PSD, f", xlim=(-2, 250), ylim=(0, 1))
        # C: against the experiment
        q = ax[row, 2]
        q.errorbar(ex["time"], ex["life"], yerr=[ex["lerror"], ex["uerror"]], color="m", label="Exp")
        q.plot(t, y0, "k", label=f"Camui: RMSD {r0:.2f}, p {p0:.1e}")
        q.plot(t, y, "g", lw=2.5, label=f"remaining: RMSD {r1:.2f}, p {p1:.1e}")
        q.set(title=f"normalised (k_t {kt:.2g}/s, k_r {kr:.2g}/s)", xlim=(-1, 100))
        q.legend(frameon=False, fontsize="small")
        # D: RMSD landscape
        q = ax[row, 3]
        im = q.pcolormesh(KR, KT, err, shading="auto", cmap="viridis_r", vmax=0.5)
        q.plot(kr, kt, "r*", ms=15)
        q.set(xscale="log", yscale="log", xlabel="k_r (1/s)", ylabel="k_t (1/s)", title="RMSD")
        fig.colorbar(im, ax=q)
        for q in ax[row, :3]:
            q.axvspan(0, 90, color="0.93", zorder=0)
            q.set_xlabel("time from first pulse (s)")
            q.spines[["right", "top"]].set_visible(False)
    fig.suptitle("Camui-alpha translocation proxy: df/dt = k_t a (1 - f) - k_r f, "
                 "signal = Camui (1 - f) (grey: the train)")
    fig.tight_layout()
    fig.savefig(args.out, dpi=90)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
