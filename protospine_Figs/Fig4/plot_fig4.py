#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Plot Fig 4 (synaptic signalling model compared with experiments) from the
data written by make_fig4_data.py and the digitised experiments in exp/.

  A   reaction block diagram (schematic): left empty and unlabelled, added
      with its label when the figure is assembled
  B   glutamate at the dendrite against release height y (analytical, Eq. S36)
      against the AMPAR current (ref. 30)
  C   calcium after one glutamate release, simulation against experiment (ref. 81)
  D   the Camui-alpha signal, 45 pulses at 0.5 Hz, against experiment
      (Otmakhov et al., PLoS ONE 2015). A special case (see below): spine
      Ca, the Camui reporter, and translocation to the PSD
  E   Rac1-GTP, 30 pulses at 0.5 Hz, against experiment (Hedrick et al.,
      Nature 2016, Fig 1d; ref. 82). Spine conditions (run Rac_spine): 10 uM
      Ca and CaMKII PP1 kcat /5 for CaMKII at the PSD
  F   activated IRSp53, the model's dendritic conditions (run Rac; simulation
      only): what we predict for Fig 5

Panels C-F come from the single-voxel model (make_fig4_data.py --model single:
one dendrite compartment and voxel, driven by the glutamate time course
directly under the release site).

Panel D is treated as a special case, because its experiment differs from the
main model in three ways: it was done in spines, it reads out CaMKII with the
Camui-alpha FRET reporter, and activated CaMKII translocates to the PSD, which
does not happen in the dendritic shaft. So D uses
  - the CaMKII_spine run: the NMDA Gbar scaled for a 10 uM Ca peak;
  - the Camui sum, the forms Camui-alpha reports (thr286-phosphorylated
    without thr305, or CaM-bound): CaMKII_CaM + CaMKII_thr286_p_CaM + CaMKII_thr286;
  - a proxy for translocation, computed from the recorded trajectories (it
    does not feed back on the chemistry): the fraction f of the Camui pool at
    the PSD follows df/dt = K_T a (1 - f) - K_R f, with a = Camui / total
    CaMKII, and translocated Camui gives no signal, so the signal is
    Camui (1 - f). K_T was fitted to the experiment (plot_translocation.py);
    the fit is flat for K_R below ~3e-3/s, i.e. no return within the 100 s
    of the data, so K_R = 0.

References for panel D:
  Otmakhov N, et al. (2015) PLoS ONE (main citation: the Camui-alpha
    experiment and the loss of its signal in spines).
  Takao K, et al. (2005) J Neurosci (the Camui-alpha reporter).
  Erickson JR, et al. (2008) Cell. All curves are normalised: (x - min) /
(max - min) for the simulations, x / max for the calcium experiment. Times are from the first glutamate pulse. The RMSD
and Pearson p-values are computed as in the paper code (heatmap_sim.py) and
printed.

Usage: python3 plot_fig4.py [--data DIR] [--out Fig4.png]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

from make_fig4_data import ECD, RUNS

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.join(HERE, "exp")
# Panel D: the Camui-alpha signal with translocation to the PSD
CAMUI = ["CaMKII_CaM", "CaMKII_thr286_p_CaM", "CaMKII_thr286"]
CAMKII_ALL = CAMUI + ["CaMKII", "CaMKII_p_p_p", "CaMK_thr306"]
K_T = 0.056     # 1/s, translocation rate at full activation (fitted)
K_R = 0.0       # 1/s, return from the PSD


def translocated(t, a, kt=K_T, kr=K_R):
    """Fraction f(t) of the Camui pool at the PSD: df/dt = kt a (1 - f) - kr f,
    f(0) = 0, solved exactly over each step with a held at its value at the
    start of the step."""
    t, a = np.asarray(t, float), np.asarray(a, float)
    f = np.zeros_like(a)
    for i, dt in enumerate(np.diff(t)):
        k = kt * a[i] + kr
        finf = kt * a[i] / k if k > 0 else 0.0
        f[i + 1] = finf + (f[i] - finf) * np.exp(-k * dt)
    return f


def camui_signal(d, kt=K_T, kr=K_R):
    """(Camui sum, remaining signal Camui (1 - f)) in molecules, from a run's
    DataFrame."""
    camui = sum(d[k].to_numpy() for k in CAMUI)
    a = camui / sum(d[k].to_numpy() for k in CAMKII_ALL)
    return camui, camui * (1 - translocated(d["time"], a, kt, kr))


def glutamate_profile(height_um, t, source=8000.0, elec_dx=0.1e-6):
    """Eq. S36 at the dendrite under the release, as in heatmap_sim.py."""
    h = height_um * 1e-6
    return elec_dx * elec_dx * source / (4 * np.pi * t * ECD) * np.exp(-h * h / (4 * ECD * t))


def match(exp_time, sim_time):
    """For each experimental time, the first simulation index within 0.1 s
    (the last index if there is none, as in the paper code)."""
    sim_time = np.asarray(sim_time)
    out = []
    for te in exp_time:
        hit = np.nonzero(np.abs(sim_time - te) < 0.1)[0]
        out.append(hit[0] if len(hit) else len(sim_time) - 1)
    return np.asarray(out)


def rmsd(exp_time, sim_time, data_exp, data_sim):
    j = match(exp_time, sim_time)
    return np.sqrt(np.mean((np.asarray(data_sim)[j] - np.asarray(data_exp)) ** 2))


def pvalue(exp_time, sim_time, data_exp, data_sim):
    j = match(exp_time, sim_time)
    return pearsonr(np.asarray(data_exp), np.asarray(data_sim)[j]).pvalue


def norm(x):
    x = np.asarray(x, float) - np.min(x)
    return x / x.max()


def legend(a, **kw):
    """Legend with the experiment (red, label starting 'Exp') first."""
    h, l = a.get_legend_handles_labels()
    order = sorted(range(len(l)), key=lambda i: not l[i].startswith("Exp"))
    a.legend([h[i] for i in order], [l[i] for i in order], frameon=False, **kw)


def stats(a, rm, p, y=(0.5, 0.25), x=0.25):
    a.text(x, y[0], f"p = {p:.2e}", transform=a.transAxes)
    a.text(x, y[1], f"RMSD = {rm:.2f}", transform=a.transAxes)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", default=os.path.join(HERE, "data"))
    ap.add_argument("--out", default=os.path.join(HERE, "Fig4.png"))
    args = ap.parse_args()
    plt.rcParams.update({"font.size": 18, "axes.linewidth": 1.5, "lines.linewidth": 2.5})
    sim = {k: pd.read_csv(os.path.join(args.data, f"fig4_{k}.csv")) for k in RUNS}

    fig, ax = plt.subplots(3, 2, figsize=(10, 18))
    for a, lab in zip(ax.flat[1:], "BCDEF"):     # A (the schematic) is labelled with it
        a.text(-0.25, 1.05, lab, transform=a.transAxes, fontsize=28, fontweight="bold")
        a.spines[["right", "top"]].set_visible(False)
    ax[0, 0].set_axis_off()                          # A: schematic

    # B: glutamate against release height
    a = ax[0, 1]
    df = pd.read_csv(os.path.join(EXP, "collated_errors_AMPAR.csv"))
    a.errorbar(df["y"], df["AMPAR"], yerr=[df["lerror"], df["uerror"]], color="r",
               label=r"Exp. $I_{AMPAR}$")
    heights = [0.01, 0.5, 1.0, 1.5, 2.0]
    g = np.array([glutamate_profile(h, 1.0) for h in heights])
    g = g / g[0]
    a.plot(heights, g, "b", label="Sim glutamate")
    a.set_xlabel(r"y ($\mu m$)")
    a.set_ylabel("Glutamate & AMPAR")
    legend(a, loc="lower left")
    rm, p = rmsd(df["y"], heights, df["AMPAR"], g), pearsonr(df["AMPAR"], g).pvalue
    stats(a, rm, p, (0.85, 0.75), x=0.5)
    print(f"B glutamate: RMSD {rm:.2f}, p {p:.2e}")

    # C: calcium after one release
    a = ax[1, 0]
    first = RUNS["Ca"]["first"]
    df = pd.read_csv(os.path.join(EXP, "Calcium_Helmchen.csv"))
    te, ye = np.asarray(df["time"]) * 1e-3, df["conc"] / df["conc"].max()   # ms -> s
    t = sim["Ca"]["time"] - first
    y = norm(sim["Ca"]["Ca"])
    a.plot(te, ye, color="r", label="Exp.")
    a.plot(t, y, "b", label="Sim.")
    a.set_xlabel("time (s)")
    a.set_ylabel("Calcium")
    legend(a)
    rm, p = rmsd(te, t, ye, y), pvalue(te, t, ye, y)
    stats(a, rm, p, (0.55, 0.45), x=0.45)
    print(f"C calcium: RMSD {rm:.2f}, p {p:.2e}")

    # D: the Camui-alpha signal at spine Ca, with translocation to the PSD,
    # 45 pulses at 0.5 Hz (hatched: the 90 s train)
    a = ax[1, 1]
    df = pd.read_csv(os.path.join(EXP, "collated_CaMKII_error.csv"))
    a.errorbar(df["time"], df["life"], yerr=[df["lerror"], df["uerror"]], color="r", label="Exp.")
    r = RUNS["CaMKII_spine"]
    t = sim["CaMKII_spine"]["time"] - r["first"]
    camui, signal = camui_signal(sim["CaMKII_spine"])     # without / with translocation
    y = norm(signal)
    a.plot(t, y, "b", label="Sim.")
    a.set_xlim(0, 100)
    a.add_patch(patches.Rectangle((0, 0), r["n_pulses"] / r["freq"], 0.1, lw=2, fill=None, hatch="///"))
    a.set_xlabel("time (s)")
    a.set_ylabel("Camui signal")
    legend(a, loc="upper right")
    rm, p = rmsd(df["time"], t, df["life"], y), pvalue(df["time"], t, df["life"], y)
    stats(a, rm, p, (0.42, 0.31), x=0.08)
    rm0, p0 = rmsd(df["time"], t, df["life"], norm(camui)), pvalue(df["time"], t, df["life"], norm(camui))
    print(f"D Camui signal (K_T {K_T}/s, K_R {K_R}/s): RMSD {rm:.2f}, p {p:.2e}"
          f" (without translocation: RMSD {rm0:.2f}, p {p0:.2e})")

    # E: Rac1-GTP in a spine and F: activated IRSp53 in the dendrite, 30 pulses
    # at 0.5 Hz (hatched: the 60 s train)
    r = RUNS["Rac_spine"]
    t = sim["Rac_spine"]["time"] - r["first"]
    df = pd.read_csv(os.path.join(EXP, "collated_Rac_error.csv"))
    a = ax[2, 0]
    a.errorbar(df["time"], df["life"], yerr=[df["lerror"] * df["life"], df["uerror"] * df["life"]],
               color="r", label="Exp.")
    y = norm(sim["Rac_spine"]["Rac_GTP"])
    a.plot(t, y, "b", label="Sim.")
    a.set_ylabel("Rac_GTP")
    rm, p = rmsd(df["time"], t, df["life"], y), pvalue(df["time"], t, df["life"], y)
    stats(a, rm, p, (0.3, 0.18), x=0.3)
    print(f"E Rac: RMSD {rm:.2f}, p {p:.2e}")
    a = ax[2, 1]
    act = "IRSp53_active" if "IRSp53_active" in sim["Rac"] else "cytosol"   # data before 20 Dec 2026
    a.plot(sim["Rac"]["time"] - RUNS["Rac"]["first"], norm(sim["Rac"][act]), "b", label="Sim.")
    a.set_ylabel("IRSp53_act")
    for a in ax[2]:
        a.set_xlim(0, 525)
        a.set_xlabel("time (s)")
        legend(a)
        a.add_patch(patches.Rectangle((0, 0), r["n_pulses"] / r["freq"], 0.1, lw=2, fill=None, hatch="///"))

    fig.tight_layout()
    fig.savefig(args.out, dpi=150)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
