#!/usr/bin/env python3
"""Compare energy vs. time across energy_*.csv files, legending by the value in the filename."""
import glob
import re
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.optimize import curve_fit
sns.set_context("talk")


# Categorical palette (validated for adjacent colorblind-safe contrast)
COLORS = [
    "#2a78d6",  # blue
    "#eb6834",  # orange
    "#1baf7a",  # aqua
    "#eda100",  # yellow
    "#e87ba4",  # magenta
    "#008300",  # green
    "#4a3aa7",  # violet
    "#e34948",  # red
]

FILENAME_RE = re.compile(r"energy_([0-9.]+)\.csv$")


def find_energy_files(pattern="energy_*.csv"):
    files = []
    for path in glob.glob(pattern):
        m = FILENAME_RE.search(path)
        if m:
            files.append((float(m.group(1)), path))
    files.sort(key=lambda x: x[0])
    return files


def exp_model(t, A, tau, C):
    """E(t) = C + A * exp(-t / tau), with t measured from the first sample."""
    return C + A * np.exp(-t / tau)


def fit_exponential(t, y):
    """Fit y(t) to an exponential relaxation; returns (params, t0) or (None, t0) on failure."""
    t = np.asarray(t, dtype=float)
    y = np.asarray(y, dtype=float)
    t0 = t[0]
    tr = t - t0
    p0 = (y[0] - y[-1], max(tr[-1], 1e-12) / 5.0, y[-1])
    try:
        popt, _ = curve_fit(exp_model, tr, y, p0=p0, maxfev=20000)
    except (RuntimeError, ValueError) as e:
        print(f"Exponential fit failed: {e}")
        return None, t0
    return popt, t0


def main():
    files = find_energy_files()
    if not files:
        sys.exit("No energy_*.csv files found in the current directory.")

    fig, ax = plt.subplots(figsize=(8, 5), dpi=150)
    ax.set_facecolor("white")
    fig.patch.set_facecolor("white")

    for i, (spacing, path) in enumerate(files):
        df = pd.read_csv(path)
        df[["energy", "energy1"]] /= 1000  # plot in units of 10^3 kBT
        color = COLORS[(2 * i) % len(COLORS)]
        color1 = COLORS[(2 * i + 1) % len(COLORS)]
        ax.plot(df["t"], df["energy"], color=color, linewidth=2, alpha=0.35, label="Total energy" if i == 0 else None)
        popt, t0 = fit_exponential(df["t"], df["energy"])
        if popt is not None:
            A, tau, C = popt
            print(f"{path}: total energy fit E(t) = {C:.4g} + {A:.4g}*exp(-(t-{t0:.4g})/{tau:.4g})  [10^3 kBT]")
            y_obs = df["energy"].to_numpy()
            y_fit = exp_model(df["t"].to_numpy() - t0, *popt)
            ss_res = np.sum((y_obs - y_fit) ** 2)
            ss_tot = np.sum((y_obs - y_obs.mean()) ** 2)
            r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
            print(f"{path}: exponential fit quality R^2 = {100 * r2:.2f}%")
            ax.plot(
                df["t"],
                exp_model(df["t"].to_numpy() - t0, *popt),
                color="black",
                linewidth=1.8,
                linestyle=":",
                label=f"Exp fit (\u03c4 = {tau:.3g} s)",
            )
        ax.plot(
            df["t"],
            df["energy1"],
            color=color1,
            linewidth=2,
            linestyle="--",
            alpha=0.35,
            label="Spine A energy" if i == 0 else None,
        )

        # Point just before blue (total) and orange (spine1) curves meet again
        diverged = ~np.isclose(df["energy"], df["energy1"])
        first_div = np.argmax(diverged)
        meet = np.where(~diverged[first_div:])[0]
        if diverged.any() and meet.size:
            before = first_div + meet[0] - 1
            t1, t2 = df["t"].iloc[before], df["t"].iloc[-1]
            # E1, E2 taken from the simulation trace
            e1, e2 = df["energy"].iloc[before], df["energy"].iloc[-1]
            delta = e2 - e1
            pct = delta / abs(e1) * 100
            for t_pt, e_pt, name, offset, ha in (
                (t1, e1, "E1", (-12, 6), "right"),
                (t2, e2, "E2", (0, 10), "center"),
            ):
                ax.plot(t_pt, e_pt, "o", color=color)
                ax.annotate(
                    name, (t_pt, e_pt), xytext=offset, textcoords="offset points",
                    ha=ha, va="bottom", color="black", fontsize="small",
                )
            ax.text(
                0.03, 0.05 + 0.08 * i,
                f"E2 − E1 = {delta:.2f} ({pct:.2f}%)",
                transform=ax.transAxes, color="black", fontsize="small",
            )
            print(
                f"{path}: E1(t={t1:.2f}) = {e1:.2f}, E2(t={t2:.2f}) = {e2:.2f}, "
                f"E2 - E1 = {delta:.2f} ({pct:.2f}% of |E1|)"
            )
            if popt is not None:
                e2_fit = exp_model(t2 - t0, *popt)
                fit_pct = (e2 - e2_fit) / abs(e2) * 100
                print(
                    f"{path}: E2 simulation = {e2:.2f}, E2 fit = {e2_fit:.2f}, "
                    f"difference = {fit_pct:.2f}% of simulation"
                )

    ax.set_xlabel("Time (s)", color="black")
    ax.set_ylabel(r"Energy ($10^3\ k_BT$)", color="black")
    ax.grid(False)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color("black")
        ax.spines[spine].set_linewidth(1.5)
    ax.tick_params(colors="black", direction="out", width=1.5)

    legend = ax.legend(frameon=False)
    legend.get_title().set_color("#0b0b0b")

    fig.tight_layout()
    out_path = "energy_comparison.png"
    fig.savefig(out_path, facecolor=fig.get_facecolor())
    print(f"Saved plot to {out_path}")


if __name__ == "__main__":
    main()
