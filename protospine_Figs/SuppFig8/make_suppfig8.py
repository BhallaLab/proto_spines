#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Supp Fig 8: Fig 5 with bursts of 10 pulses at 40 Hz in place of 4 at 100 Hz.

Panel A: the pair protocol of Fig 5 A with 3 bursts at site 2 (30 pulses, about
Fig 5 A's 8 x 4 = 32), screen suppS8A.
Panels B-I: the production screen prod1 rerun with 40 Hz bursts, screen
suppS8 (Tiam kcat 20, 50, 200 /s; correlated zone or Poisson input; 20 seeds;
900 s). Everything else as Fig 5; the figure is drawn by ../Fig5/make_fig5.py.

    python3 make_suppfig8.py                       # from data/ (stored)
    python3 make_suppfig8.py --runs ../Fig5/runs   # remake data/ from runs/suppS8, runs/suppS8A
"""
import argparse, os, shutil, subprocess, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FIG5 = os.path.join(HERE, "..", "Fig5")
sys.path.insert(0, FIG5)
import make_fig5 as F                                    # noqa: E402

PROD, PAIR = os.path.join(HERE, "data", "suppS8"), os.path.join(HERE, "data", "suppS8A")
KYMO_SEED, KCATS, KCAT_REF, EDGE = 5, (20.0, 50.0, 200.0), 50.0, 2.0   # as Fig 5


def copy(src, dst):
    os.makedirs(dst, exist_ok=True)
    shutil.copy2(src, dst)


def store(runs):
    """As ../Fig5/store_fig5_data.py: the tables make_fig5.py reads, traj cut
    to the kymograph runs, pulses of the panel C and kymograph runs."""
    src = os.path.join(runs, "suppS8")
    F.dome_area(src)
    for f in ("summary.csv", "runs.csv", "domes.csv.gz", "dome_area.csv.gz"):
        copy(os.path.join(src, f), PROD)
    s, _ = F.load(src)
    s = s[np.isclose(s.edge, EDGE)]
    corr = s[s["corr-p"] > 0]
    kymo = corr[corr.kcat.isin(KCATS) & (corr.seed == KYMO_SEED)]
    ref = corr[np.isclose(corr.kcat, KCAT_REF)]
    pd.concat(c[c.run_id.isin(set(kymo.run_id))] for c in pd.read_csv(
        os.path.join(src, "traj.csv.gz"), chunksize=2_000_000)).to_csv(
        os.path.join(PROD, "traj.csv.gz"), index=False)
    for k in set(kymo.key) | set(ref.key):
        copy(os.path.join(src, k + "_pulses.csv"), PROD)
    src = os.path.join(runs, "suppS8A")
    copy(os.path.join(src, "params.csv"), PAIR)
    L = F.pair_lifetimes_one(src)
    L[["tag", "born2", "t_end", "end0", "why0", "end1", "why1"]].to_csv(
        os.path.join(PAIR, "pair_lifetimes.csv"), index=False, float_format="%.6g")
    print(f"{PROD}: {len(kymo)} kymograph runs, {len(ref)} panel C runs; {PAIR}: {len(L)} runs")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs", help="folder holding suppS8 and suppS8A: remake data/ from it")
    ap.add_argument("--out", default=os.path.join(HERE, "SuppFig8.png"))
    a = ap.parse_args()
    if a.runs:
        store(a.runs)
    subprocess.run([sys.executable, os.path.join(FIG5, "make_fig5.py"), PROD, "--pair", PAIR, "--pair-nb", "3",
                    "--out", a.out], check=True, cwd=FIG5)


if __name__ == "__main__":
    main()
