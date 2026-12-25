# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Copy what Fig 5 and supplementary movies 2-4 read from the full run folders
(runs/prod1, runs/pairA4, from the server) into the small data folders stored
in the repository:

  Fig5/data/prod1/     summary.csv, runs.csv, domes.csv.gz, dome_area.csv.gz;
                       traj.csv.gz cut to the runs drawn as kymographs (D-F);
                       the _pulses.csv of the correlated runs at --kcat-ref
                       (panel C) and of the kymograph runs
  Fig5/data/pairA4/    params.csv and pair_lifetimes.csv (one row per run:
                       when each spine ended and how; panel A)
  Movies/data/pairA4/  the four runs of movies 2 and 3 (dome shape tables,
                       pulses, Ca and free active IRSp53 every 0.5 s)
  Movies/data/prod1/   the run of movie 4: traj rows, pulses, and Ca and free
                       active IRSp53 every 0.5 s (float32) as <run>_fields.npz

Usage:  python3 store_fig5_data.py [--prod runs/prod1] [--pair runs/pairA4]
"""
import argparse
import glob
import os
import shutil

import numpy as np
import pandas as pd

import make_fig5 as F

HERE = os.path.dirname(os.path.abspath(__file__))
MOVIES = os.path.join(os.path.dirname(HERE), "Movies")
KYMO_SEED, KCATS, KCAT_REF, EDGE = 5, (20.0, 50.0, 200.0), 50.0, 2.0
MOVIE4 = dict(kcat=50.0, seed=5)                       # make_movie4.py defaults
MOVIE23 = [(0.4, 0.2), (0.4, 1), (0.6, 1), (2, 0.2)]   # make_movie23.py RUNS
PAIR_FILES = ("height", "rp", "theta", "gdpfrac", "locations", "uid", "phitot", "shapeTimes",
              "pulses", "events")


def copy(src, dst_dir, name=None):
    os.makedirs(dst_dir, exist_ok=True)
    shutil.copy2(src, os.path.join(dst_dir, name or os.path.basename(src)))


def traj_rows(folder, run_ids):
    return pd.concat(c[c.run_id.isin(run_ids)] for c in pd.read_csv(
        os.path.join(folder, "traj.csv.gz"), chunksize=2_000_000))


def store_prod(src):
    dst = os.path.join(HERE, "data", "prod1")
    F.dome_area(src)                                   # make sure the area cache exists
    for f in ("summary.csv", "runs.csv", "domes.csv.gz", "dome_area.csv.gz"):
        copy(os.path.join(src, f), dst)
    s, _ = F.load(src)
    s = s[np.isclose(s.edge, EDGE)]
    corr = s[s["corr-p"] > 0]
    kymo = corr[corr.kcat.isin(KCATS) & (corr.seed == KYMO_SEED)]
    ref = corr[np.isclose(corr.kcat, KCAT_REF)]
    traj_rows(src, set(kymo.run_id)).to_csv(os.path.join(dst, "traj.csv.gz"), index=False)
    for k in set(kymo.key) | set(ref.key):
        copy(os.path.join(src, k + "_pulses.csv"), dst)
    # movie 4
    mdst = os.path.join(MOVIES, "data", "prod1")
    m = corr[np.isclose(corr.kcat, MOVIE4["kcat"]) & (corr.seed == MOVIE4["seed"])].iloc[0]
    copy(os.path.join(src, "runs.csv"), mdst)
    traj_rows(src, {m.run_id}).to_csv(os.path.join(mdst, "traj.csv.gz"), index=False)
    copy(os.path.join(src, m.key + "_pulses.csv"), mdst)
    z = np.load(os.path.join(src, m.key + "_fields.npz"))
    keep = {k: (z[k].astype(np.float32) if k in ("cytosol", "Ca") else z[k])
            for k in ("t", "x", "cytosol", "Ca")}
    np.savez_compressed(os.path.join(mdst, m.key + "_fields.npz"), **keep)
    print(f"prod1 -> {dst}: {len(kymo)} kymograph runs, {len(ref)} panel C runs; movie 4 -> {mdst}")


def store_pair(src):
    dst = os.path.join(HERE, "data", "pairA4")
    copy(os.path.join(src, "params.csv"), dst)
    L = F.pair_lifetimes_one(src)
    L[["tag", "born2", "t_end", "end0", "why0", "end1", "why1"]].to_csv(
        os.path.join(dst, "pair_lifetimes.csv"), index=False)
    mdst = os.path.join(MOVIES, "data", "pairA4")
    copy(os.path.join(dst, "params.csv"), mdst)
    copy(os.path.join(dst, "pair_lifetimes.csv"), mdst)
    for sp, ibi in MOVIE23:
        tag = f"pairA_bt0.005_sp{sp:g}_nb8_ibi{ibi:g}_inf150_it5_"
        for k in PAIR_FILES:
            copy(os.path.join(src, tag + k + ".csv"), mdst)
        copy(os.path.join(src, "slim", tag + "slim.npz"), os.path.join(mdst, "slim"))
    print(f"pairA4 -> {dst}: {len(L)} runs; movies 2, 3 -> {mdst}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prod", default=os.path.join(HERE, "runs", "prod1"))
    ap.add_argument("--pair", default=os.path.join(HERE, "runs", "pairA4"))
    a = ap.parse_args()
    store_prod(a.prod)
    store_pair(a.pair)
    for d in glob.glob(os.path.join(HERE, "data", "*")) + glob.glob(os.path.join(MOVIES, "data", "*")):
        n = sum(os.path.getsize(f) for f in glob.glob(os.path.join(d, "**", "*"), recursive=True))
        print(f"  {os.path.relpath(d, os.path.dirname(HERE))}: {n / 1e6:.1f} MB")
