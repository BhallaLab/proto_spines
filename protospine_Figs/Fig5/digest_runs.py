#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Boil a screen's per-run shape tables down to one row per dome.

The driver writes, per run, one row per shape update (every 0.2 s) and one
column per dome for uid, location, phitot and gdpfrac: ~3000 x 50 floats each,
hundreds of MB for a screen. This reads them where they are and writes, in the
screen folder, domes.csv.gz: the life cycle of every dome, one row each:

  run, uid, zone          zone of the dome's mean position (see below)
  birth                   time first seen (s), x_birth (um), N_birth (dimers)
  t_peak, N_max           when it was largest, and its size then
  t_f50                   when its GDP fraction first reached 0.5 (ageing
                          under way; empty if never)
  merged_in               mergers in which it absorbed another dome
  last, life, alive       time last seen, last - birth, alive at the end
  end                     how it ended: aged, subcritical, floor, merge,
                          absorbed, dropped, renamed, preload_undone, alive,
                          or unlogged
  N_last, f_last          size and GDP fraction when last seen
  core, rim               GTP core and GDP rim (dimers) when it died of age
  x_mean, x_last          mean and last position (um)
  x_min, x_max            range of positions over its life
  n_shift, shifts         moves of its centroid (positions are on the 0.2 um
                          voxel grid): how many, and each as t:dx (s, um),
                          tagged :m if it absorbed a dome by merger at that
                          update, :a if a nucleus within ABSORB_DX was absorbed
                          into it then, separated by ';'

With --traj-dt DT (default 1 s; 0 for none) it also writes traj.csv.gz, the
course of every dome sampled every DT s: run_id, uid, t (s), x (um), N (dimers),
theta (rad), r_base (um, the dome's base radius r_m sin theta, r_m = 1/H),
height (um), f (GDP fraction); and runs.csv, run_id -> run.

Density in any zone at any time follows from birth, last and x_mean. With
--ts it also writes zone_ts.csv.gz: per run, every 1 s, the number of domes
and bound dimers in each zone and the mean GDP fraction.

Zones as summarise_screen.py (uniform_pattern runs: corr 20-30, bg 5-20 and
30-45, ends; main_pattern runs: corr 25-35, bg 10-25 and 35-41, ends).

Usage: python3 digest_runs.py runs/prod1 [--traj-dt 1] [--ts]
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import summarise_screen as S                               # noqa: E402

TS_DT = 1.0             # s, zone time series step (--ts)
ABSORB_DX = 1.0         # um, an absorbed nucleus this close is credited to a dome's shift
SAME_T = 0.15           # s, events this close in time are at the same shape update
COLS = ["run", "uid", "zone", "birth", "x_birth", "N_birth", "t_peak", "N_max", "t_f50",
        "merged_in", "last", "life", "alive", "end", "N_last", "f_last", "core", "rim",
        "x_mean", "x_last", "x_min", "x_max", "n_shift", "shifts"]


def _read(base, name):
    try:
        return pd.read_csv(base + name + ".csv", index_col=0)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return None


def digest(log, want_ts=False, traj_dt=1.0, run_id=0):
    base = log[:-4]
    run = os.path.basename(base).rstrip("_")
    lines = open(log).read().splitlines()
    p = S.parse_cmd(lines[0]) if lines else {}
    zones = S.ZONES_UNI if p.get("rate-um", 0) > 0 else S.ZONES_MAIN

    def zone(x):
        for k, v in zones.items():
            if any(a <= x < b for a, b in v):
                return k
        return "ends"
    ts, uid, loc, N, f = (_read(base, n) for n in ("shapeTimes", "uid", "locations", "phitot",
                                                   "gdpfrac"))
    if ts is None or uid is None or uid.shape[1] == 0 or len(ts) == 0:
        return [], [], []
    th, H, Ht = (_read(base, n) for n in ("theta", "hmean", "height"))
    t = ts.iloc[:, 0].values
    U, X = uid.values.astype(float), loc.values * 1e6
    Nv = N.values if N is not None and N.shape == uid.shape else np.full(U.shape, np.nan)
    F = f.values if f is not None and f.shape == uid.shape else np.full(U.shape, np.nan)

    def same(df):
        return df.values if df is not None and df.shape == uid.shape else np.full(U.shape, np.nan)
    TH, HM, HT = same(th), same(H), same(Ht)
    traj, next_tr = [], 0.0
    # how each dome ended, and the mergers it absorbed, from the events
    end, core, merged_in = {}, {}, {}
    merge_t, absorb_tx = {}, []          # into-uid -> merge times; (time, x um) of absorptions
    try:
        ev = pd.read_csv(base + "events.csv")
        for _, r in ev[ev.event.isin(["dissolution", "drop"])].iterrows():
            end[int(r.uid)] = r.reason
            if r.reason == "absorbed":
                absorb_tx.append((r.time, r.location * 1e6))
            if r.reason == "aged" and "core" in ev:
                core[int(r.uid)] = (r.core, r.rim)
        mg = ev[ev.event == "merge"]
        for u in mg.uid.dropna().astype(int):
            end[u] = "merge"
        for _, r in mg.dropna(subset=["into"]).iterrows():
            u = int(r.into)
            merged_in[u] = merged_in.get(u, 0) + 1
            merge_t.setdefault(u, []).append(r.time)
    except (FileNotFoundError, pd.errors.EmptyDataError, AttributeError, KeyError):
        pass
    domes, ts_rows = {}, []
    next_ts = 0.0
    for i, ti in enumerate(t):
        ok = ~np.isnan(U[i])
        zc = {k: [0, 0.0] for k in zones}
        fs = []
        for u, x, n, ff in zip(U[i][ok].astype(int), X[i][ok], Nv[i][ok], F[i][ok]):
            d = domes.get(u)
            if d is None:
                d = domes[u] = dict(run=run, uid=u, birth=ti, x_birth=x, N_birth=n, xs=0.0, k=0,
                                    N_max=np.nan, t_peak=ti, t_f50=np.nan, x_min=x, x_max=x,
                                    shifts=[])
            elif abs(x - d["x_last"]) > 1e-3:              # the centroid moved
                dx = x - d["x_last"]
                tag = ""
                if any(abs(tm - ti) < SAME_T for tm in merge_t.get(u, ())):
                    tag = ":m"
                elif any(abs(ta - ti) < SAME_T and abs(xa - x) < ABSORB_DX for ta, xa in absorb_tx):
                    tag = ":a"
                d["shifts"].append(f"{ti:.2f}:{dx:+.2f}{tag}")
                d["x_min"], d["x_max"] = min(d["x_min"], x), max(d["x_max"], x)
            d["last"], d["x_last"], d["N_last"], d["f_last"] = ti, x, n, ff
            d["xs"] += x
            d["k"] += 1
            if not n <= d["N_max"]:                      # also when N_max is still NaN
                d["N_max"], d["t_peak"] = n, ti
            if np.isnan(d["t_f50"]) and ff >= 0.5:
                d["t_f50"] = ti
            if want_ts:
                zc[zone(x)][0] += 1
                zc[zone(x)][1] += 0.0 if np.isnan(n) else n
                fs.append(ff)
        if traj_dt > 0 and ti >= next_tr - 1e-9:
            for j in np.flatnonzero(ok):
                h = HM[i, j]
                traj.append((run_id, int(U[i, j]), round(ti, 2), round(X[i, j], 3), round(Nv[i, j]),
                             round(TH[i, j], 4), round(np.sin(TH[i, j]) / h * 1e6, 4) if h > 0 else np.nan,
                             round(HT[i, j] * 1e6, 4), round(F[i, j], 3)))
            next_tr = (np.floor(ti / traj_dt + 1e-9) + 1) * traj_dt
        if want_ts and ti >= next_ts - 1e-9:
            row = dict(run=run, t=round(ti, 2),
                       f_mean=round(float(np.nanmean(fs)), 3) if np.isfinite(fs).any() else np.nan)
            for k, (c, n) in zc.items():
                row["n_" + k], row["N_" + k] = c, round(n)
            ts_rows.append(row)
            next_ts = (np.floor(ti / TS_DT + 1e-9) + 1) * TS_DT
    t_end = t[-1]
    out = []
    for u, d in domes.items():
        alive = d["last"] >= t_end - 1e-9
        xm = d.pop("xs") / d.pop("k")
        c, r = core.get(u, (np.nan, np.nan))
        sh = d.pop("shifts")
        out.append(dict(d, alive=alive, x_mean=xm, zone=zone(xm), life=d["last"] - d["birth"],
                        n_shift=len(sh), shifts=";".join(sh),
                        end="alive" if alive else end.get(u, "unlogged"),
                        merged_in=merged_in.get(u, 0), core=c, rim=r))
    return out, ts_rows, traj


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("folder")
    ap.add_argument("--ts", action="store_true", help="also write zone_ts.csv.gz")
    ap.add_argument("--traj-dt", type=float, default=1.0,
                    help="sample every dome's course every this many s into traj.csv.gz (0: none)")
    a = ap.parse_args()
    logs = sorted(f for f in glob.glob(os.path.join(a.folder, "*.log"))
                  if os.path.basename(f) != "consolidated.log")
    domes, tsr, traj = [], [], []
    runs = []
    for k, log in enumerate(logs):
        try:
            d, z, tr = digest(log, a.ts, a.traj_dt, run_id=k)
            runs.append(dict(run_id=k, run=os.path.basename(log[:-4]).rstrip("_")))
            traj += tr
        except Exception as e:                       # one unreadable run must not stop the rest
            print(f"skipped {os.path.basename(log)}: {type(e).__name__}: {e}")
            continue
        domes += d
        tsr += z
        if (k + 1) % 20 == 0:
            print(f"{k + 1}/{len(logs)} runs", flush=True)
    if not domes:
        print("no domes")
        return
    dd = pd.DataFrame(domes)[COLS].round({"birth": 2, "t_peak": 2, "t_f50": 2, "last": 2,
                                          "life": 2, "x_birth": 3, "x_mean": 3, "x_last": 3,
                                          "x_min": 3, "x_max": 3,
                                          "N_birth": 0, "N_max": 0, "N_last": 0, "f_last": 3,
                                          "core": 0, "rim": 0})
    dd.to_csv(os.path.join(a.folder, "domes.csv.gz"), index=False)
    msg = f"{len(logs)} runs: {len(dd)} domes -> domes.csv.gz"
    if a.traj_dt > 0:
        pd.DataFrame(runs).to_csv(os.path.join(a.folder, "runs.csv"), index=False)
        pd.DataFrame(traj, columns=["run_id", "uid", "t", "x", "N", "theta", "r_base", "height", "f"]) \
            .to_csv(os.path.join(a.folder, "traj.csv.gz"), index=False)
        msg += f", {len(traj)} rows -> traj.csv.gz"
    if a.ts:
        pd.DataFrame(tsr).to_csv(os.path.join(a.folder, "zone_ts.csv.gz"), index=False)
        msg += f", {len(tsr)} rows -> zone_ts.csv.gz"
    print(msg)


if __name__ == "__main__":
    main()
