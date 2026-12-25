#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Score panel A pair runs: domes near site 1 and site 2 at given times.

    python3 summarise_pairA.py runs/pairA1 [--times 85 150]

Writes <dir>/pairA_summary.csv: per run and time, N and height of the dome at
each site (nearest dome within half the spacing, at most 0.5 um), the number of
other domes, and the outcome: both, site1, site2, merged (one dome between the
sites and none at them, or one dome left after one
absorbed the other), none.
"""
import fig5_model as M
import argparse, glob, os, re
import numpy as np, pandas as pd


def frame(b, t):
    T = pd.read_csv(b + "shapeTimes.csv", index_col=0).iloc[:, 0].to_numpy()
    i = int(np.argmin(abs(T - t)))
    rd = lambda s: pd.read_csv(b + s, index_col=0).iloc[i].dropna().to_numpy()
    return T[i], rd("locations.csv") * 1e6, rd("phitot.csv"), rd("height.csv") * 1e9


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument("--times", type=float, nargs="+", default=[85.0, 150.0])
    a = ap.parse_args()
    rows = []
    for log in sorted(glob.glob(os.path.join(a.dir, "*_.log"))):
        b = log[:-4]
        txt = open(log).read()
        tag = os.path.basename(b)
        m = re.search(r"--spacing (\S+)", txt); sp = float(m.group(1))
        s1 = (M.LENGTH * 1e6 - sp) / 2          # prepair_pattern's sites (site 1 may get no pulses)
        s2 = s1 + sp
        tol = min(0.5, sp / 2)
        for t in a.times:
            try:
                tt, x, n, h = frame(b, t)
            except Exception as e:
                rows.append(dict(tag=tag, t=t, outcome=f"error {e}")); continue
            if t - tt > 1.0:                   # tables end early (run packed before it finished)
                lt = [(float(m.group(1)), int(m.group(2))) for m in
                      re.finditer(r"^t\s+([\d.]+) s .*?spines\s+(\d+)", txt, re.M)]
                lt = [v for v in lt if v[0] <= t + 1e-6]
                if lt and lt[-1][1] == 0 and lt[-1][0] > tt:
                    rows.append(dict(tag=tag, t=lt[-1][0], spacing=sp, site1=s1, site2=s2, outcome="none",
                                     n_domes=0, n_other=0, done="# done" in txt))
                    continue
            def at(s):
                if not len(x): return None
                j = int(np.argmin(abs(x - s)))
                return j if abs(x[j] - s) <= tol + 1e-9 else None
            j1, j2 = at(s1), at(s2)
            if j1 is not None and j1 == j2:
                j2 = None if abs(x[j1] - s1) <= abs(x[j1] - s2) else j2
                j1 = None if j2 is not None else j1
            used = {j for j in (j1, j2) if j is not None}
            mid = [j for j in range(len(x)) if j not in used and s1 < x[j] < s2]
            ev = pd.read_csv(b + "events.csv")
            absorbed = bool(((ev.event == "drop") & (ev.get("reason") == "absorbed") & (ev.time <= tt)).any()) \
                if "reason" in ev else False
            if j1 is not None and j2 is not None: out = "both"
            elif absorbed and len(x) - len(mid) <= 1 and (j1 is not None or j2 is not None or mid):
                out = "merged"                 # one dome took up the other (drop 'absorbed')
            elif j1 is not None: out = "site1"
            elif j2 is not None: out = "site2"
            elif mid: out = "merged"
            else: out = "none"
            g = lambda arr, j: float(arr[j]) if j is not None else np.nan
            rows.append(dict(tag=tag, t=round(tt, 2), spacing=sp, site1=s1, site2=s2, outcome=out,
                             N1=g(n, j1), h1=g(h, j1), N2=g(n, j2), h2=g(h, j2),
                             n_domes=len(x), n_other=len(x) - len(used),
                             done="# done" in txt))
    df = pd.DataFrame(rows)
    p = os.path.join(a.dir, "params.csv")
    if os.path.exists(p):
        df = pd.read_csv(p).merge(df, on="tag", how="right")
    df.to_csv(os.path.join(a.dir, "pairA_summary.csv"), index=False)
    with pd.option_context("display.width", 200, "display.max_rows", 500):
        print(df.round(1).to_string(index=False))


if __name__ == "__main__":
    main()
