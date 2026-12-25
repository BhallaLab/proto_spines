#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Merge the heartbeat logs of a set of runs into one file, one line per run
every EVERY simulated seconds, until every run has finished.

Usage: python3 consolidate_logs.py runs/prod1 [--every 5] [--out screen.log]
"""
import argparse
import glob
import os
import re
import time

ap = argparse.ArgumentParser()
ap.add_argument("dir")
ap.add_argument("--every", type=float, default=5.0)
ap.add_argument("--out", default="consolidated.log")
ap.add_argument("--poll", type=float, default=10.0, help="wall seconds between checks")
ap.add_argument("--expect", type=int, default=0, help="number of runs; wait until this many logs exist")
ap.add_argument("--idle-exit", type=float, default=7200.0,
                help="give up when no log has grown for this many wall seconds (a killed run)")
a = ap.parse_args()
out = os.path.join(a.dir, a.out)
pos, done = {}, set()
last_growth = time.time()


def label(f):
    s = os.path.basename(f)
    s = re.sub(r"^main_", "", s)
    return re.sub(r"_dx[\d.]+_dt[\de.-]+_\.log$", "", s)


with open(out, "a", buffering=1) as o:
    print(f"# {time.strftime('%Y-%m-%d %H:%M:%S')} consolidating {a.dir}, every {a.every:g} s simulated", file=o)
    while True:
        logs = sorted(glob.glob(os.path.join(a.dir, "*.log")))
        logs = [f for f in logs if os.path.basename(f) != a.out]
        for f in logs:
            with open(f) as fh:
                fh.seek(pos.get(f, 0))
                while True:
                    line = fh.readline()
                    if not line.endswith("\n"):
                        break
                    pos[f] = fh.tell()
                    last_growth = time.time()
                    if line.startswith("t "):
                        t = float(line.split()[1])
                        if abs(t / a.every - round(t / a.every)) < 1e-6:
                            print(f"{label(f):28s} {line.rstrip()}", file=o)
                    elif line.startswith("# stopped"):
                        print(f"{label(f):28s} {line.rstrip()}", file=o)
                    elif line.startswith("# failed"):
                        print(f"{label(f):28s} # failed (see {os.path.basename(f)})", file=o)
                        done.add(f)
                    elif line.startswith("# done"):
                        print(f"{label(f):28s} {line.rstrip()}", file=o)
                        done.add(f)
        if logs and len(done) == len(logs) and len(logs) >= a.expect:
            print(f"# {time.strftime('%Y-%m-%d %H:%M:%S')} all {len(logs)} runs done", file=o)
            break
        if time.time() - last_growth > a.idle_exit:
            print(f"# {time.strftime('%Y-%m-%d %H:%M:%S')} no progress for {a.idle_exit:g} s; "
                  f"{len(done)} of {len(logs)} runs done; unfinished: "
                  + ", ".join(label(f) for f in logs if f not in done), file=o)
            break
        time.sleep(a.poll)
