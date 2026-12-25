#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Write the job list of the Fig 5 production screen (run it with run_screen.sh).

prod1 (panels B-I): Tiam kcat 20, 50 and 200 /s; a correlated zone (20-30 um,
P 0.7, jitter 100 ms) and a Poisson control (P 0); 20 seeds each: 120 runs of
900 s. Each run took 3.4-4.2 h on one core of the server, so the screen is one
wave on 128 cores.

Model settings (see fig5_model.py and the README): k-hat 80 kT and mu0 -6.0
kcal/mol (paramset.py, as Figs 1-3), nucleus edge energy 2 kT, IRSp53_dimer
2 uM, bursts of 4 pulses at 100 Hz from Poisson synapses at 1 Hz, 0.05
synapses per um.

suppS8 (Supp Fig 8 B-I): prod1 with bursts of 10 pulses at 40 Hz: 120 runs.
suppS8m (optional): suppS8 at 0.02 bursts/s per um, the same pulses per um as
prod1: 120 runs.

Writes runs/<name>/jobs.txt (one command per line, relative to this folder)
and runs/<name>/params.csv.

Usage: python3 make_screen.py [--name prod1] [--seeds 0 1] [--runtime 900]
"""
import argparse
import itertools
import os
import shlex
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

# A screen: a base grid of run_fig5.py options, blocks (each a grid over the
# base grid, with its own seeds/runtime/extra options if given), and fixed
# options.
PRESETS = {
    "prod1": dict(grid=dict(kcat=[20.0, 50.0, 200.0], dimer=[2e-3], mu0=[-6.0], khat=[80.0],
                            edge=[2.0], k71=[0.0], bfreq=[1.0], rate_um=[0.05],
                            gate_h=[2.0], krel=[0.01], khydro=[0.04], kb=[0.4], camkii=[1.0],
                            glu_tau=[0.01], burst_n=[4]),
                  runtime=900.0, seeds=list(range(20)), max_wall=8 * 3600.0,
                  extra=dict(checkpoint_dt=50.0),
                  blocks=[
                      dict(name="corr", grid=dict(corr_p=[0.7], jitter=[0.1])),
                      dict(name="pois", grid=dict(corr_p=[0.0])),
                  ]),
}
# Supp Fig 8 B-I: prod1 with bursts of 10 pulses at 40 Hz
PRESETS["suppS8"] = dict(PRESETS["prod1"], grid=dict(PRESETS["prod1"]["grid"], burst_n=[10],
                                                     burst_dt=[0.025]))
# Supp Fig 8 B-I, input-matched (optional): as suppS8 at 0.02 bursts/s per um,
# so 10 pulses x 0.02 = Fig 5's 4 x 0.05 pulses/s per um
PRESETS["suppS8m"] = dict(PRESETS["suppS8"], grid=dict(PRESETS["suppS8"]["grid"], rate_um=[0.02]))
FIXED = dict(chem_dx=0.2, dt=1e-3)
MAX_SPINES = 150                     # 3 per um: stop a run that fills the dendrite


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--name", default="prod1", choices=list(PRESETS))
    ap.add_argument("--seeds", type=int, nargs="+", help="default: the preset's")
    ap.add_argument("--runtime", type=float, help="default: the preset's")
    ap.add_argument("--python", default="python3")
    a = ap.parse_args()
    pre = PRESETS[a.name]
    GRID = pre["grid"]
    seeds = a.seeds or pre["seeds"]
    runtime = a.runtime or pre["runtime"]
    rel = os.path.join("runs", a.name)          # jobs run from this folder (run_screen.sh)
    out = os.path.join(HERE, rel)
    os.makedirs(out, exist_ok=True)
    rows, jobs = [], []
    blocks = pre.get("blocks") or [dict(name="", grid={})]
    for blk in blocks:
        bgrid = dict(GRID, **blk["grid"])
        bseeds = a.seeds or blk.get("seeds", seeds)
        bruntime = a.runtime or blk.get("runtime", runtime)
        bwall = blk.get("max_wall", pre["max_wall"])
        bextra = dict(pre.get("extra", {}), **blk.get("extra", {}))
        keys = list(bgrid)
        brows = []
        for vals in itertools.product(*bgrid.values()):
            p = dict(zip(keys, vals))
            for seed in bseeds:
                brows.append(dict(p, seed=seed, block=blk["name"], runtime=bruntime,
                                  **{kk: v for kk, v in bextra.items() if kk != "checkpoint_dt"}))
        rows += brows
        for r in pd.DataFrame(brows).itertuples():
            args = dict(pattern="main", seed=r.seed, kcat=r.kcat, runtime=bruntime,
                        chem_dx=FIXED["chem_dx"], dt=FIXED["dt"], edge=r.edge, dimer=r.dimer,
                        bfreq=r.bfreq, mu0=r.mu0, k71=r.k71, max_spines=MAX_SPINES,
                        max_wall=bwall, out=rel)
            for kk in bgrid:                  # any other option in the grid (kb, khat, ...)
                if kk not in args:
                    args[kk] = getattr(r, kk)
            args.update(bextra)               # fixed run_fig5 options of this preset/block
            cmd = [a.python, "run_fig5.py"]
            for kk, v in args.items():
                if v is True:                 # an on/off option
                    cmd += ["--" + kk.replace("_", "-")]
                elif v is not False:
                    cmd += ["--" + kk.replace("_", "-"), f"{v:g}" if isinstance(v, float) else str(v)]
            jobs.append(" ".join(shlex.quote(c) for c in cmd))
    pd.DataFrame(rows).to_csv(os.path.join(out, "params.csv"), index=False)
    with open(os.path.join(out, "jobs.txt"), "w") as f:
        f.write("\n".join(jobs) + "\n")
    print(f"{len(jobs)} jobs -> {out}/jobs.txt")


if __name__ == "__main__":
    main()
