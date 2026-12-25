#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Panel A pair screen: a preformed spine at site 1, then input at site 2.

Deterministic (no chance nucleation), at chem-dx 0.1 um, 150 s per run.
Protocol (times from the start of the run):
  0-20 s   uniform background (basal Tiam1 activation: Tiam_Rev_Reac Kb
           --basal-tiam) settles
  20 s     site 1: a 1000-dimer seed, taken from inactive IRSp53 + Rac_GDP;
           no input at site 1
  25 s     site 2: a train of bursts (8 bursts of 4 pulses at 100 Hz, at
           0.2-4 s intervals)
  30 s     site 2: 150 active IRSp53 infused over 0.4 um (from inactive
           IRSp53 + Rac_GDP), 5 s after its first burst; a 15-dimer nucleus
           there 0.05 s later
The two sites are --spacing apart, centred on the 50 um dendrite (site 1 on
the 0.1 um chemistry grid). The outcome (spine 1 only, spine 2 only, both,
merged, none) is read at 85 s (make_fig5.py --pair-t).

Presets (supplementary screens below pairA4):
  suppS5   Supp Fig 5: pairA4's grid with 3-7 bursts: 910 jobs
  suppS8A  Supp Fig 8 A: pairA4 with 3 bursts of 10 pulses at 40 Hz: 182 jobs
  suppS4   Supp Fig 4: site 2 alone, 8 bursts 1 s apart, Tiam 0.5-4 x Rac
           0.5-4 x IRSp53 1-4 uM: 48 jobs
  pairA4  Fig 5A: background Kb 0.005 /s (an unaided nucleus dies) on 14
          spacings x 13 intervals: 182 jobs, 45-57 min each on the server
          (two waves on 128 cores)

    python3 make_pairA_screen.py --name pairA4
    ./run_screen.sh pairA4
"""
import argparse, itertools, os, shlex
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PRESETS = {
    "pairA4": dict(
        basal=[0.005],
        spacing=[0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 3.0, 4.0],
        inputs={f"nb8_ibi{ibi:g}": dict(nb=8, freq=1.0 / ibi, glu_tau=0.01)
                for ibi in (0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0)},
        vary=[{"inf150": dict(infuse2=150)}, {"it5": dict(infuse_t=5.0)}],
        extra=dict(nb1=0, seed1_n=1000, seed_pool="inactive", seed_n=0, freq1=1.0,
                   infuse_w=0.4, nuc2_n=15)),
}
_A4 = PRESETS["pairA4"]
_IBI = (0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0)
# Supp Fig 5: the pairA4 grid with 3-7 bursts at site 2 (8 bursts is pairA4)
PRESETS["suppS5"] = dict(_A4, inputs={f"nb{nb}_ibi{ibi:g}": dict(nb=nb, freq=1.0 / ibi, glu_tau=0.01)
                                      for nb in range(3, 8) for ibi in _IBI})
# Supp Fig 8 A: pairA4 with bursts of 10 pulses at 40 Hz; 3 bursts (30 pulses,
# about Fig 5 A's 8 x 4 = 32), as the first submission's S8 A
PRESETS["suppS8A"] = dict(_A4, inputs={f"nb3_ibi{ibi:g}": dict(nb=3, freq=1.0 / ibi, glu_tau=0.01)
                                       for ibi in _IBI},
                          extra=dict(_A4["extra"], burst_n=10, burst_dt=0.025))
# Supp Fig 4: site 2 alone (no spine at site 1), 8 bursts 1 s apart, over
# total Tiam x Rac x IRSp53 (mM); read: peak size of the dome
PRESETS["suppS4"] = dict(
    basal=[0.005], spacing=[2.0],
    inputs={"nb8_ibi1": dict(nb=8, freq=1.0, glu_tau=0.01)},
    vary=_A4["vary"] + [{f"tiam{c:g}": dict(tiam=c * 1e-3) for c in (0.5, 1, 2, 4)},
                        {f"rac{c:g}": dict(rac=c * 1e-3) for c in (0.5, 1, 2, 4)},
                        {f"dim{c:g}": dict(dimer=c * 1e-3) for c in (1, 2, 4)}],
    extra=dict(_A4["extra"], single=True))
FIXED = dict(pattern="prepair", nb1=8, first1=15, seed1_t=20, gap=5, seed_n=50,
             no_stochastic=True, kcat=50, runtime=150, chem_dx=0.1, dt=0.001, edge=2,
             dimer=0.002, mu0=-6, khat=80, k71=0, max_spines=150, gate_h=2, krel=0.01,
             khydro=0.04, kb=0.4, camkii=1, burst_n=4, max_wall=4 * 3600)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--name", default="pairA4", choices=list(PRESETS))
    ap.add_argument("--python", default="python3")
    a = ap.parse_args()
    pre = PRESETS[a.name]
    rel = os.path.join("runs", a.name)
    os.makedirs(os.path.join(HERE, rel), exist_ok=True)
    rows, jobs = [], []
    vary = pre.get("vary", [])
    for bt, sp, (inp, p), *vs in itertools.product(pre["basal"], pre["spacing"],
                                                   pre["inputs"].items(), *[v.items() for v in vary]):
        if pre.get("skip") and pre["skip"](sp, inp):
            continue
        tag = f"pairA_bt{bt:g}_sp{sp:g}_{inp}_" + "".join(f"{k}_" for k, _ in vs)
        va = {kk: vv for _, d in vs for kk, vv in d.items()}
        args = dict(FIXED, **pre["extra"], **va, basal_tiam=bt, spacing=sp, nb=p["nb"], freq=p["freq"],
                    glu_tau=p["glu_tau"], tag=tag, out=rel)
        cmd = [a.python, "run_fig5.py"]
        for k, v in args.items():
            if v is True:
                cmd.append("--" + k.replace("_", "-"))
            else:
                cmd += ["--" + k.replace("_", "-"), f"{v:g}" if isinstance(v, float) else str(v)]
        jobs.append(" ".join(shlex.quote(c) for c in cmd))
        rows.append(dict(tag=tag, basal_tiam=bt, spacing=sp, input=inp, **{f'vary{i}': k for i, (k, _) in enumerate(vs)}, **p))
    pd.DataFrame(rows).to_csv(os.path.join(HERE, rel, "params.csv"), index=False)
    with open(os.path.join(HERE, rel, "jobs.txt"), "w") as f:
        f.write("\n".join(jobs) + "\n")
    print(f"{len(jobs)} jobs -> {rel}/jobs.txt")


if __name__ == "__main__":
    main()
