#!/usr/bin/env python3
"""Panel A pair screen: a pre-existing spine at site 1, then input at site 2.

Deterministic (no chance nucleation), at chem-dx 0.1 um. Protocol (times from
the start of the run):
  0-15 s   uniform background (basal Tiam1 activation, Tiam_Rev_Reac Kb) settles
  15 s     site 1: 8 bursts at 1 Hz (pairA1: at site 2's rate); 50-dimer seed at 20 s
  25 s     site 2: a train of bursts; 50-dimer seed (pairA1: at 26.05 s;
           pairA2: 50 ms after its 2nd burst)
Scored at 85 s (60 s after site 2's input starts) and at the end (150 s).
Presets:
  pairA1  background x spacing x site 2 input (train length, rate, glutamate)
  pairA2  background x spacing x inter-burst interval of site 2 (8 bursts),
          the paper's panel A axes
  pairA3  no site 1 input: site 1 is a 1000-dimer seed at 20 s taken from
          inactive IRSp53 + Rac_GDP. Site 2: a burst train from 25 s (none, or
          2/4/8 bursts at 0.2-4 s intervals); an
          infusion of 100 or 150 active IRSp53 (from inactive + Rac_GDP) over
          0.4 um at site 2, 2 or 5 s after its first burst, then a 15-dimer
          nucleus there 0.05 s later. Background Kb 0.005 (an unaided nucleus
          dies) and 0.006. 896 jobs.
  pairA4  the panel A heatmap at double resolution: pairA3's 8-burst,
          Kb 0.005, infusion 150 at 5 s slice, on 14 spacings x 13 intervals,
          the whole grid (182 jobs; pairA3's 35 points are rerun with the
          others)

    python3 make_pairA_screen.py --name pairA2
    ./run_screen.sh pairA2
"""
import argparse, itertools, os, shlex
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PRESETS = {
    "pairA1": dict(
        basal=[0.005, 0.0075, 0.01, 0.015],      # Tiam_Rev_Reac Kb (1/s): ~0.03/0.04/0.05/0.07 uM
        spacing=[0.4, 0.6, 0.8, 1.0, 1.4, 2.0, 3.0, 5.0],   # um; sites stay on the 0.1 um grid
        inputs={                                 # site 2 input: bursts, Hz, glutamate clearance (s)
            "b8":   dict(nb=8,  freq=1.0, glu_tau=0.01),   # as the local tests
            "b24":  dict(nb=24, freq=1.0, glu_tau=0.01),   # 3x longer train
            "b16s": dict(nb=16, freq=0.5, glu_tau=0.01),   # same count over 32 s
            "glu5": dict(nb=8,  freq=1.0, glu_tau=0.05),   # 5x slower glutamate clearance (both sites)
        },
        extra=dict(seed2_t=26.05)),
    "pairA2": dict(
        basal=[0.0075, 0.01],
        spacing=[0.2, 0.4, 0.6, 0.8, 1.0, 1.4, 2.0, 4.0],  # multiples of 0.2: sites on the 0.1 um grid
        inputs={f"ibi{ibi:g}": dict(nb=8, freq=1.0 / ibi, glu_tau=0.01)
                for ibi in (0.2, 0.25, 0.33, 0.5, 0.75, 1.0, 2.0, 4.0)},   # s
        extra=dict(seed_site2=2, freq1=1.0)),    # site 1 stays at 1 Hz; seed 50 ms after site 2's 2nd burst
    "pairA3": dict(
        basal=[0.005, 0.006],
        spacing=[0.4, 0.6, 0.8, 1.0, 1.4, 2.0, 4.0],
        inputs=dict({"nb0": dict(nb=0, freq=1.0, glu_tau=0.01)},
                    **{f"nb{nb}_ibi{ibi:g}": dict(nb=nb, freq=1.0 / ibi, glu_tau=0.01)
                       for nb in (2, 4, 8) for ibi in (0.2, 0.5, 1.0, 2.0, 4.0)}),
        vary=[{f"inf{n}": dict(infuse2=n) for n in (100, 150)},
              {f"it{t:g}": dict(infuse_t=t) for t in (2.0, 5.0)}],    # s after site 2's first burst
        extra=dict(nb1=0, seed1_n=1000, seed_pool="inactive", seed_n=0, freq1=1.0,
                   infuse_w=0.4, nuc2_n=15)),
    "pairA4": dict(
        basal=[0.005],
        spacing=[0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 3.0, 4.0],
        inputs={f"nb8_ibi{ibi:g}": dict(nb=8, freq=1.0 / ibi, glu_tau=0.01)
                for ibi in (0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0)},
        vary=[{"inf150": dict(infuse2=150)}, {"it5": dict(infuse_t=5.0)}],
        extra=dict(nb1=0, seed1_n=1000, seed_pool="inactive", seed_n=0, freq1=1.0,
                   infuse_w=0.4, nuc2_n=15)),
}
FIXED = dict(pattern="prepair", nb1=8, first1=15, seed1_t=20, gap=5, seed_n=50,
             no_stochastic=True, kcat=50, runtime=150, chem_dx=0.1, dt=0.001, edge=2,
             dimer=0.002, mu0=-6, khat=80, k71=0, max_spines=150, gate_h=2, krel=0.01,
             khydro=0.04, kb=0.4, camkii=1, burst_n=4, max_wall=4 * 3600)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--name", default="pairA2", choices=list(PRESETS))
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
