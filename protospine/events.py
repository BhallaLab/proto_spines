"""
Replicate the three kinds of proto-spine event in the paper.

    formation   : one seed, delay 0  (Fig 3 run_ph.sh; Fig 3 A-C, H)
    merger      : two seeds close together, the 2nd shortly after the 1st (Fig 2D;
                  Fig 3 merge panel: 1.4 uM, 0.8 um, 5 s)
    competition : two seeds, 2nd created 25 s after the 1st (Fig 3 D-G:
                  0.6/0.8/1.4 uM x spacings 0.6, 0.7, 0.8, 1.0, 2.0 um)

Settings follow source_codes_Fig3/tag.py with chemTurnOff=True:
    L = 20 um, dia = 1 um, voxel 20 nm, D_cyt = 0.4 um^2/s, Kb = 40/s,
    k_agg = -60, mu0 = -4.5 kcal/mol, threshold 0.4 uM, shape_dt = 0.2 s,
    seeds at t = 1 + n*delay s, centred with spacing `spacing`,
    runtime = delay + 60 s.

Examples
    python3 -m protospine.events formation --conc 1.4
    python3 -m protospine.events merger
    python3 -m protospine.events competition --conc 1.4 --spacing 0.6 1.0 2.0
    python3 -m protospine.events competition --backend moose --conc 1.4 --spacing 1.0
    python3 -m protospine.events formation --conc 1.4 --source 9.5 10.5 2.0
"""
from __future__ import annotations

import argparse
import time

import numpy as np

from .backends import MooseRD, NumpyRD
from .dendrite import ActivationSource, Dendrite, SpineSeed, Turnover
from .energy import EnergyParams

PRESETS = {
    "formation": dict(ns=1, delay=0.0, spacing=[0.55], conc=[0.6, 0.8, 1.2, 1.4]),
    "merger": dict(ns=2, delay=5.0, spacing=[0.8], conc=[1.4]),
    "competition": dict(ns=2, delay=25.0, spacing=[0.6, 0.7, 0.8, 1.0, 2.0], conc=[1.4]),
}


def tag_string(conc_uM, ns, delay, spacing):
    # identical to source_codes_Fig3/tag.py (cyt_conc in mM)
    return (f"CytConc_{round(conc_uM * 1e-3, 6)}_ns_{ns}_spine_create_delay_{float(delay)}"
            f"_spine_spacing_{spacing}")


def make_backend(kind, length, conc_mM, D_cyt, dt, inactive_mM=0.0):
    kw = dict(length=length, dia=1e-6, diffL=20e-9,
              D={"cytosol": D_cyt, "inactive": D_cyt},
              init_conc={"cytosol": conc_mM, "inactive": inactive_mM}, dt=dt)
    return MooseRD(**kw) if kind == "moose" else NumpyRD(**kw)


def run_one(event, conc_uM, spacing_um, ns=None, delay=None, length_um=20.0, D_um2=0.4,
            backend="numpy", dt=1e-3, runtime=None, rate_mode="legacy", sources=(),
            inactive_uM=0.0, turnover=None, k_agg=-60.0, mu0=-4.5, settle=1.0,
            outdir=None, verbose=False):
    pre = PRESETS[event]
    ns = pre["ns"] if ns is None else ns
    delay = pre["delay"] if delay is None else delay
    L = length_um * 1e-6
    sp = spacing_um * 1e-6
    start = (L - (ns - 1) * sp) / 2.0
    seeds = [SpineSeed(settle + n * delay, start + n * sp) for n in range(ns)]
    runtime = delay * (ns - 1) + 60.0 if runtime is None else runtime
    be = make_backend(backend, L, conc_uM * 1e-3, D_um2 * 1e-12, dt, inactive_uM * 1e-3)
    d = Dendrite(be, EnergyParams(k_agg=k_agg, mu0_kcal=mu0), seeds=seeds,
                 sources=sources, rate_mode=rate_mode, turnover=turnover, verbose=verbose)
    t0 = time.perf_counter()
    d.run(runtime)
    d.wallclock = time.perf_counter() - t0
    d.tag = tag_string(conc_uM, ns, delay, spacing_um)
    if outdir:
        d.save(d.tag, outdir)
    return d


def describe(d):
    t, n = d.n_spines_history()
    last = d.shape_log[-1] if d.shape_log else None
    s = f"{d.tag}: {d.wallclock:.1f}s wall, merges={d.n_merges}, final spines={n[-1] if len(n) else 0}"
    if last:
        for i in range(len(last["uid"])):
            s += (f"\n    x={last['location'][i]*1e6:6.2f}um N={last['phitot'][i]:7.0f} "
                  f"phi={last['phi'][i]:.2f} rm={1e9/last['hmean'][i]:6.0f}nm "
                  f"theta={last['theta'][i]:.3f} h={last['height'][i]*1e9:5.0f}nm")
    return s


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("event", choices=list(PRESETS))
    ap.add_argument("--conc", type=float, nargs="+", help="bulk active IRSp53, uM")
    ap.add_argument("--spacing", type=float, nargs="+", help="seed spacing, um")
    ap.add_argument("--delay", type=float, help="s between seeds")
    ap.add_argument("--ns", type=int, help="number of seeds")
    ap.add_argument("--runtime", type=float)
    ap.add_argument("--length", type=float, default=20.0, help="dendrite length, um")
    ap.add_argument("--D", type=float, default=0.4, help="cytosolic D, um^2/s")
    ap.add_argument("--dt", type=float, default=1e-3)
    ap.add_argument("--backend", choices=["numpy", "moose"], default="numpy")
    ap.add_argument("--rate-mode", choices=["legacy", "thermo"], default="legacy")
    ap.add_argument("--source", type=float, nargs=3, action="append", metavar=("X0_UM", "X1_UM", "RATE"),
                    help="regional activation inactive->active IRSp53 (repeatable)")
    ap.add_argument("--inactive", type=float, default=0.0, help="initial inactive IRSp53, uM")
    ap.add_argument("--k71", type=float, default=0.0, help="turnover 7.1 rate, 1/s")
    ap.add_argument("--k-hydro", type=float, default=0.0, help="turnover 7.2 GTP hydrolysis, 1/s")
    ap.add_argument("--k-release", type=float, default=0.0, help="turnover 7.2 release, 1/s")
    ap.add_argument("--outdir", default=None)
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args(argv)
    pre = PRESETS[a.event]
    srcs = [ActivationSource(x0 * 1e-6, x1 * 1e-6, r) for x0, x1, r in (a.source or [])]
    to = Turnover(k71=a.k71, k_hydro=a.k_hydro, k_release=a.k_release)
    for c in a.conc or pre["conc"]:
        for sp in a.spacing or pre["spacing"]:
            d = run_one(a.event, c, sp, ns=a.ns, delay=a.delay, length_um=a.length, D_um2=a.D,
                        backend=a.backend, dt=a.dt, runtime=a.runtime, rate_mode=a.rate_mode,
                        sources=srcs, inactive_uM=a.inactive, turnover=to, outdir=a.outdir,
                        verbose=a.verbose)
            print(describe(d), flush=True)


if __name__ == "__main__":
    main()
