# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""
Proto-spine events with the second-order (per-dimer) model, using the event
settings and parameter values of either version of the paper.  Concentrations
(--conc) are of active IRSp53 dimers.

--paper v2 (default; revised version, main @ d590f4f, Fig3/README.md)
    k_hat = 120 kT, k_agg = -100, threshold 0.1 uM
    formation   : N=1, 0.4/0.6/0.8 uM, delay 0                      (Fig 3 H)
    merger      : N=2, 0.8 uM, spacing 0.5 um, delay 5 s            (Fig 3 G)
    competition : N=2, 0.4 uM, spacing 0.3/0.5/1.0 um, delay 25 s   (Fig 3 D-F)
    spine_count : N=4, 0.1-0.7 uM x spacing 0.2-1.0 um, delay 2 s, 180 s  (Fig 3 A)
    grids       : fig3_1min = Fig3/1_minute/run_paper_grid.sh  (163 runs, panels D-I)
                  fig3_3min = Fig3/3_minutes/run_paper_grid.sh (63 runs, panel A)

--paper v1 (tag v1-submission, old_model/first_submission/source_codes_Fig3)
    k_hat = 40 kT, k_agg = -60, threshold 0.4 uM
    formation   : N=1, 0.6/0.8/1.2/1.4 uM, delay 0
    merger      : N=2, 1.4 uM, spacing 0.8 um, delay 5 s            (Fig 2D / Fig 3 merge)
    competition : N=2, 1.4 uM, spacing 0.6-2.0 um, delay 25 s       (Fig 3 D-G)

Common settings (Fig3 tag.py, chemTurnOff=True): L = 20 um, dia = 1 um, voxel
20 nm, D_cyt = 0.4 um^2/s, Kb = 40/s, mu0 = -4.5 kcal/mol, shape_dt = 0.2 s,
seeds at t = 1 + n*delay s, centred with spacing `spacing`,
runtime = delay + 60 s (delay + 180 s for spine_count / fig3_3min).

Examples
    python3 -m <pkg>.events formation
    python3 -m <pkg>.events merger --paper v1
    python3 -m <pkg>.events competition --spacing 0.3 1.0 --backend moose
    python3 -m <pkg>.events fig3_1min --jobs 16 --outdir runs/1_minute
    python3 -m <pkg>.events fig3_3min --jobs 16 --outdir runs/3_minutes
    python3 -m <pkg>.events formation --conc 0.2 --inactive 2.5 --source 9.5 10.5 0.5
"""
from __future__ import annotations

import argparse
import itertools
import os
import time

from .backends import MooseRD, NumpyRD
from .dendrite import ActivationSource, Dendrite, SpineSeed, Turnover
from .nucleation import Nucleation
from .energy import PAPER_PARAMS

# event: ns, delay (s), spacings (um), concentrations (uM), runtime after last delay (s)
PAPERS = {
    "v1": dict(
        params="v1", threshold=4e-4,
        events={
            "formation": dict(ns=1, delay=0.0, spacing=[0.55], conc=[0.6, 0.8, 1.2, 1.4], extra=60.0),
            "stochastic": dict(ns=0, delay=0.0, spacing=[0.0], conc=[1.4], extra=60.0, stochastic=True),
            "merger": dict(ns=2, delay=5.0, spacing=[0.8], conc=[1.4], extra=60.0),
            "competition": dict(ns=2, delay=25.0, spacing=[0.6, 0.7, 0.8, 1.0, 2.0], conc=[1.4], extra=60.0),
        },
        grids={},
    ),
    "v2": dict(
        params="v2", threshold=1e-4,
        events={
            "formation": dict(ns=1, delay=0.0, spacing=[0.5], conc=[0.4, 0.6, 0.8], extra=60.0),
            # no fixed seeds: spines nucleate at random (Nucleation(stochastic=True))
            "stochastic": dict(ns=0, delay=0.0, spacing=[0.0], conc=[0.8, 1.4, 4.0], extra=60.0, stochastic=True),
            "merger": dict(ns=2, delay=5.0, spacing=[0.5], conc=[0.8], extra=60.0),
            "competition": dict(ns=2, delay=25.0, spacing=[0.3, 0.5, 1.0], conc=[0.4], extra=60.0),
            "spine_count": dict(ns=4, delay=2.0, spacing=[0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0],
                                conc=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7], extra=180.0),
        },
        grids={
            # Fig3/1_minute/run_paper_grid.sh: N=2 grid, then N=1 runs
            "fig3_1min": [dict(ns=2, delay=d, spacing=s, conc=c, extra=60.0)
                          for d, c, s in itertools.product(
                              [0.2, 5.0, 10.0, 15.0, 25.0], [0.2, 0.4, 0.6, 0.8],
                              [0.2, 0.3, 0.4, 0.5, 0.75, 1.0, 1.25, 1.5])]
                         + [dict(ns=1, delay=0.0, spacing=0.5, conc=c, extra=60.0) for c in (0.4, 0.6, 0.8)],
            # Fig3/3_minutes/run_paper_grid.sh
            "fig3_3min": [dict(ns=4, delay=2.0, spacing=s, conc=c, extra=180.0)
                          for c, s in itertools.product(
                              [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7],
                              [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])],
        },
    ),
}
EVENTS = sorted({e for p in PAPERS.values() for e in p["events"]})
GRIDS = sorted({g for p in PAPERS.values() for g in p["grids"]})


def tag_string(conc_uM, ns, delay, spacing):
    # identical to Fig3 tag.py: str() of the floats passed on the command line (conc in mM)
    return (f"CytConc_{round(conc_uM * 1e-3, 6)}_ns_{int(ns)}_spine_create_delay_{float(delay)}"
            f"_spine_spacing_{float(spacing)}")


def make_backend(kind, length, conc_mM, D_cyt, dt, inactive_mM=0.0):
    kw = dict(length=length, dia=1e-6, diffL=20e-9,
              D={"cytosol": D_cyt, "inactive": D_cyt},
              init_conc={"cytosol": conc_mM, "inactive": inactive_mM}, dt=dt)
    return MooseRD(**kw) if kind == "moose" else NumpyRD(**kw)


def run_one(event, conc_uM, spacing_um, paper="v2", ns=None, delay=None, length_um=20.0,
            D_um2=0.4, backend="numpy", dt=1e-3, runtime=None, sources=(),
            inactive_uM=0.0, turnover=None, k_agg=None, khat=None, mu0=-4.5, threshold=None,
            settle=1.0, extra=None, edge_kT=5.75, stochastic=None, rng_seed=None, nuc_extra=3,
            seed_n=None, outdir=None, xml=False, verbose=False):
    """Run one simulation.  `event` picks the defaults for ns/delay/runtime/
    stochastic from PAPERS[paper]; pass event=None to give them all explicitly.
    Seeds are nucleation events; stochastic=True adds random nucleation with
    edge energy edge_kT (kT).  seed_n: pre-formed domes of seed_n dimers instead
    of critical nuclei (taken evenly from the whole bulk, as the paper's
    initial_phitot)."""
    P = PAPERS[paper]
    pre = P["events"].get(event, {}) if event else {}
    ns = pre.get("ns", 1) if ns is None else ns
    delay = pre.get("delay", 0.0) if delay is None else delay
    extra = pre.get("extra", 60.0) if extra is None else extra
    runtime = delay + extra if runtime is None else runtime   # as tag.py
    params = PAPER_PARAMS[P["params"]].with_(mu0_kcal=mu0)
    if k_agg is not None:
        params = params.with_(k_agg=k_agg)
    if khat is not None:
        params = params.with_(khat_kT=khat)
    threshold = P["threshold"] if threshold is None else threshold
    stochastic = pre.get("stochastic", False) if stochastic is None else stochastic
    nuc = Nucleation(edge_kT=edge_kT, stochastic=stochastic, extra=nuc_extra, rng_seed=rng_seed)

    L = length_um * 1e-6
    sp = spacing_um * 1e-6
    start = (L - (ns - 1) * sp) / 2.0
    seeds = [SpineSeed(settle + n * delay, start + n * sp, n=seed_n) for n in range(ns)]
    be = make_backend(backend, L, conc_uM * 1e-3, D_um2 * 1e-12, dt, inactive_uM * 1e-3)
    d = Dendrite(be, params, seeds=seeds, sources=sources, nucleation=nuc,
                 turnover=turnover, threshold=threshold, verbose=verbose)
    t0 = time.perf_counter()
    d.run(runtime)
    d.wallclock = time.perf_counter() - t0
    d.tag = tag_string(conc_uM, ns, delay, spacing_um)
    d.paper = paper
    if outdir:
        d.save(d.tag, outdir, xml=xml)
    return d


def describe(d):
    t, n = d.n_spines_history()
    last = d.shape_log[-1] if d.shape_log else None
    s = (f"[{d.paper}] {d.tag}: {d.wallclock:.1f}s wall, merges={d.n_merges}, "
         f"final spines={n[-1] if len(n) else 0}, "
         f"nuclei={sum(r['ok'] for r in d.nucleation_log)}")
    if last:
        for i in range(len(last["uid"])):
            s += (f"\n    x={last['location'][i]*1e6:6.2f}um N={last['phitot'][i]:7.0f} "
                  f"phi={last['phi'][i]:.2f} rm={1e9/last['hmean'][i]:6.0f}nm "
                  f"theta={last['theta'][i]:.3f} h={last['height'][i]*1e9:5.0f}nm")
    return s


def _grid_worker(job):
    kw = job.pop("_kw")
    d = run_one(None, job["conc"], job["spacing"], ns=job["ns"], delay=job["delay"],
                extra=job["extra"], **kw)
    t, n = d.n_spines_history()
    return f"{d.tag}: {d.wallclock:.1f}s, final spines={n[-1] if len(n) else 0}"


def run_grid(name, paper="v2", jobs=None, outdir=None, **kw):
    """Run a whole paper grid in parallel processes (one run per process)."""
    from concurrent.futures import ProcessPoolExecutor, as_completed
    if outdir is None:
        raise ValueError("a grid needs --outdir")
    grid = PAPERS[paper]["grids"][name]
    work = [dict(job, _kw=dict(kw, paper=paper, outdir=outdir)) for job in grid]
    jobs = jobs or os.cpu_count()
    print(f"{name} [{paper}]: {len(work)} runs, {jobs} at a time -> {outdir}", flush=True)
    t0 = time.perf_counter()
    # One BLAS/OpenMP thread per worker: each run is serial, and N workers each
    # starting a full-size BLAS thread pool slows the grid ~15x through oversubscription.
    # Workers are started by forkserver/spawn and import numpy afresh, so they see these.
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[v] = "1"
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=jobs, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(_grid_worker, w) for w in work]
        for i, f in enumerate(as_completed(futs), 1):
            print(f"  [{i}/{len(work)}] {f.result()}", flush=True)
    print(f"{name}: done in {time.perf_counter() - t0:.0f}s", flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("event", choices=EVENTS + GRIDS)
    ap.add_argument("--paper", choices=list(PAPERS), default="v2",
                    help="parameter set and presets: v2 = revised paper (default), v1 = first submission")
    ap.add_argument("--conc", type=float, nargs="+", help="bulk active IRSp53 dimer, uM")
    ap.add_argument("--spacing", type=float, nargs="+", help="seed spacing, um")
    ap.add_argument("--delay", type=float, help="s between seeds")
    ap.add_argument("--ns", type=int, help="number of seeds")
    ap.add_argument("--runtime", type=float, help="total simulated time, s (default: delay + 60/180)")
    ap.add_argument("--kagg", type=float, help="override k_agg of the paper set")
    ap.add_argument("--khat", type=float, help="override k_hat (units of kT) of the paper set")
    ap.add_argument("--threshold", type=float, help="override existence threshold, mM")
    ap.add_argument("--length", type=float, default=20.0, help="dendrite length, um")
    ap.add_argument("--D", type=float, default=0.4, help="cytosolic D, um^2/s")
    ap.add_argument("--dt", type=float, default=1e-3)
    ap.add_argument("--backend", choices=["numpy", "moose"], default="numpy")
    ap.add_argument("--source", type=float, nargs=3, action="append", metavar=("X0_UM", "X1_UM", "RATE"),
                    help="regional activation inactive->active IRSp53 (repeatable)")
    ap.add_argument("--inactive", type=float, default=0.0, help="initial inactive IRSp53, uM")
    ap.add_argument("--k71", type=float, default=0.0, help="turnover 7.1 rate, 1/s")
    ap.add_argument("--k-hydro", type=float, default=0.0, help="turnover 7.2 GTP hydrolysis, 1/s")
    ap.add_argument("--k-release", type=float, default=0.0, help="turnover 7.2 release, 1/s")
    ap.add_argument("--edge", type=float, default=5.75, help="nucleation edge energy per perimeter dimer, kT")
    ap.add_argument("--stochastic", action="store_true",
                    help="random nucleation along the dendrite (on by default for the 'stochastic' event)")
    ap.add_argument("--rng-seed", type=int, help="random seed for stochastic nucleation")
    ap.add_argument("--nuc-extra", type=int, default=3, help="dimers above N* in each nucleus")
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--xml", action="store_true",
                    help="also write cytosol/membrane .xml (needed by fig3.py panels D-H)")
    ap.add_argument("--jobs", type=int, help="parallel runs for a grid (default: all cores)")
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args(argv)

    P = PAPERS[a.paper]
    if a.event not in P["events"] and a.event not in P["grids"]:
        ap.error(f"'{a.event}' is not defined for --paper {a.paper}; "
                 f"available: {', '.join(list(P['events']) + list(P['grids']))}")
    srcs = [ActivationSource(x0 * 1e-6, x1 * 1e-6, r) for x0, x1, r in (a.source or [])]
    common = dict(length_um=a.length, D_um2=a.D, backend=a.backend, dt=a.dt,
                  sources=srcs, inactive_uM=a.inactive,
                  turnover=Turnover(k71=a.k71, k_hydro=a.k_hydro, k_release=a.k_release),
                  k_agg=a.kagg, khat=a.khat, threshold=a.threshold, xml=a.xml,
                  edge_kT=a.edge, stochastic=True if a.stochastic else None,
                  rng_seed=a.rng_seed, nuc_extra=a.nuc_extra, verbose=a.verbose)
    if a.event in P["grids"]:
        run_grid(a.event, paper=a.paper, jobs=a.jobs, outdir=a.outdir, **common)
        return
    pre = P["events"][a.event]
    for c in a.conc or pre["conc"]:
        for sp in a.spacing or pre["spacing"]:
            d = run_one(a.event, c, sp, paper=a.paper, ns=a.ns, delay=a.delay,
                        runtime=a.runtime, outdir=a.outdir, **common)
            print(describe(d), flush=True)


if __name__ == "__main__":
    main()
