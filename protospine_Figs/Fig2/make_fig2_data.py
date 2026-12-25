# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Compute the data for Fig 2, panels E-H, with the second-order model.

Replaces, from the paper code (origin/main, Fig2/):
  sample_plot_wave_speed/wave_sol.py            (panel E)
  wave_sol/wave_sol.py + get_min_phitot.py      (panel F, W_s analysis)
  prob_comp.py                                  (panel F, E_min)
  stability_comparison_L20/makeNewSpine.py      (panels F, G, H: MOOSE simulations)
    + heatmap_sim.py
Panels A and B are plotted from stored data (stored/); C is a schematic.
Panel D (two spines merging) is recomputed with the new driver.

Jobs
  * landscape: the sharp-branch shapes at (SELECT_KAGG, KHAT) against the
    number of bound dimers N, evaluated in a closed 20 um segment at each
    concentration of CONC_E and CONC_F:
      data/landscape_kagg<k>_khat<h>_ntot<n>.csv   energy landscape (../landscape.py)
      data/wavespeed_kagg<k>_khat<h>_ntot<n>.csv   W_s against N
  * one simulation per (k_agg in SIM_KAGG, concentration in CONC_SIM): a
    single spine on a 20 um dendrite (protospine_2nd_order Dendrite, numpy
    backend), RUNTIME s, started from a critical nucleus (panels G, H):
      data/sim_kagg<k>_khat<h>_conc<c>.csv         shape and energy against time
  * one simulation per concentration in CONC_F at SELECT_KAGG, started from a
    pre-formed dome of PREFORMED x all the IRSp53, as in the paper (panel F):
      data/simpre_kagg<k>_khat<h>_conc<c>.csv
  * merge: two spines MERGE['spacing'] um apart, the second created
    MERGE['delay'] s after the first, at (SELECT_KAGG, KHAT)        -> panel D
      data/merge_kagg<k>_khat<h>_conc<c>_spacing<s>_delay<d>.csv   every shape update

Wave speed (panel E).  As in wave_sol.py, the speed of the dome edge is
    W_s = coeff(N, shape) * (Kf n_under - Kb N) / (V_under NA)
with the paper's geometric coefficient.  The binding rate is that of the
second-order model, Kf = Kb (v_mem / V_under) exp(-mu_modifier / kT), so
W_s = 0 exactly where dG/dN = 0: the zero crossing coincides with the
landscape minimum (panel F).

Usage:
  python3 make_fig2_data.py                 # everything, all cores
  python3 make_fig2_data.py --jobs 16
  python3 make_fig2_data.py --quick         # coarse smoke test into data_quick/
  python3 make_fig2_data.py --only landscape | sims | merge
"""
import argparse
import multiprocessing as mp
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, ROOT)
import paramset  # noqa: E402  (k-hat 80, mu0 -6.0)

# ---------------------------------------------------------------- settings
KHAT = paramset.KHAT                           # khat (kT) for every panel (paper: 120)
MU0 = paramset.MU0                             # kcal/mol
SELECT_KAGG = -40.0                            # k_agg for panels D, E, F (paper: -100; Fig 1 here: -40)
CONC_E = [0.1, 0.3, 0.5]                       # uM, panel E   (paper: 1000, 3000, 5000 dimers)
CONC_F = [0.2, 0.3, 0.4, 0.5, 0.7]             # uM, panel F   (paper: 2000 ... 7000 dimers)
CONC_SIM = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]   # uM, panels G, H (paper: 1000 ... 8000)
SIM_KAGG = [-20.0, -30.0, -40.0, -50.0, -60.0, -70.0, -80.0]   # panels G, H (paper: -50 ... -100 at khat 120)
RUNTIME = 300.0                                # s simulated (the paper read its runs at 299 s)
PREFORMED = 0.5                                # panel F: initial dome = this fraction of all IRSp53
READ_TIME = 299.0                              # s, the state used in F, G, H
D_CYT = 0.4                                    # um^2/s
KB = 40.0                                      # 1/s
# panel D: two spines that merge (the revised paper's Fig 3 merger settings)
MERGE = dict(conc=0.8, spacing=0.5, delay=5.0, runtime=600.0)  # uM, um, s, s (long enough to settle)


def landscape_name(outdir, kagg, khat, n):
    return os.path.join(outdir, f"landscape_kagg{kagg}_khat{khat}_ntot{n}.csv")


def wavespeed_name(outdir, kagg, khat, n):
    return os.path.join(outdir, f"wavespeed_kagg{kagg}_khat{khat}_ntot{n}.csv")


def sim_name(outdir, kagg, khat, c, preformed=False):
    pre = "simpre" if preformed else "sim"
    return os.path.join(outdir, f"{pre}_kagg{kagg}_khat{khat}_conc{c}.csv")


def merge_name(outdir, kagg, khat):
    m = MERGE
    return os.path.join(outdir, f"merge_kagg{kagg}_khat{khat}_conc{m['conc']}_spacing{m['spacing']}"
                                f"_delay{m['delay']}.csv")


def _single_thread():
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[v] = "1"


# ---------------------------------------------------------------- wave speed
def wave_speed(P, N, u, n_tot, Kb=KB):
    """Edge speed of a sharp dome of N dimers with shape u (wave_sol.py), in m/s
    times the paper's units; the second-order binding rate."""
    import numpy as np
    import landscape as L
    from protospine_2nd_order.energy import mu_modifier
    rm, th, rp = L.decode(P, u, N)
    phi = u[0]
    area = L.dome_area(rm, th)
    CI = np.sqrt(1.0 / (2.0 * np.pi * phi * P.phisat))
    half_L = rm * np.sin(th)
    coeff = 2.0 * (0.5 * N ** -0.5 * CI * np.sqrt(1.0 + np.cos(th)) + CI**2 * np.cos(th) / half_L)
    num_div = L.LENGTH / (2.0 * rm * np.sin(th))
    V_under = L.v_cyt(P) / num_div
    n_under = (n_tot - N) / num_div
    Kf = Kb * (area * P.thickness / V_under) * np.exp(-mu_modifier(P, 1.0 / rm, phi) / P.KBT)
    flux = Kf * n_under - Kb * N
    return coeff * flux / (V_under * L.NA), flux


def run_landscape(outdir, force, quick):
    _single_thread()
    import numpy as np
    import pandas as pd
    import landscape as L
    P = L.params(SELECT_KAGG, KHAT)
    ntots = sorted({L.ntot_of(P, c) for c in CONC_E + CONC_F})
    todo = [n for n in ntots if force or not (os.path.exists(landscape_name(outdir, SELECT_KAGG, KHAT, n))
                                              and os.path.exists(wavespeed_name(outdir, SELECT_KAGG, KHAT, n)))]
    if not todo:
        return "landscape", 0.0, "skipped"
    t0 = time.time()
    near_end = [n - np.geomspace(0.5, 0.05 * n, 12) for n in todo]
    Ns = np.unique(np.concatenate([np.linspace(1, max(todo), 100 if quick else 400),
                                   np.geomspace(1, 200, 10 if quick else 40)] + near_end))
    shapes = L.scan_shapes(P, Ns, branches=("high",))
    Ns_all, sh = shapes
    U, ok = sh["high"]
    for n in todo:
        L.landscape(P, n, shapes=shapes).to_csv(landscape_name(outdir, SELECT_KAGG, KHAT, n), index=False)
        rows = []
        for N, u, good in zip(Ns_all, U, ok):
            if N >= n:
                continue
            if not good:
                rows.append(dict(phitot=N, speed=np.nan, flux=np.nan, energy=np.nan))
                continue
            ws, flux = wave_speed(P, N, u, n)
            rows.append(dict(phitot=N, speed=ws, flux=flux, energy=L.evaluate(P, N, u, n)["total"]))
        pd.DataFrame(rows).to_csv(wavespeed_name(outdir, SELECT_KAGG, KHAT, n), index=False)
    return "landscape", time.time() - t0, "done"


# ---------------------------------------------------------------- simulations
def run_sim(job, outdir, force, quick):
    """job = (k_agg, conc, preformed).  preformed: start from a dome of PREFORMED
    x all the IRSp53 (panel F, as the paper); otherwise from a critical nucleus
    (panels G, H: where spines can form)."""
    _single_thread()
    import numpy as np
    import pandas as pd
    import landscape as L
    from protospine_2nd_order.events import run_one
    kagg, conc, preformed = job
    f = sim_name(outdir, kagg, KHAT, conc, preformed)
    if os.path.exists(f) and not force:
        return job, 0.0, "skipped"
    t0 = time.time()
    P = L.params(kagg, KHAT)
    n_tot = conc * 1e-3 * L.NA * L.v_cyt(P)        # exact (not rounded): the simulated total
    d = run_one(None, conc, 0.0, ns=1, delay=0.0, runtime=RUNTIME, dt=5e-3 if quick else 1e-3,
                D_um2=D_CYT, khat=KHAT, k_agg=kagg, mu0=MU0,
                seed_n=PREFORMED * n_tot if preformed else None)
    rows = []
    for rec in d.shape_log:
        r = dict(time=rec["time"], n_spines=len(rec["uid"]))
        if rec["uid"]:
            i = int(np.argmax(rec["phitot"]))       # the largest dome (there is normally one)
            N, phi, th, rp = rec["phitot"][i], rec["phi"][i], rec["theta"][i], rec["rp"][i]
            rm = 1.0 / rec["hmean"][i]
            u = (phi, th, rp * 1e6)
            r.update(phitot=sum(rec["phitot"]), N=N, phi=phi, theta=th, rm=rm, rp=rp,
                     dome_size=2 * rm * np.sin(th), prot_size=2 * (rm + rp) * np.sin(th),
                     height=rec["height"][i], location=rec["location"][i],
                     energy=L.evaluate(P, N, u, n_tot)["total"])
        else:
            r.update(phitot=0.0, N=0.0, dome_size=0.0, prot_size=0.0, energy=0.0)
        rows.append(r)
    if not rows:                                   # no spine ever formed (no nucleation)
        rows = [dict(time=t, n_spines=0, phitot=0.0, N=0.0, dome_size=0.0, prot_size=0.0, energy=0.0)
                for t in (0.0, RUNTIME)]
    pd.DataFrame(rows).to_csv(f, index=False)
    return job, time.time() - t0, "done"


# ---------------------------------------------------------------- panel D
def run_merge(outdir, force, quick):
    """Two spines, the second MERGE['delay'] s after the first; every shape update
    of every spine is saved (one row per spine per update)."""
    _single_thread()
    import pandas as pd
    from protospine_2nd_order.events import run_one
    f = merge_name(outdir, SELECT_KAGG, KHAT)
    if os.path.exists(f) and not force:
        return "merge", 0.0, "skipped"
    t0 = time.time()
    m = MERGE
    d = run_one(None, m["conc"], m["spacing"], ns=2, delay=m["delay"], runtime=m["runtime"],
                dt=5e-3 if quick else 1e-3, D_um2=D_CYT, khat=KHAT, k_agg=SELECT_KAGG, mu0=MU0)
    rows = []
    for rec in d.shape_log:
        for i, uid in enumerate(rec["uid"]):
            rows.append(dict(time=rec["time"], uid=uid, n_spines=len(rec["uid"]),
                             **{k: rec[k][i] for k in ("location", "phitot", "phi", "theta",
                                                       "hmean", "rp", "sstart", "height")}))
    pd.DataFrame(rows).to_csv(f, index=False)
    return "merge", time.time() - t0, f"done ({d.n_merges} merge)"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--force", action="store_true", help="recompute existing files")
    ap.add_argument("--only", choices=("landscape", "sims", "merge"))
    ap.add_argument("--quick", action="store_true",
                    help="coarse landscape and dt = 5 ms in the simulations, into data_quick/")
    a = ap.parse_args()
    outdir = os.path.join(HERE, "data_quick" if a.quick else "data")
    os.makedirs(outdir, exist_ok=True)
    sims = [(k, c, False) for k in SIM_KAGG for c in CONC_SIM] + [(SELECT_KAGG, c, True) for c in CONC_F]
    run = {k: a.only in (None, k) for k in ("landscape", "merge", "sims")}
    n_jobs = run["landscape"] + run["merge"] + run["sims"] * len(sims)
    print(f"{n_jobs} jobs on {a.jobs} processes -> {outdir}", flush=True)
    t0 = time.time()
    with mp.get_context("spawn").Pool(a.jobs) as pool:
        res = []
        if run["landscape"]:                       # longest job first
            res.append(pool.apply_async(run_landscape, (outdir, a.force, a.quick)))
        if run["merge"]:
            res.append(pool.apply_async(run_merge, (outdir, a.force, a.quick)))
        if run["sims"]:
            res += [pool.apply_async(run_sim, (j, outdir, a.force, a.quick))
                    for j in sorted(sims, key=lambda j: -j[1])]
        for i, r in enumerate(res, 1):
            job, dt, status = r.get()
            print(f"[{i}/{len(res)}] {job}: {status} ({dt:.0f} s; elapsed {time.time() - t0:.0f} s)",
                  flush=True)


if __name__ == "__main__":
    main()
