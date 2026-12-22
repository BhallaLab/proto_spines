"""Compute the data for Fig 3 with the second-order model.

Replaces, from the paper code (origin/main, Fig3/):
  3_minutes/makeNewSpine.py + run_paper_grid.sh    (panel A, MOOSE)
  1_minute/analytical_refined/prob_comp.py         (panels B, C)
  1_minute/makeNewSpine.py + run_paper_grid.sh     (panels D-I, MOOSE)

All panels use KHAT, KAGG (k-hat 40, k_agg -60). Fig 1/2's point (k_agg -40)
is not used: there, seeded nuclei dissolve below about 0.6 uM, and most of
Fig 3 is at 0.1-0.4 uM.

Simulations: a 20 um dendrite (protospine_2nd_order Dendrite, numpy backend).
Seeds are critical nuclei created at t = 1 + n * delay s, centred on 10 um,
`spacing` apart, as the paper's runs. Runtime = 1 + (ns - 1) * delay + extra s.

Jobs
  * count: 4 seeds, delay 2 s, extra 180 s, CONC_A x SPACING_A (200 runs) -> panel A
  * pair: 2 seeds, extra 60 s, DELAY_I x CONC_I x SPACING_I (240 runs) -> panel I
      three of them also keep a kymograph of the bound IRSp53 (KYMO)  -> C, D, E
    plus one run in which a dome is lost after the bulk is halved (COMPETE) -> F
    and one in which the second spine is lost before it forms a dome (PREDOME) -> G
    (v2: the first spine is lost to the second instead; see PREDOME)
  * single: 1 seed, extra 60 s, CONC_H; cytosol profile at H_TIME s   -> panel H
  * analytic: the sharp-branch minimum for N = 1, 2, 4 spines on the 20 um
    dendrite, i.e. one spine per 20/N um closed segment, CONC_BC     -> B, C

Files (data/, or data_quick/ with --quick)
  sim_ns<n>_conc<c>_delay<d>_spacing<s>.csv   every shape update, one row per spine
  kymo_ns<n>_conc<c>_delay<d>_spacing<s>.npz  t, x (um), membrane (bound dimers per voxel)
  sim_/kymo_..._halve.*                       the panel F run (COMPETE)
  sim_/kymo_..._long.*                        the panel G run (PREDOME)
  profile_ns1_conc<c>.csv                     x (um), cytosol (uM) at H_TIME
  analytic_N<n>_conc<c>.csv                   energy landscape (../landscape.py)
  analytic_minima.csv                         N, conc, minimum of each landscape

Usage:
  python3 make_fig3_data.py                 # everything, all cores
  python3 make_fig3_data.py --jobs 64
  python3 make_fig3_data.py --quick         # dt = 5 ms, coarse landscape, into data_quick/
  python3 make_fig3_data.py --only count | pair | compete | predome | single | analytic
"""
import argparse
import itertools
import multiprocessing as mp
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, ROOT)
import paramset  # noqa: E402  (--v2: k-hat 80, mu0 -6.0, data_v2/)

# ---------------------------------------------------------------- settings
KHAT = paramset.KHAT                           # kT (paper: 120; v1 40, v2 80)
MU0 = paramset.MU0                             # kcal/mol (v1 -4.5, v2 -6.0)
KAGG = -60.0                                   # (paper: -100)
D_CYT = 0.4                                    # um^2/s
SETTLE = 1.0                                   # s before the first seed
# panel A: final number of spines from 4 seeds
CONC_A = [round(0.1 * i, 1) for i in range(1, 11)]           # 0.1 ... 1.0 uM
SPACING_A = [round(0.1 * i, 1) for i in range(1, 21)]        # 0.1 ... 2.0 um
COUNT = dict(ns=4, delay=2.0, extra=180.0)
# panels B, C: analytical minimum for N spines
CONC_BC = [0.1, 0.15, 0.2, 0.3, 0.4]
N_BC = [1, 2, 4]
# panel I (and D-G): two seeds
DELAY_I = [0.2, 5.0, 10.0, 15.0, 25.0, 50.0]
CONC_I = [0.2, 0.4, 0.6, 0.8, 1.0]
SPACING_I = [0.2, 0.3, 0.4, 0.5, 0.75, 1.0, 1.25, 1.5]
PAIR_EXTRA = 60.0
# runs of the panel I grid whose bound IRSp53 is kept as a kymograph: (conc, delay, spacing)
KYMO = {"D": (0.4, 25.0, 0.3), "F": (0.4, 25.0, 1.0),    # D, F: competition, 1 and 2 survive
        "G": (0.8, 5.0, 0.5)}                           # G: merging
# panel E: how a dome is lost. Two pre-formed domes (no nucleation) settle at
# the two-dome equilibrium; then half of the bulk (cytosolic) IRSp53 is removed
# at HALVE_AT s, as a halving of IRSp53 activation would. Both domes shrink; the
# smaller flattens and is lost, and the other regrows. This needs domes that
# hold only about half the IRSp53, so E uses weaker aggregation (k_agg -35) than
# the rest of the figure; at -60 the domes hold 96-99% and halving the bulk
# removes too little. Shapes every E_SNAP s in the plot.
# panel G: a second spine competed out before it forms a dome. It nucleates
# 15 s after the first, stays a flat patch (theta 0.01) while it grows, and is
# dissolved at about 198 s, when the first spine's depletion of the bulk makes
# it subcritical. A longer run than the grid's.
PREDOME = dict(conc=0.2, delay=15.0, spacing=0.75, extra=215.0, tag="_long")
COMPETE = dict(conc=0.6, delay=0.2, spacing=1.0, khat=KHAT, kagg=-35.0, seed_n=1400.0,
               halve_at=150.0, halve=0.5, runtime=400.0, tag="_halve")
if paramset.V2:
    # k-hat 80, mu0 -6.0: at k_agg -35 the two domes (1780 dimers each) both
    # survive the halving; at -30 (1210 each) they shrink together to ~500,
    # then one is lost at ~270 s and the other regrows. (-25: lost before the
    # cut; keeping 25% of the bulk: both lost.)
    COMPETE["kagg"] = -30.0
    # No setting tried (0.1-0.2 uM, 0.4-1.0 um, 15-50 s) gives a second spine
    # that stays a flat patch and dissolves: a v2 patch curves within a few
    # hundred dimers and then holds. Instead G shows the reverse loss: at
    # 0.1 uM the first spine (~300 dimers) is competed out at ~176 s by the
    # second, seeded 25 s later, which grows to ~840 dimers (122 nm).
    PREDOME.update(conc=0.1, delay=25.0)
E_SNAP = 50.0
KYMO_HALF = 1.5                                # um either side of the centre
# panel H: one spine, cytosol profile
CONC_H = [0.4, 0.6, 0.8]
H_TIME = 50.0                                  # s
LENGTH_UM = 20.0


def sim_name(outdir, ns, conc, delay, spacing, tag=""):
    return os.path.join(outdir, f"sim_ns{ns}_conc{conc}_delay{delay}_spacing{spacing}{tag}.csv")


def kymo_name(outdir, ns, conc, delay, spacing, tag=""):
    return os.path.join(outdir, f"kymo_ns{ns}_conc{conc}_delay{delay}_spacing{spacing}{tag}.npz")


def profile_name(outdir, conc):
    return os.path.join(outdir, f"profile_ns1_conc{conc}.csv")


def analytic_name(outdir, n, conc):
    return os.path.join(outdir, f"analytic_N{n}_conc{conc}.csv")


def _single_thread():
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[v] = "1"


# ---------------------------------------------------------------- simulations
def run_sim(job, outdir, force, quick):
    """job = (ns, conc, delay, spacing, extra, kymo, profile, tag[, overrides]).
    overrides (panel E): khat, kagg, seed_n (pre-formed domes), runtime, and
    halve_at / halve: at halve_at s the cytosolic IRSp53 is scaled by halve."""
    _single_thread()
    import numpy as np
    import pandas as pd
    from protospine_2nd_order.events import run_one
    ns, conc, delay, spacing, extra, kymo, profile, tag = job[:8]
    ov = job[8] if len(job) > 8 else {}
    f = sim_name(outdir, ns, conc, delay, spacing, tag)
    if os.path.exists(f) and not force:
        return job[:4], 0.0, "skipped"
    t0 = time.time()
    runtime = ov.get("runtime", SETTLE + (ns - 1) * delay + extra)
    t_halve = ov.get("halve_at")
    d = run_one(None, conc, spacing, ns=ns, delay=delay, runtime=t_halve or runtime, settle=SETTLE,
                dt=5e-3 if quick else 1e-3, D_um2=D_CYT, khat=ov.get("khat", KHAT),
                k_agg=ov.get("kagg", KAGG), mu0=MU0, seed_n=ov.get("seed_n"))
    if t_halve:                                    # remove part of the bulk IRSp53, then go on
        d.be.set("cytosol", ov["halve"] * d.be.get("cytosol"))
        d.run(runtime)
    rows = []
    for rec in d.shape_log:
        for i, uid in enumerate(rec["uid"]):
            rows.append(dict(time=rec["time"], uid=uid, n_spines=len(rec["uid"]),
                             **{k: rec[k][i] for k in ("location", "phitot", "phi", "theta",
                                                       "hmean", "rp", "sstart", "height")}))
    if not rows:                                   # no spine at any shape update
        rows = [dict(time=t, uid=-1, n_spines=0) for t in (0.0, runtime)]
    pd.DataFrame(rows).to_csv(f, index=False)
    x = d.be.x * 1e6
    fl = d.field_log
    if kymo:
        w = np.abs(x - LENGTH_UM / 2) <= KYMO_HALF
        mem = np.asarray(fl["membrane"])[:, w] + np.asarray(fl["mem_gdp"])[:, w]
        np.savez_compressed(kymo_name(outdir, ns, conc, delay, spacing, tag), t=np.asarray(fl["t"]),
                            x=x[w], membrane=mem.astype(np.float32))
    if profile:
        t = np.asarray(fl["t"])
        i = int(np.argmin(np.abs(t - H_TIME)))
        cyt = np.asarray(fl["cytosol"][i]) / (6.02214076e23 * d.be.vox_vol) * 1e3   # uM
        pd.DataFrame(dict(x=x, cytosol=cyt)).to_csv(profile_name(outdir, conc), index=False)
    n_end = len(d.shape_log[-1]["uid"]) if d.shape_log else 0
    return job[:4], time.time() - t0, f"done ({n_end} spines, {d.n_merges} merges)"


# ---------------------------------------------------------------- analytic
def run_analytic(outdir, force, quick):
    """Sharp-branch minima for N spines on 20 um: one spine per 20/N um segment.
    Shapes do not depend on concentration or segment length, so one scan of
    the sharp branch serves every (N, conc)."""
    _single_thread()
    import numpy as np
    import pandas as pd
    import landscape as L
    f = os.path.join(outdir, "analytic_minima.csv")
    if os.path.exists(f) and not force:
        return "analytic", 0.0, "skipped"
    t0 = time.time()
    P = L.params(KAGG, KHAT)
    n_max = L.ntot_of(P, max(CONC_BC))
    Ns = L.default_Ns(n_max)
    if quick:
        Ns = np.unique(np.concatenate([Ns[::6], n_max - np.geomspace(0.5, 0.05 * n_max, 12)]))
    shapes = L.scan_shapes(P, Ns, branches=("high",))
    rows = []
    for n, c in itertools.product(N_BC, CONC_BC):
        length = LENGTH_UM * 1e-6 / n
        nt = L.ntot_of(P, c, length)
        df = L.landscape(P, nt, shapes=shapes, length=length)
        df.to_csv(analytic_name(outdir, n, c), index=False)
        m = df[df["kind"] == "min_high"]
        r = dict(N=n, conc=c, ntot=nt)
        if len(m):
            m = m.iloc[0]
            r.update(phitot=m["phitot"], energy=m["highTotal"], energy_all=n * m["highTotal"],
                     rm=m["HRm"], theta=m["HTheta"], rp=m["HRp"])
        rows.append(r)
    pd.DataFrame(rows).to_csv(f, index=False)
    return "analytic", time.time() - t0, "done"


# ---------------------------------------------------------------- jobs
def sim_jobs():
    """(kind, job) for every simulation."""
    out = []
    for c, sp in itertools.product(CONC_A, SPACING_A):
        out.append(("count", (COUNT["ns"], c, COUNT["delay"], sp, COUNT["extra"], False, False, "")))
    for d, c, sp in itertools.product(DELAY_I, CONC_I, SPACING_I):
        out.append(("pair", (2, c, d, sp, PAIR_EXTRA, (c, d, sp) in KYMO.values(), False, "")))
    m = COMPETE
    out.append(("compete", (2, m["conc"], m["delay"], m["spacing"], 0.0, True, False, m["tag"], m)))
    m = PREDOME
    out.append(("predome", (2, m["conc"], m["delay"], m["spacing"], m["extra"], True, False, m["tag"])))
    for c in CONC_H:
        out.append(("single", (1, c, 0.0, 0.5, PAIR_EXTRA, False, True, "")))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--force", action="store_true", help="recompute existing files")
    ap.add_argument("--only", choices=("count", "pair", "compete", "predome", "single", "analytic"))
    ap.add_argument("--quick", action="store_true",
                    help="dt = 5 ms and a coarse landscape, into data_quick/")
    ap.add_argument("--v2", action="store_true", help="parameter set v2 (../paramset.py), into data_v2/")
    a = ap.parse_args()
    outdir = os.path.join(HERE, ("data_quick" if a.quick else "data") + paramset.SUFFIX)
    os.makedirs(outdir, exist_ok=True)
    sims = [j for k, j in sim_jobs() if a.only in (None, k)]
    # longest first: 4-seed runs (182 s), then the pairs by delay
    sims.sort(key=lambda j: -(SETTLE + (j[0] - 1) * j[2] + j[4]))
    do_analytic = a.only in (None, "analytic")
    print(f"{len(sims) + do_analytic} jobs on {a.jobs} processes -> {outdir}", flush=True)
    t0 = time.time()
    with mp.get_context("spawn").Pool(a.jobs) as pool:
        res = []
        if do_analytic:
            res.append(pool.apply_async(run_analytic, (outdir, a.force, a.quick)))
        res += [pool.apply_async(run_sim, (j, outdir, a.force, a.quick)) for j in sims]
        for i, r in enumerate(res, 1):
            job, dt, status = r.get()
            print(f"[{i}/{len(res)}] {job}: {status} ({dt:.0f} s; elapsed {time.time() - t0:.0f} s)",
                  flush=True)


if __name__ == "__main__":
    main()
