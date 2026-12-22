"""Compute the data for Fig 1, panels C-J, with the second-order model.

Replaces, from the paper code (origin/main):
  Fig1/change_k/run_paper_grid.sh + prob_comp.py   (panels C, D, E, F)
  Fig2/run_paper_grid.sh + Fig1/compute_geom.py     (panels G, H, I, J)

Jobs, one per (k_agg, khat):
  * the 10 x 10 grid k_agg in -20..-120, khat in 20..120, each written for
    total IRSp53 CONC_CD and CONC_EF (0.2, 0.8 uM)                -> C, D, E, F
  * the selected (k_agg, khat) (--select) is also written for the
    CONC_GH concentrations                                        -> G, H, I, J
  n_tot (phi_entire in the paper code) is the number of dimers in the segment:
  9460 per uM.

The dome shapes at a given number of bound dimers do not depend on n_tot, so
each job scans shapes once and writes one table per n_tot:

  data/landscape_kagg<k_agg>_khat<khat>_ntot<n_tot>.csv

(see ../landscape.py for the columns).  Existing files are skipped, so an
interrupted run can be restarted; use --force to recompute.

Usage (from anywhere):
  python3 make_fig1_data.py                 # everything, all cores
  python3 make_fig1_data.py --jobs 8
  python3 make_fig1_data.py --only -40,40   # one grid point
  python3 make_fig1_data.py --quick         # coarse smoke test into data_quick/
"""
import argparse
import multiprocessing as mp
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import paramset  # noqa: E402  (--v2: k-hat 80 point, mu0 -6.0, data_v2/)

# The paper's 8 x 8 grid (k_agg -40..-120, khat 40..120), extended to weaker
# aggregation (-20, -30) and softer mismatch (20, 30): in the second-order model
# the shallow-only (yellow) region lies there.
KAGG = [-20.0, -30.0, -40.0, -50.0, -60.0, -70.0, -80.0, -100.0, -110.0, -120.0]
KHAT = [20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 100.0, 110.0, 120.0]
# Total IRSp53 in the 20 um segment, as a concentration (uM).  The paper used
# 0.11 uM (C, D, I), 0.53 uM (E, F, J) and 0.42-0.85 uM (G, H); the second-order
# model needs more IRSp53 for the same configurations.
CONC_CD = 0.2                                        # panels C, D, I
CONC_EF = 0.8                                        # panels E, F, J
CONC_GH = [0.2, 0.35, 0.5, 0.65, 0.8]                # panels G, H
SELECT = (-40.0, 40.0)                               # default (k_agg, khat) for E, G, H, J
SELECT_I = (-50.0, 40.0)                             # default (k_agg, khat) for I (a grid point)
if paramset.V2:
    # mu0 -6.0 moves the phase map to higher k-hat by about 40: (-40, 80) has
    # both minima at 0.2 and 0.8 uM, as (-40, 40) at mu0 -4.5; its sharp
    # minimum at 0.2 uM is a protrusion (905 dimers, theta 1.11), so I uses it too
    SELECT = (-40.0, 80.0)
    SELECT_I = (-40.0, 80.0)
# At 0.2 uM the high-phi minimum at (-40, 40) is a dense flat patch (theta at its
# 0.01 bound, 0.5 nm tall), not a protrusion; a real sharp dome next to the
# shallow one needs k_agg <= -50 (41 nm at (-50, 40)), and those points are
# sharp-only at 0.8 uM, so I uses its own point.
# (the paper used (-100, 120); in the second-order model that point has no
#  shallow minimum at any concentration.  (-40, 40) has both minima at every
#  concentration from 0.2 to 0.8 uM: grey in D and F, both shapes in I, and a
#  shallow minimum at all the G concentrations)


def ntot(c_uM):
    """Number of dimers in the segment at total concentration c_uM (rounded)."""
    import landscape as L
    return float(round(c_uM * 1e-3 * L.NA * L.v_cyt(L.params(*SELECT))))


GRID_NTOT = [ntot(CONC_CD), ntot(CONC_EF)]
GEOM_NTOT = [ntot(c) for c in [CONC_CD, CONC_EF] + CONC_GH]


def out_name(outdir, kagg, khat, n_tot):
    return os.path.join(outdir, f"landscape_kagg{kagg}_khat{khat}_ntot{n_tot}.csv")


def jobs(only=None, select=SELECT):
    js = []
    for kagg in KAGG:
        for khat in KHAT:
            if only and (kagg, khat) != only:
                continue
            ntots = sorted(set(GRID_NTOT + (GEOM_NTOT if (kagg, khat) == select else [])))
            js.append((kagg, khat, ntots))
    js.sort(key=lambda j: -max(j[2]))                # longest first
    return js


def stored_shapes(f):
    """(Ns, shapes) as L.scan_shapes returns them, from a landscape table."""
    import numpy as np
    import pandas as pd
    d = pd.read_csv(f)
    d = d[d["kind"] == "scan"]
    shapes = {}
    for b, p in (("low", "L"), ("high", "H")):
        if p + "u0" in d:
            shapes[b] = (d[[p + "u0", p + "u1", p + "u2"]].to_numpy(float), d[p + "ok"].to_numpy(bool))
        else:                             # no interior minimum at any N: the table has no shapes
            shapes[b] = (np.full((len(d), 3), np.nan), np.zeros(len(d), bool))
    return d["phitot"].to_numpy(float), shapes


def run_job(job, outdir, force, quick, shapes_from=None):
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[v] = "1"
    import numpy as np
    import landscape as L
    kagg, khat, ntots = job
    todo = [n for n in ntots if force or not os.path.exists(out_name(outdir, kagg, khat, n))]
    if not todo:
        return job, 0.0, "skipped"
    t0 = time.time()
    P = L.params(kagg, khat)
    if shapes_from:                       # shapes from earlier tables: recompute the energies only
        reuse = [n for n in todo if os.path.exists(out_name(shapes_from, kagg, khat, n))]
        for n in reuse:
            L.landscape(P, n, shapes=stored_shapes(out_name(shapes_from, kagg, khat, n))).to_csv(
                out_name(outdir, kagg, khat, n), index=False)
        todo = [n for n in todo if n not in reuse]
        if not todo:
            return job, time.time() - t0, "done (shapes reused)"
    Ns = np.unique(np.concatenate([L.default_Ns(n) for n in todo]))
    if quick:
        Ns = np.unique(np.concatenate([Ns[::8]] + [x - np.geomspace(0.5, 0.05 * x, 12) for x in todo]))
    shapes = L.scan_shapes(P, Ns)
    for n in todo:
        df = L.landscape(P, n, shapes=shapes)
        df.to_csv(out_name(outdir, kagg, khat, n), index=False)
    return job, time.time() - t0, "done"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--force", action="store_true", help="recompute existing files")
    ap.add_argument("--only", help="k_agg,khat of a single grid point, e.g. -100,120")
    ap.add_argument("--select", help="k_agg,khat used for panels E, G-J "
                    f"(also computed at the G, H concentrations); default {SELECT[0]},{SELECT[1]}")
    ap.add_argument("--quick", action="store_true", help="every 8th phitot, into data_quick/")
    ap.add_argument("--v2", action="store_true", help="parameter set v2 (../paramset.py), into data_v2/")
    ap.add_argument("--shapes-from", help="reuse the dome shapes of the tables in this folder "
                    "(shapes do not depend on mu0): only the energies are recomputed")
    a = ap.parse_args()
    only = tuple(float(x) for x in a.only.split(",")) if a.only else None
    outdir = os.path.join(HERE, ("data_quick" if a.quick else "data") + paramset.SUFFIX)
    os.makedirs(outdir, exist_ok=True)
    select = tuple(float(x) for x in a.select.split(",")) if a.select else SELECT
    js = jobs(only, select)
    print(f"{len(js)} jobs on {a.jobs} processes -> {outdir}", flush=True)
    t0 = time.time()
    ctx = mp.get_context("spawn")
    with ctx.Pool(a.jobs) as pool:
        res = [pool.apply_async(run_job, (j, outdir, a.force, a.quick, a.shapes_from)) for j in js]
        for i, r in enumerate(res, 1):
            (kagg, khat, ntots), dt, status = r.get()
            print(f"[{i}/{len(js)}] k_agg {kagg} khat {khat} n_tot {ntots}: {status} "
                  f"({dt:.0f} s; elapsed {time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
