"""Driver regression against the original old_model/first_submission/source_codes_Fig3/makeNewSpine.py.

Reference values come from running the original code (MOOSE 4, acc49 model,
chemTurnOff=True) with
    --ns 1 --kagg -60 --mu0 -4.5 --cytD 0.4 --dummy_spine_spacing 0.55
    --cyt_conc 0.0014 --spine_create_delay 0      (runtime cut to 10 s)
which took 10 min 17 s wall-clock.
"""
import importlib
import os
import sys

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
PKG = os.path.basename(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # protospine_1st_order or protospine_2nd_order
events = importlib.import_module(PKG + ".events")
run_one = events.run_one

# t, rm (nm), theta, phi, rp (nm) from the original run's CSV output
ORIGINAL = [
    (3.05, 744, 0.318, 0.411, 136),
    (4.05, 679, 0.382, 0.412, 132),
    (6.05, 635, 0.461, 0.412, 125),
    (8.05, 621, 0.511, 0.413, 120),
    (9.85, 616, 0.544, 0.413, 116),
]


def _trajectory(backend):
    d = run_one("formation", 1.4, 0.55, paper="v1", runtime=10.0, backend=backend)
    t = np.array([r["time"] for r in d.shape_log])
    out = []
    for tt, rm, th, phi, rp in ORIGINAL:
        r = d.shape_log[int(np.argmin(abs(t - tt)))]
        out.append(((1e9 / r["hmean"][0], rm), (r["theta"][0], th), (r["phi"][0], phi),
                    (r["rp"][0] * 1e9, rp)))
    return out


def test_formation_matches_original_numpy():
    for row in _trajectory("numpy"):
        for new, ref in row:
            assert abs(new - ref) <= 0.01 * abs(ref) + 1e-3, (new, ref)


def test_formation_matches_original_moose():
    try:
        import moose  # noqa: F401
    except ImportError:
        return
    for row in _trajectory("moose"):
        for new, ref in row:
            assert abs(new - ref) <= 0.01 * abs(ref) + 1e-3, (new, ref)


def test_merger_and_competition_v1():
    m = run_one("merger", 1.4, 0.8, paper="v1")
    assert m.n_merges >= 1 and len(m.shape_log[-1]["uid"]) == 1
    c = run_one("competition", 1.4, 2.0, paper="v1")
    N = c.shape_log[-1]["phitot"]
    assert len(N) == 2 and N[0] > 2 * N[1]          # earlier spine wins


# Revised paper (main @ d590f4f): Fig3/1_minute/CytConc_<c>_ns_1_spine_create_delay_0.0_
# spine_spacing_0.5{shapeTimes,hmean,theta,rp}.csv, i.e. the stored output of the original
# makeNewSpine.py with k_hat = 120 kT, k_agg = -100, threshold 0.1 uM.
# (t, rm nm, theta, rp nm)
REVISED = {
    0.4: [(3.0, 109, 1.100, 48), (10.1, 119, 1.500, 55), (30.1, 157, 1.500, 67), (59.1, 184, 1.500, 74)],
    0.8: [(3.0, 119, 1.500, 55), (10.1, 171, 1.500, 71), (30.1, 225, 1.500, 80), (59.1, 265, 1.500, 82)],
}


def test_formation_matches_revised_paper():
    for conc, ref in REVISED.items():
        d = run_one("formation", conc, 0.5, paper="v2")
        t = np.array([r["time"] for r in d.shape_log])
        for tt, rm, th, rp in ref:
            r = d.shape_log[int(np.argmin(abs(t - tt)))]
            assert abs(1e9 / r["hmean"][0] - rm) <= 0.02 * rm, (conc, tt, 1e9 / r["hmean"][0], rm)
            assert abs(r["theta"][0] - th) <= 0.01, (conc, tt, r["theta"][0], th)
            assert abs(r["rp"][0] * 1e9 - rp) <= 0.03 * rp + 1, (conc, tt, r["rp"][0] * 1e9, rp)


def test_paper_grids_match_run_scripts():
    PAPERS, tag_string = events.PAPERS, events.tag_string
    g1 = PAPERS["v2"]["grids"]["fig3_1min"]
    g3 = PAPERS["v2"]["grids"]["fig3_3min"]
    assert len(g1) == 163 and len(g3) == 63          # as in Fig3/README.md
    # file names must match what fig3.py looks for
    assert tag_string(0.4, 2, 25.0, 0.3) == "CytConc_0.0004_ns_2_spine_create_delay_25.0_spine_spacing_0.3"
    assert tag_string(0.8, 2, 5.0, 0.5) == "CytConc_0.0008_ns_2_spine_create_delay_5.0_spine_spacing_0.5"
    assert tag_string(0.1, 4, 2.0, 1.0) == "CytConc_0.0001_ns_4_spine_create_delay_2.0_spine_spacing_1.0"
