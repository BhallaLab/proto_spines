"""Driver regression against the original source_codes_Fig3/makeNewSpine.py.

Reference values come from running the original code (MOOSE 4, acc49 model,
chemTurnOff=True) with
    --ns 1 --kagg -60 --mu0 -4.5 --cytD 0.4 --dummy_spine_spacing 0.55
    --cyt_conc 0.0014 --spine_create_delay 0      (runtime cut to 10 s)
which took 10 min 17 s wall-clock.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
from protospine.events import run_one  # noqa: E402

# t, rm (nm), theta, phi, rp (nm) from the original run's CSV output
ORIGINAL = [
    (3.05, 744, 0.318, 0.411, 136),
    (4.05, 679, 0.382, 0.412, 132),
    (6.05, 635, 0.461, 0.412, 125),
    (8.05, 621, 0.511, 0.413, 120),
    (9.85, 616, 0.544, 0.413, 116),
]


def _trajectory(backend):
    d = run_one("formation", 1.4, 0.55, runtime=10.0, backend=backend)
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


def test_merger_and_competition():
    m = run_one("merger", 1.4, 0.8)
    assert m.n_merges >= 1 and len(m.shape_log[-1]["uid"]) == 1
    c = run_one("competition", 1.4, 2.0)
    N = c.shape_log[-1]["phitot"]
    assert len(N) == 2 and N[0] > 2 * N[1]          # earlier spine wins
