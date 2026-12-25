"""Regression tests: the ProtoSpine energy must equal the original totalEnergy.py.

Run from proto_spines/:  python3 -m pytest <pkg>/tests -q   (or python3 <pkg>/tests/test_energy.py)
"""
import contextlib
import importlib
import io
import os
import sys
import types
import time
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, REPO)
PKG = os.path.basename(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # protospine_1st_order or protospine_2nd_order
_energy = importlib.import_module(PKG + ".energy")
EnergyParams, ProtoSpine = _energy.EnergyParams, _energy.ProtoSpine
total_energy_kT, NA = _energy.total_energy_kT, _energy.NA

KAGG, MU0 = -60.0, -4.5


def load_original_fig3():
    tag = types.ModuleType("tag")
    tag.bigDia = tag.smallDia = 1.0
    tag.Length = 20
    tag.mu0_exp, tag.k_agg, tag.k_agg2 = MU0, KAGG, -KAGG / 2
    sys.modules["tag"] = tag
    sys.modules.setdefault("dendShape", types.ModuleType("dendShape"))
    import matplotlib
    matplotlib.use("Agg")
    ns = {"__name__": "TE"}
    src = open(os.path.join(REPO, "old_model", "first_submission", "source_codes_Fig3", "totalEnergy.py")).read()
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(src, "totalEnergy.py", "exec"), ns)
    return ns


def random_points(n=500, seed=2):
    rng = np.random.default_rng(seed)
    pts = []
    while len(pts) < n:
        x = np.array([rng.uniform(0.02, 1.5), rng.uniform(0.05, 1.4), rng.uniform(0.01, 1.0)])
        phitot = rng.uniform(50, 6000)
        conc = rng.uniform(2e-4, 3e-3)
        area = 2 * np.pi * (x[0] * 1e-6 / x[1]) ** 2 * (1 - np.cos(x[1]))
        if 0.001 < phitot / (area / 50e-18) < 0.999:
            pts.append((x, phitot, conc))
    return pts


def test_energy_matches_original():
    TE = load_original_fig3()
    P = EnergyParams(k_agg=KAGG, mu0_kcal=MU0)
    for x, phitot, conc in random_points():
        ref = TE["total_energy"](x, phitot, conc)
        al, th, rp = x[0] * 1e-6, x[1], x[2] * 1e-6
        new = total_energy_kT(P, al / th, th, rp, phitot, conc)
        assert abs(new - ref) <= 1e-9 * max(1.0, abs(ref)), (x, phitot, conc, ref, new)


def test_thermo_potential_is_dE_dN():
    P = EnergyParams(k_agg=KAGG, mu0_kcal=MU0)
    for x, phitot, conc in random_points(50):
        s = ProtoSpine(location=5e-6, params=P, phitot=phitot, theta=x[1],
                       rm=x[0] * 1e-6 / x[1], rp=x[2] * 1e-6, conc=conc)
        h = 1e-4 * phitot
        dEdN = (s.total_energy(phitot + h) - s.total_energy(phitot - h)) / (2 * h)
        assert abs(dEdN - s.chem_potential("thermo") / P.KBT) < 1e-4


def test_optimizer_not_worse_than_legacy():
    warnings.filterwarnings("ignore")
    P = EnergyParams(k_agg=KAGG, mu0_kcal=MU0)
    rows = []
    for phitot in (200, 500, 1000, 2000, 4000):
        for conc in (0.6e-3, 1.4e-3):
            a = ProtoSpine(location=5e-6, params=P)
            t = time.perf_counter()
            a.optimize(phitot, conc, warm=False)
            t_new = time.perf_counter() - t
            b = ProtoSpine(location=5e-6, params=P)
            t = time.perf_counter()
            b.optimize_legacy(phitot, conc, seed=1)
            t_old = time.perf_counter() - t
            rows.append((phitot, conc, a.energy_kT, b.energy_kT, t_new, t_old, a, b))
            # new optimiser must find an equal or lower minimum on the same branch
            assert a.energy_kT <= b.energy_kT + 1e-3 * abs(b.energy_kT) + 0.5, rows[-1][:4]
            assert 0.2 <= a.phi <= 1.0
    return rows


if __name__ == "__main__":
    test_energy_matches_original()
    print("energy matches original totalEnergy.py: OK")
    test_thermo_potential_is_dE_dN()
    print("thermo potential == dE/dN: OK")
    rows = test_optimizer_not_worse_than_legacy()
    print(f"{'N':>6} {'c(uM)':>6} {'E_new':>10} {'E_legacy':>10} {'t_new':>7} {'t_old':>7}  shape(new) / shape(legacy)")
    for N, c, en, eo, tn, to, a, b in rows:
        print(f"{N:6.0f} {c*1e3:6.2f} {en:10.2f} {eo:10.2f} {tn:7.3f} {to:7.3f}  "
              f"rm={a.rm*1e9:5.0f} th={a.theta:.3f} rp={a.rp*1e9:4.0f} phi={a.phi:.2f} / "
              f"rm={b.rm*1e9:5.0f} th={b.theta:.3f} rp={b.rp*1e9:4.0f} phi={b.phi:.2f}")
