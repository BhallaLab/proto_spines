# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Tests of stochastic nucleation with an edge energy (nucleation.py, Dendrite.nucleate)."""
import importlib
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
PKG = os.path.basename(os.path.dirname(HERE))
energy = importlib.import_module(PKG + ".energy")
nucleation = importlib.import_module(PKG + ".nucleation")
events = importlib.import_module(PKG + ".events")
P = energy.PAPER_PARAMS["v2"]


def _model(eps=5.75):
    return nucleation.NucleationModel(P, nucleation.Nucleation(edge_kT=eps))


def test_driving_force_is_flat_patch_minimum():
    """dmu(c) shifts by kT ln(c) and agrees with the G(N) slope of NUCLEATION.md
    section 2 (-4.01 kT at 0.8 uM, a slightly curved cap) to within 0.15 kT."""
    m = _model()
    d08 = float(m.dmu(0.8e-3))
    assert abs(d08 - (-4.01)) < 0.15
    assert abs(float(m.dmu(0.4e-3)) - (d08 + np.log(2))) < 1e-9
    assert 0.4 < m.phi_flat < 0.55


def test_classical_nucleation_formulas():
    eps = 5.75
    m = _model(eps)
    c = 0.8e-3
    d = -float(m.dmu(c))
    Ns, dG, Z = (float(v) for v in m.critical(c))
    assert abs(Ns - np.pi * eps**2 / d**2) < 1e-9
    assert abs(dG - np.pi * eps**2 / d) < 1e-9
    assert m.nucleus_size(c) == int(np.ceil(Ns)) + 3


def test_rate_increases_with_conc_and_vanishes_without_driving_force():
    m = _model()
    c = np.array([0.1, 0.2, 0.4, 0.8, 1.4, 4.0]) * 1e-3
    j = m.rate_per_area(c)
    assert np.all(np.diff(j) > 0)
    assert float(m.rate_per_area(1e-12)) == 0.0          # |dmu| <= 0 at ~1 fM
    assert m.nucleus_size(1e-12) is None
    # lower edge energy -> faster
    assert float(_model(4.5).rate_per_area(0.8e-3)) > float(m.rate_per_area(0.8e-3))


def _total(d):
    return d.be.get("cytosol").sum() + d.be.get("membrane").sum()


def test_seeded_nucleus_conserves_irsp53_and_grows():
    d = events.run_one("formation", 0.8, 0.5, paper="v2", runtime=5.0)
    tot0 = 0.8e-3 * energy.NA * d.be.vox_vol * d.be.n_vox
    assert abs(_total(d) - tot0) < 1e-9 * tot0
    ok = [r for r in d.nucleation_log if r["ok"]]
    assert len(ok) == 1 and ok[0]["kind"] == "seed"
    assert d.shape_log[-1]["phitot"][0] > 10 * ok[0]["n"]      # grew well past the nucleus


def test_stochastic_nucleation_reproducible_and_rate_dependent():
    run = lambda eps, seed: events.run_one("stochastic", 0.8, 0.0, paper="v2", runtime=2.0,
                                           edge_kT=eps, rng_seed=seed)
    a, b = run(4.5, 7), run(4.5, 7)
    ta = [(r["time"], r["location"]) for r in a.nucleation_log]
    assert ta and ta == [(r["time"], r["location"]) for r in b.nucleation_log]
    assert all(r["kind"] == "stochastic" for r in a.nucleation_log)
    assert not run(8.0, 7).nucleation_log                         # barrier ~45 kT: nothing in 2 s
    tot0 = 0.8e-3 * energy.NA * a.be.vox_vol * a.be.n_vox
    assert abs(_total(a) - tot0) < 1e-9 * tot0


def test_nuclei_at_distinct_positions():
    """Exclusion around existing domes keeps nuclei from stacking in one voxel."""
    d = events.run_one("stochastic", 0.8, 0.0, paper="v2", runtime=3.0, edge_kT=4.5, rng_seed=3)
    ok = [r for r in d.nucleation_log if r["ok"]]
    xs = sorted(r["location"] for r in ok)
    assert all(b - a > 20e-9 for a, b in zip(xs, xs[1:]))


# ---------------------------------------------------------------- existence rule
dendrite = importlib.import_module(PKG + ".dendrite")


def _dendrite(c_uM):
    be = events.make_backend("numpy", 20e-6, c_uM * 1e-3, 0.4e-12, 1e-3)
    return dendrite.Dendrite(be, P, threshold=1e-4)


def _set_dome(d, N, cyt_uM=None, width_vox=1):
    """Replace the membrane under the first spine by N dimers over width_vox voxels."""
    be = d.be
    i = int(d.spines[0].location // be.diffL)
    m = np.zeros(be.n_vox)
    m[i - width_vox // 2: i - width_vox // 2 + width_vox] = N / width_vox
    be.set("membrane", m)
    if cyt_uM is not None:
        be.set("cytosol", np.full(be.n_vox, cyt_uM * 1e-3 * energy.NA * be.vox_vol))


def test_floor_dissolves_subdimer_dome_and_conserves_mass():
    d = _dendrite(0.8)
    d.nucleate(10e-6)
    _set_dome(d, 0.5)
    tot = _total(d)
    d.update_shapes()
    assert d.spines == [] and d.dissolution_log[-1]["reason"] == "floor"
    assert abs(_total(d) - tot) < 1e-9 * tot


def test_flat_patch_below_critical_size_dissolves():
    m = _model()
    n_star = float(m.critical(0.4e-3)[0])          # about 9 dimers at 0.4 uM
    for N, survives in ((0.5 * n_star, False), (1.5 * n_star, True)):
        d = _dendrite(0.4)
        d.nucleate(10e-6)
        _set_dome(d, N)
        d.update_shapes()
        assert (len(d.spines) == 1) is survives, (N, n_star, d.dissolution_log)
        if not survives:
            assert d.dissolution_log[-1]["reason"] == "subcritical"


def test_curved_dome_survives_where_flat_patch_cannot():
    """At c_far = 8 nM a flat patch has no driving force (N* infinite), but a
    1000-dimer dome is still stable (its own c* is ~6 nM): it must be kept."""
    d = _dendrite(0.8)
    d.nucleate(10e-6)
    _set_dome(d, 1000.0, cyt_uM=0.008, width_vox=15)
    assert not np.isfinite(float(_model().critical(8e-6)[0]))
    d.update_shapes()
    assert len(d.spines) == 1 and d.spines[0].theta > 0.1


def test_decaying_dome_dissolves_before_reaching_one_dimer():
    d = _dendrite(0.8)
    d.seeds = [dendrite.SpineSeed(0.5, 10e-6)]
    d.run(3.0)
    assert len(d.spines) == 1
    be = d.be
    be.set("cytosol", np.zeros(be.n_vox))          # supply stops
    d.turnover = dendrite.Turnover(k71=1.0)
    d._apply_turnover()
    d.run(8.0)                                      # dissolves at ~5.3 s, at ~70 dimers
    assert d.spines == []
    last = d.dissolution_log[-1]
    assert last["reason"] == "subcritical" and last["N"] >= 1.0


def test_preformed_seed_has_given_size_and_conserves_irsp53():
    d = events.run_one(None, 0.8, 0.0, ns=1, delay=0.0, runtime=1.2, dt=5e-3,
                       khat=40.0, k_agg=-40.0, seed_n=2000.0)
    tot0 = 0.8e-3 * energy.NA * d.be.vox_vol * d.be.n_vox
    assert abs(_total(d) - tot0) < 1e-9 * tot0
    ok = [r for r in d.nucleation_log if r["ok"]]
    assert len(ok) == 1 and ok[0]["kind"] == "preformed" and ok[0]["n"] == 2000.0
    assert 2000.0 <= d.shape_log[0]["phitot"][0] < 2400.0     # grows from there at 0.8 uM


def test_merge_keeps_the_bound_dimers_of_both_domes():
    """Two domes grow until their saddles overlap (about 25.7 s) and merge into
    one holding both counts (Fig 2 panel D settings)."""
    d = events.run_one(None, 0.8, 0.5, ns=2, delay=5.0, runtime=27.0, dt=5e-3,
                       khat=40.0, k_agg=-40.0)
    assert d.n_merges >= 1
    log = d.shape_log
    i = next(k for k in range(1, len(log)) if len(log[k]["uid"]) == 1 and len(log[k - 1]["uid"]) == 2)
    before, after = sum(log[i - 1]["phitot"]), log[i]["phitot"][0]
    assert abs(after - before) < 0.05 * before


def test_touching_domes_keep_their_dimers():
    """Two domes whose bound regions touch become one run without passing
    through the merge step (0.4 uM, 0.3 um, 10 s, k_agg -60): the new dome
    holds both counts."""
    d = events.run_one(None, 0.4, 0.3, ns=2, delay=10.0, runtime=18.5, dt=5e-3,
                       khat=40.0, k_agg=-60.0)
    log = d.shape_log
    i = next(k for k in range(1, len(log)) if len(log[k]["uid"]) == 1 and len(log[k - 1]["uid"]) == 2)
    before, after = sum(log[i - 1]["phitot"]), log[i]["phitot"][0]
    assert abs(after - before) < 0.05 * before
