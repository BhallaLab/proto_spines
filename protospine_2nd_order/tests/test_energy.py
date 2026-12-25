# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Consistency tests for the second-order (per-dimer) energy and binding rate.

These replace the regression against the published totalEnergy.py: this model
deliberately differs from it (single ideal-entropy term, one temperature).
The published model and its regression tests are in ../protospine_1st_order.

Run from proto_spines/:  python3 -m pytest <pkg>/tests -q
"""
import importlib
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, REPO)
PKG = os.path.basename(os.path.dirname(HERE))
_energy = importlib.import_module(PKG + ".energy")
EnergyParams, ProtoSpine, PAPER_PARAMS = _energy.EnergyParams, _energy.ProtoSpine, _energy.PAPER_PARAMS
mu_dome, mu_modifier, NA = _energy.mu_dome, _energy.mu_modifier, _energy.NA

PARAM_SETS = [PAPER_PARAMS["v1"], PAPER_PARAMS["v2"]]


def random_spines(P, n=50, seed=2):
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n:
        th, rm, rp = rng.uniform(0.05, 1.4), rng.uniform(50e-9, 2e-6), rng.uniform(10e-9, 1e-6)
        N, conc = rng.uniform(50, 6000), rng.uniform(1e-4, 3e-3)
        s = ProtoSpine(location=5e-6, params=P, phitot=N, theta=th, rm=rm, rp=rp, conc=conc)
        if 0.001 < s.phi < 0.999:
            out.append(s)
    return out


def test_chem_potential_is_dE_dN():
    for P in PARAM_SETS:
        for s in random_spines(P):
            h = 1e-4 * s.phitot
            dEdN = (s.total_energy(s.phitot + h) - s.total_energy(s.phitot - h)) / (2 * h)
            assert abs(dEdN - s.chem_potential() / P.KBT) < 1e-4, (dEdN, s.chem_potential() / P.KBT)


def test_ideal_entropy_counted_once():
    """dE/dN contains kT ln(phitot) exactly once (no second copy via memConc)."""
    for P in PARAM_SETS:
        for s in random_spines(P, 10):
            # dE/dN minus the modifier (everything except mass action's term) must be
            # exactly kT ln(memConc/conc) = kT [ln(phi) + ln(c_sat/conc)]
            mu = s.chem_potential() / P.KBT
            rest = (mu_modifier(P, s.H, s.phi) - P.mu0) / P.KBT
            ideal = mu - rest - P.mu0 / P.KBT
            expect = np.log(s.phi) + np.log(P.c_sat / s.conc)     # = ln(memConc / conc)
            assert abs(ideal - expect) < 1e-9
            assert abs(np.log(s.mem_conc / s.conc) - expect) < 1e-9


def test_steady_state_is_energy_minimum():
    """Mass action with Kf = binding_rate() stops exactly where dE/dN = 0."""
    for P in PARAM_SETS:
        for s in random_spines(P, 20):
            n_vox, V = 7, np.pi * 0.25e-12 * 20e-9          # 1 um dendrite, 20 nm voxels
            kb = 40.0
            kf = s.binding_rate(kb, n_vox, V)
            v_mem = s.area * P.thickness / n_vox
            # bulk conc that this dome's membrane content is in equilibrium with
            m_vox = s.mem_conc * v_mem / V                  # voxel-volume concentration
            c_eq = m_vox * kb / kf
            s.conc = c_eq
            assert abs(s.chem_potential() / P.KBT) < 1e-9


def test_modifier_finite_as_phi_to_zero():
    for P in PARAM_SETS:
        a = mu_modifier(P, 1e6, 1e-12) / P.KBT
        b = mu_modifier(P, 1e6, 1e-9) / P.KBT
        assert np.isfinite(a) and abs(a - b) < 1e-5


def test_rate_mismatch_uses_H_minus_Cp():
    P = PAPER_PARAMS["v2"]
    for phi in (0.1, 0.4, 0.8):
        no_mis = mu_dome(P, P.Cp, phi)       # H = Cp: no mismatch penalty
        assert abs(no_mis - (P.kentropy * np.log(phi / (1 - phi))
                             + P.KBT * (1 + P.k_agg * phi + 3 * P.kagg2 * phi**2))) < 1e-30


def test_optimizer_finds_minimum():
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng(3)
    for P in PARAM_SETS:
        for N in (300, 1000, 3000):
            s = ProtoSpine(location=5e-6, params=P)
            s.optimize(N, 0.5e-3, warm=False)
            assert 0.2 <= s.phi <= 1.0
            for _ in range(2000):        # random feasible shapes on the same branch
                phi, th, rp = rng.uniform(0.2, 0.999), rng.uniform(0.01, 1.5), rng.uniform(0.001, 5.0)
                e = s._obj(np.array([phi, th, rp]), N, 0.5e-3)
                assert s.energy_kT <= e + 1e-6 * abs(e) + 1e-6
