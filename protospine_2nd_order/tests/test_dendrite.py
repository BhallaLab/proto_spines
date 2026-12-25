# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Driver checks for the second-order model.

The trajectory regressions against the published code live in
../protospine_1st_order/tests; this model differs from it by design.
"""
import importlib
import os
import sys

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
PKG = os.path.basename(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # protospine_1st_order or protospine_2nd_order
events = importlib.import_module(PKG + ".events")
run_one = events.run_one


def test_formation_gives_one_dome():
    d = run_one("formation", 0.8, 0.5, paper="v2", runtime=10.0)
    last = d.shape_log[-1]
    assert len(last["uid"]) == 1
    assert 0.2 <= last["phi"][0] < 1.0 and last["phitot"][0] > 0
    assert all(np.isfinite(v[0]) for k, v in last.items() if k in ("hmean", "theta", "rp", "energy"))


def test_paper_grids_match_run_scripts():
    PAPERS, tag_string = events.PAPERS, events.tag_string
    g1 = PAPERS["v2"]["grids"]["fig3_1min"]
    g3 = PAPERS["v2"]["grids"]["fig3_3min"]
    assert len(g1) == 163 and len(g3) == 63          # as in Fig3/README.md
    # file names must match what fig3.py looks for
    assert tag_string(0.4, 2, 25.0, 0.3) == "CytConc_0.0004_ns_2_spine_create_delay_25.0_spine_spacing_0.3"
    assert tag_string(0.8, 2, 5.0, 0.5) == "CytConc_0.0008_ns_2_spine_create_delay_5.0_spine_spacing_0.5"
    assert tag_string(0.1, 4, 2.0, 1.0) == "CytConc_0.0001_ns_4_spine_create_delay_2.0_spine_spacing_1.0"
