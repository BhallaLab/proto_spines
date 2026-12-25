# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Parameter set of Figs 1-3 and 5 (the second-order model).

k-hat 80 kT, mu0 -6.0 kcal/mol.

A first choice, k-hat 40 kT and mu0 -4.5 kcal/mol, made domes curve only at
~700 dimers; Fig 5 needs domes of 300-1000 dimers. Doubling k-hat (the
curvature-mismatch rigidity) makes domes curve at a few hundred dimers. k-hat
also raises the cost of a flat patch by ~0.0625 k-hat kT per dimer (the
mismatch at the dendrite's curvature), which would raise the nucleation
threshold ~12-fold; mu0 1.5 kcal/mol (2.5 kT) stronger cancels that. mu0
enters the energy as N mu0 only, so it does not change the shape at a given N.
"""
KHAT = 80.0          # kT, Figs 2, 3 and 5 (Fig 1 scans a grid)
MU0 = -6.0           # kcal/mol
