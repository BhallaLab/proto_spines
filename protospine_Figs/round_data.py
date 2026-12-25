# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Round the numbers in a figure's data tables to 6 significant figures, in place.

The data stored in this repository (FigN/data/) were rounded with this script
to keep the repository small; the full-precision output is on Zenodo (see
README.md). Six significant figures are far finer than anything plotted:
figures made from rounded and from full-precision data differ in under 0.1%
of pixels.

CSV files are rewritten with float_format %.6g; .npz arrays are stored as
float32 (compressed). Other files are left as they are.

Usage:  python3 round_data.py Fig1/data [Fig2/data ...]
"""
import glob
import os
import sys

import numpy as np
import pandas as pd


def round_dir(d):
    before = after = 0
    for f in sorted(glob.glob(os.path.join(d, "**", "*"), recursive=True)):
        if not os.path.isfile(f):
            continue
        before += os.path.getsize(f)
        if f.endswith(".csv"):
            pd.read_csv(f).to_csv(f, index=False, float_format="%.6g")
        elif f.endswith(".npz"):
            z = np.load(f)
            arrs = {k: (z[k].astype(np.float32) if z[k].dtype == np.float64 and z[k].ndim == 2 else z[k])
                    for k in z.files}
            np.savez_compressed(f, **arrs)
        after += os.path.getsize(f)
    print(f"{d}: {before / 1e6:.1f} -> {after / 1e6:.1f} MB")


if __name__ == "__main__":
    for d in sys.argv[1:]:
        round_dir(d)
