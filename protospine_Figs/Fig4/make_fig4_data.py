#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Fig 4 data: the synaptic signalling chemistry after glutamate release.

The model is built with jardesigner and run in MOOSE. There is no dome and no
membrane mechanics in this figure. The cell is a ball-and-stick: a passive
10 um soma and a 10 um x 1 um dendrite with glutamate (glu) and NMDA receptors
and a Ca_conc pool; on the dendrite, the kinetic model IRSp53_activation.g,
whose Ca follows Ca_conc through an adaptor. Two versions (--model):

  single   cell_model_1vox.json: the dendrite is one compartment and one
           chemical voxel, driven by the glutamate time course directly under
           the release site. Fig 4 panels C-F. Data in data/.
  spatial  cell_model.json: 50 compartments and voxels of 0.2 um; each
           compartment gets the glutamate at its centre. For Fig 5.
           Data in data/spatial/.

Glutamate released at height Y_POS above the middle of the dendrite (X_RELEASE)
reaches it with the analytical 3-D diffusion profile of the paper (Eq. S36);
a StimulusTable per compartment drives its glu and NMDA activation. Five runs:

  Ca            panel C      1 pulse (8000 molecules), 3 s
  CaMKII        (dendritic)  45 pulses at 0.5 Hz (32000 molecules each), 250 s;
                             peak Ca 1.6 uM. Not in the figure; used by
                             plot_translocation.py for comparison
  CaMKII_spine  panel D      as CaMKII, with the NMDA Gbar x6.65 for the 10 uM
                             Ca peak of a spine (the panel D experiment was in
                             spines; see plot_fig4.py)
  Rac           panel F      30 pulses at 0.5 Hz, 540 s (first pulse at 15 s),
                             after SETTLE s without input
  Rac_spine     panel E      as Rac, with the NMDA Gbar x6.65 (10 uM Ca) and
                             PP1 kcat /5 on CaMKII (CaMKII at the PSD)

Each writes fig4_<run>.csv: time (s) and, for Ca, CaMKII_thr286,
tot_CaM_CaMKII, tot_act_CaMKII, Rac_GTP, IRSp53_active and the
other CaMKII forms (CaMKII, CaMKII_CaM, CaMKII_thr286_p_CaM, CaMKII_p_p_p,
CaMK_thr306) and the free calmodulin forms (CaM, CaM_TR2_Ca2, CaM_Ca3, CaM_Ca4), the
largest number of molecules in any voxel and, in the columns <name>_mid, the
number in the middle voxel (the release site), recorded every REC_DT[run].
In the single-voxel model the two are the same.

The paper runs used the first-order spine driver (makeNewSpine.py, rdesigneur)
with acc49_IR_v4_high_RT.g. No dome formed in them, so its membrane part
played no role; those of its settings that touched the chemistry are kept
here (CYT_CONC, DIMER_N).

The kinetic model (20 Dec 2026). IRSp53_activation.g is acc49_IR_v4_high_RT.g
with the run-time settings of the paper and of Fig 5 written in:
  - groups CaMKII_gr (with PP1_active), CaM_gr (with Ca) and IRSp53_gr;
    cytosol renamed IRSp53_active and IRSp53_dimer IRSp53_inactive
  - Rac_Rev_Reac (Kf 0.5) and Tiam_Rev_Reac (Kf 1.0) one-way (Kb 0; the
    paper runs set Kb 1e-5, the old .g 0.2); Rac_ and Tiam_Metab_Reac off
  - the five PP1 dephosphorylations of CaMKII at kcat x5 (Km kept), and the
    CaM off-rates of CaMKII_bind_CaM and CaMK_thr286_bind_CaM x5: active
    CaMKII decays with tau ~15 s instead of ~96 s
  - the diffusion constants (previously set here from prot_wt.xml, kept
    for reference; the rule is in the .g file's header)
  - IRSp53_inactive 2 uM (Fig 4 sets DIMER_N after reinit)
Fig 4 data made before 20 Dec 2026 used the old .g with the slow CaMKII.

Usage:
  python3 make_fig4_data.py                     # Fig 4: the five runs, single voxel
  python3 make_fig4_data.py --model spatial     # the spatial version
  python3 make_fig4_data.py --only Ca           # one run
"""
import argparse
import json
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MODELS = {"single": "cell_model_1vox.json",     # Fig 4 panels C-F
          "spatial": "cell_model.json"}          # along the dendrite, for Fig 5


def model_spec(model="single"):
    """The jardesigner model, with the kinetic model's path made absolute."""
    with open(os.path.join(HERE, MODELS[model])) as f:
        spec = json.load(f)
    for cp in spec["chemProto"]:
        cp["source"] = os.path.join(HERE, cp["source"])
    return spec


def geometry(spec):
    """(number of dendrite compartments, their length (m), their centres (m))."""
    n = spec["cellProto"]["dendNumSeg"]
    dx = spec["cellProto"]["dendLen"] / n
    return n, dx, (np.arange(n) + 0.5) * dx


LENGTH = model_spec()["cellProto"]["dendLen"]   # m, dendrite (both models)
X_RELEASE = LENGTH / 2                        # m, release site (5 um, as in the paper runs);
                                              # the single compartment's centre
GLU_AREA = (0.1e-6) ** 2  # m^2, release patch: the paper's elec_dx * deltaY at its 0.1 um
                          # compartments, fixed so the input does not depend on DX
GLU_DT = 1e-4             # s, glutamate table step: the input peaks ~0.2 ms after a release
Y_POS = 0.5e-6          # m, release height above the dendrite
ECD = 0.3e-12           # m^2/s, glutamate diffusion (the formula below scales it by 1e3)
CYT_CONC = 1e-4         # mM, initial IRSp53_active
DIMER_N = 6000.0        # IRSp53_inactive molecules in the dendrite (phi_entire)
# paths of the kinetic model's pools and reactions, under kinetics/
CA = "CaM_gr/Ca"
IRSP53_ACTIVE = "IRSp53_gr/IRSp53_active"
IRSP53_INACTIVE = "IRSp53_gr/IRSp53_inactive"

SETTLE = 1000.0          # s, run without input before the recording (Rac runs)
# source: glutamate molecules per release; first: time of the first pulse;
# rec_dt: recording interval
RUNS = {
    "Ca":     dict(runtime=3.0, n_pulses=1, freq=1.0, first=0.5, source=8000.0, rec_dt=0.001),
    "CaMKII": dict(runtime=250.0, n_pulses=45, freq=0.5, first=0.5, source=32000.0, rec_dt=0.2),
    "Rac":    dict(runtime=540.0, n_pulses=30, freq=0.5, first=15.0, source=32000.0, rec_dt=0.2,
                   settle=SETTLE),
}
# CaMKII_spine: the CaMKII run with Ca at spine levels. The panel D data are
# from spines, where Ca reaches ~10 uM; nmda_scale multiplies the NMDA Gbar so
# that the peak Ca of the first pulses is 10.0 uM (it is 1.6 uM at scale 1).
RUNS["CaMKII_spine"] = dict(RUNS["CaMKII"], nmda_scale=6.65)
# Rac_spine: Rac in a spine (panel E; the data are from single spines,
# Hedrick et al. 2016, Fig 1d). Two spine differences from the dendrite: Ca
# reaches ~10 uM (nmda_scale as CaMKII_spine), and CaMKII translocated to the
# PSD sees less dephosphorylation (pp1_scale multiplies the kcat of the five
# PP1 dephosphorylations of CaMKII, Km kept, on top of the .g file). With PP1
# /5 resting active CaMKII rises to ~7% over ~1000 s, hence the settle period.
# Rac (dendrite, the model's conditions) is panel F.
RUNS["Rac_spine"] = dict(RUNS["Rac"], nmda_scale=6.65, pp1_scale=0.2)
CAMK_PP1_ENZ = ("Deph_thr286", "Deph_thr305", "Deph_thr306", "Deph_thr286c", "Deph_thr286b")
RECORD = {"Ca": CA, "CaMKII_thr286": "CaMKII_gr/CaMKII_thr286",
          "tot_CaM_CaMKII": "CaMKII_gr/tot_CaM_CaMKII",
          "tot_act_CaMKII": "CaMKII_gr/tot_act_CaMKII",
          "Rac_GTP": "IRSp53_gr/Rac_GTP", "IRSp53_active": IRSP53_ACTIVE,
          # the other CaMKII forms of the .g file (CaMKII_thr286 is above)
          "CaMKII": "CaMKII_gr/CaMKII",                         # basal
          "CaMKII_CaM": "CaMKII_gr/CaMKII_CaM",
          "CaMKII_thr286_p_CaM": "CaMKII_gr/CaMKII_thr286_p_CaM",
          "CaMKII_p_p_p": "CaMKII_gr/CaMKII_p_p_p",             # thr286 + thr305
          "CaMK_thr306": "CaMKII_gr/CaMK_thr306",
          # calmodulin not bound to CaMKII
          "CaM": "CaM_gr/CaM", "CaM_TR2_Ca2": "CaM_gr/CaM_TR2_Ca2", "CaM_Ca3": "CaM_gr/CaM_Ca3",
          "CaM_Ca4": "CaM_gr/CaM_Ca4"}


def glutamate(run, x, tmax=None):
    """Glutamate activation at positions x (m), one row per position and one
    column per GLU_DT from t = 0, as in the paper code: for each pulse at t_p,
    for t > t_p,
      GLU_AREA * source / (4 pi D t') * exp(-(x - X_RELEASE)^2 / (4 D t'))
                                      * exp(-Y_POS^2 / (4 D t')),   t' = t - t_p,
    D = 1e3 ECD; zero from 2 s after the last pulse, where the table ends.
    tmax (s), if given, ends the table earlier. The pulses are whole numbers of
    GLU_DT apart, so one kernel is computed and added at each."""
    r = RUNS[run]
    pulses = r["first"] + np.arange(r["n_pulses"]) / r["freq"]
    t_end = pulses[-1] + 2.0 if tmax is None else min(tmax, pulses[-1] + 2.0)
    n = int(round(t_end / GLU_DT)) + 1                 # last entry: t_end, and zero
    t = np.arange(n) * GLU_DT
    D = ECD * 1e3
    start = np.searchsorted(t, pulses, side="right")  # first entry after each pulse
    start = start[start < n - 1]
    g = np.zeros((len(x), n))
    if len(start) == 0:
        return g
    end = n - 1                                       # the last entry stays zero
    dt = t[start[0]:end] - pulses[0]
    dx2 = (np.asarray(x)[:, None] - X_RELEASE) ** 2
    kern = (GLU_AREA * r["source"] / (4 * np.pi * D * dt)
            * np.exp(-(Y_POS ** 2 + dx2) / (4 * D * dt)))
    for s0 in start:
        g[:, s0:end] += kern[:, :end - s0]
    return g


def add_glutamate(moose, run, spec, tmax=None, t0=0.0):
    """One StimulusTable per dendrite compartment, playing glutamate() at the
    compartment's centre into its glu and NMDA activation. With one
    compartment the centre is X_RELEASE: the time course under the release.
    The tables start at simulation time t0."""
    n, dx, x = geometry(spec)
    compts = [moose.element(f"/model/elec/dend{i}") for i in range(n)]
    g = glutamate(run, x, tmax)
    for c, row in zip(compts, g):
        tab = moose.StimulusTable(c.path + "/glu/tab")
        moose.connect(tab, "output", c.path + "/glu", "activation")
        moose.connect(tab, "output", c.path + "/NMDA", "activation")
        tab.vector = row
        tab.startTime = t0
        tab.stopTime = t0 + (len(row) - 1) * GLU_DT   # entry i at t0 + i * GLU_DT; 0 after the end
        tab.stepSize = 0                          # look up by the current time


def run_one(run, outdir, model="single"):
    import moose
    import jardesigner.jardesigner as jd
    import pandas as pd
    r = RUNS[run]
    spec = model_spec(model)
    for cd in spec["chanDistrib"]:
        if cd["proto"] == "NMDA":
            cd["Gbar"] = str(float(cd["Gbar"]) * r.get("nmda_scale", 1.0))
    n_seg = geometry(spec)[0]
    rdes = jd.JarDesigner(jsonData=spec)           # builds the protos in /library
    lib = "/library/cm/kinetics/"
    moose.element(lib + IRSP53_ACTIVE).concInit = CYT_CONC
    if r.get("pp1_scale", 1.0) != 1.0:
        for name in CAMK_PP1_ENZ:
            e = moose.element(lib + "CaMKII_gr/PP1_active/" + name)
            km = e.Km
            e.kcat = e.kcat * r["pp1_scale"]
            e.Km = km
    if not rdes.buildModel("/model"):
        sys.exit(f"{run}: model build failed")
    settle = r.get("settle", 0.0)
    add_glutamate(moose, run, spec, t0=settle)
    moose.reinit()
    chem = "/model/chem/kinetics/"
    nvox = len(moose.vec(chem + IRSP53_INACTIVE))
    assert nvox == n_seg, f"{nvox} chemical voxels for {n_seg} compartments"
    moose.vec(chem + IRSP53_INACTIVE).n = DIMER_N / nvox   # after reinit, as in the paper runs
    if settle:
        moose.start(settle)                            # no input; time 0 of the record is its end
    mid = nvox // 2                                    # the voxel at the release site
    rows = []
    def record(t):                       # largest value over the voxels, then the middle voxel
        v = [moose.vec(chem + p).n for p in RECORD.values()]
        rows.append([t] + [np.max(x) for x in v] + [x[mid] for x in v])
    record(0.0)
    n = int(round(r["runtime"] / r["rec_dt"]))
    for i in range(n):
        moose.start(r["rec_dt"])
        record((i + 1) * r["rec_dt"])
    df = pd.DataFrame(rows, columns=["time"] + list(RECORD) + [k + "_mid" for k in RECORD])
    df.to_csv(os.path.join(outdir, f"fig4_{run}.csv"), index=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--model", choices=list(MODELS), default="single")
    ap.add_argument("--only", choices=list(RUNS), help="one run (in this process)")
    ap.add_argument("--data", help="output folder (default data/, or data/spatial/)")
    a = ap.parse_args()
    data = a.data or os.path.join(HERE, "data", *(["spatial"] if a.model == "spatial" else []))
    os.makedirs(data, exist_ok=True)
    if a.only:
        t0 = time.time()
        run_one(a.only, data, a.model)
        print(f"{a.only} ({a.model}): {time.time() - t0:.0f} s")
        return
    # each run in its own process: MOOSE keeps one model per process
    procs = [subprocess.Popen([sys.executable, __file__, "--model", a.model, "--only", run,
                               "--data", data]) for run in RUNS]
    sys.exit(max(p.wait() for p in procs))


if __name__ == "__main__":
    main()
