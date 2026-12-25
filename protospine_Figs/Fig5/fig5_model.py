#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Fig 5 model: proto-spines on a dendrite driven by synaptic input.

Three parts, run together in MOOSE:
  electrical  a ball-and-stick cell built by jardesigner (cell_model.json):
              a 50 um x 1 um dendrite with glu and NMDA receptors and a
              Ca_conc pool in every compartment. Glutamate released above the
              dendrite reaches each compartment with the analytical 3-D
              diffusion profile of the paper (Eq. S36), as in Fig 4.
  chemical    the kinetic model IRSp53_activation.g (Fig4/make_fig4_data.py
              lists what it holds) in every voxel of the dendrite; Ca follows
              Ca_conc through an adaptor; Ca -> CaMKII -> Tiam/Rac ->
              IRSp53_active (the driver's 'cytosol').
  mechanical  protospine_2nd_order.Dendrite: activated IRSp53 binds the
              membrane (cytosol -> membrane, rate from the dome energy), domes
              nucleate, grow, merge, compete through the shared bulk and are
              dissolved by the existence rule.

JarRD is a backend for protospine_2nd_order.Dendrite with the interface of
its MooseRD (get/set/set_rate/advance): the driver's pools and reactions
(membrane, bind, unbind, ...) are added to the kinetic model before
jardesigner builds it, with the driver's 'cytosol' and 'inactive' mapped onto
the kinetic model's IRSp53_active and IRSp53_inactive.

Glutamate: one StimulusTable per compartment drives its glu and NMDA
activation. A 200 s table at GLU_DT for every compartment would take GBs, so
the tables are refilled every simulated second (GluInput), each holding the
next second, with the contributions of all pulses in the KERNEL_T before it.

Stimulus patterns (bursts of 4 pulses at 100 Hz):
  uniform_pattern  panels B-I (run_fig5.py --rate-um > 0): synapses along the
                   whole dendrite at the same rate per um; correlated in the
                   20-30 um zone (correlated-with-jitter: each synapse joins
                   each shared event with probability --corr-p, jittered by
                   --jitter), independent Poisson elsewhere
  prepair_pattern  panel A: a preformed spine at site 1 (optionally with its
                   own bursts) and nb bursts at freq Hz at site 2, `spacing` away
  main_pattern, pair_pattern  the first submission's patterns (tag.py /
                   poisson_time.py), kept for comparison

The module constants below are the defaults of run_fig5.py; the production
runs set every model option explicitly (make_screen.py, make_pairA_screen.py).

run() writes a heartbeat line to the log every simulated second.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "Fig4"))

import make_fig4_data as F4                      # noqa: E402  (pool paths, ECD, GLU_AREA)

NA = 6.022140e23
LENGTH = 50e-6          # m
DIA = 1e-6              # m
ELEC_DX = 0.2e-6        # m, electrical compartment
CHEM_DX = 0.2e-6        # m, chemical voxel (diffusionLength)
CHEM_DT = 1e-3          # s, chemDt = diffDt
GLU_DT = 1e-4           # s, glutamate table step (the input peaks < 1 ms after a pulse)
KERNEL_T = 2.0          # s, a pulse's glutamate is followed for this long
SOURCE = 8000.0         # glutamate molecules per pulse
Y_POS = 0.25e-6         # m, release height
BURST_N, BURST_DT = 4, 0.01      # pulses per burst, interval (100 Hz)
BLOCK_T = 195.0         # s, longest stretch of input drawn in one piece (main_pattern)
CYT_CONC = 5e-5         # mM, initial IRSp53_active (cyt_conc of the paper runs)
DIMER_CONC = 2e-3       # mM, IRSp53_inactive (dimer_conc of tag.py; also the .g file's)
KHAT, KAGG = 40.0, -60.0         # as Fig 3
EDGE_KT = 5.75          # kT, nucleus edge energy (as Fig 3)
MU0_KCAL = -4.5         # kcal/mol, standard binding free energy per dimer
KB = 40.0               # 1/s, membrane unbinding rate; binding scales with it (equilibria unchanged)
THRESHOLD = 1e-4        # mM, the driver's detection threshold (v2); about 9.5 dimers
                        # (bound + free) in one 200 nm voxel, more than a typical nucleus
PRELOAD_N = 400         # dimers per pre-formed dome (--preload)
PRELOAD_SPAN = (10e-6, 40e-6)  # m, where pre-formed domes go (the input region)
PRELOAD_UNDO = 1.0      # s, a pre-formed dome dissolved this soon is put back in the inactive pool
MOD_DX = 5e-6           # m, stretch of dendrite whose input switches together (--mod-T)
RAC_CONC = None         # mM total Rac (Rac_GDP at t = 0); None keeps the model's 2 uM
RENAME_DX = 0.4e-6      # m, a new uid this close to a lost dome is the same patch renamed
CORE_N = 10.0           # dimers, floor of the GTP-core existence test (--core-n)
# CaMKII decay, tests only (--pp1, --camoff): the 5 PP1 dephosphorylation
# enzymes' Vmax (Km kept) and the CaM off-rates of CaMKII (CaMKII_bind_CaM,
# CaMK_thr286_bind_CaM Kb) are multiplied by these ON TOP OF the .g file, which
# since 20 Dec 2026 already has both at x5 of acc49_IR_v4_high_RT.g (tau ~15 s
# for active CaMKII). Screens 1-13 ran the old .g with --pp1/--camoff.
CAMK_PP1_ENZ = ("Deph_thr286", "Deph_thr305", "Deph_thr306", "Deph_thr286c", "Deph_thr286b")
CAMK_CAM_REAC = ("CaMKII_gr/CaMKII_bind_CaM", "CaMKII_gr/CaMK_thr286_bind_CaM")
SHAPE_DT = 0.2          # s
RECORD_DT = 0.05        # s, the driver's step
FIELD_DT = 0.5          # s, interval of the stored fields (cytosol, membrane, Ca)


def model_spec(n_seg, chem_dx, chem_dt=CHEM_DT):
    with open(os.path.join(HERE, "cell_model.json")) as f:
        spec = json.load(f)
    spec["cellProto"]["dendNumSeg"] = int(n_seg)
    spec["cellProto"]["dendLen"] = LENGTH
    spec["diffusionLength"] = chem_dx
    spec["chemDistrib"][0]["diffusionLength"] = chem_dx
    spec["chemDt"] = spec["diffDt"] = chem_dt
    for cp in spec["chemProto"]:
        cp["source"] = os.path.normpath(os.path.join(HERE, cp["source"]))
    return spec


# --------------------------------------------------------------- backend
class JarRD:
    """jardesigner/MOOSE electrical + chemical model, as a Dendrite backend."""
    # 'cytosol' (IRSp53_active) is the Rac_GTP.IRSp53 complex and 'membrane'
    # the bound complex, so each carries one Rac; turnover returns it to the
    # kinetic model's Rac_GDP. (Until 14 Dec 2026 it went to a dead-end
    # rac_gdp_tracer pool, so every turnover event removed one Rac from the
    # Rac cycle: screens 2 and 3 lost Rac at k71 x bound dimers per s.)
    SPECIES = {"cytosol": F4.IRSP53_ACTIVE, "inactive": F4.IRSP53_INACTIVE,
               "membrane": "IRSp53_gr/membrane", "mem_gdp": "IRSp53_gr/mem_gdp",
               "rac_gdp": "IRSp53_gr/Rac_GDP"}
    REACTIONS = {"bind": ("cytosol", ("membrane",)), "unbind": ("membrane", ("cytosol",)),
                 "turn71": ("membrane", ("inactive", "rac_gdp")),
                 "hydro": ("membrane", ("mem_gdp",)),
                 "release": ("mem_gdp", ("inactive", "rac_gdp")),
                 "activate": ("inactive", ("cytosol",)), "deact": ("cytosol", ("inactive",))}

    def __init__(self, elec_dx=ELEC_DX, chem_dx=CHEM_DX, chem_dt=CHEM_DT,
                 cyt_conc=CYT_CONC, dimer_conc=DIMER_CONC, kcat_tiam=None, nmda_scale=1.0,
                 rac_conc=RAC_CONC, pp1=1.0, camoff=1.0, tiam_conc=None, camkii=1.0):
        import moose
        import jardesigner.jardesigner as jd
        self.moose = moose
        self.length, self.dia, self.diffL = LENGTH, DIA, chem_dx
        n_seg = int(round(LENGTH / elec_dx))
        spec = model_spec(n_seg, chem_dx, chem_dt)
        if nmda_scale != 1.0:
            for cd in spec["chanDistrib"]:
                if cd["proto"] == "NMDA":
                    cd["Gbar"] = str(float(cd["Gbar"]) * nmda_scale)
        rdes = jd.JarDesigner(jsonData=spec)
        lib = "/library/cm/kinetics/"
        if kcat_tiam is not None:
            moose.element(lib + "IRSp53_gr/Tiam1/Enz_Tiam").kcat = kcat_tiam
        moose.element(lib + F4.IRSP53_ACTIVE).concInit = cyt_conc
        moose.element(lib + F4.IRSP53_INACTIVE).concInit = dimer_conc
        if rac_conc is not None:
            moose.element(lib + "IRSp53_gr/Rac_GDP").concInit = rac_conc
        if camkii != 1.0:                         # total CaMKII (all basal at t = 0) x camkii
            moose.element(lib + "CaMKII_gr/CaMKII").concInit *= camkii
        if tiam_conc is not None:                 # total Tiam (mM), all inactive at t = 0
            moose.element(lib + "IRSp53_gr/Tiam_inact").concInit = tiam_conc
        if pp1 != 1.0:                            # CaMKII dephosphorylation, on top of the .g
            for name in CAMK_PP1_ENZ:
                e = moose.element(lib + "CaMKII_gr/PP1_active/" + name)
                km = e.Km
                e.kcat = e.kcat * pp1
                e.Km = km
        if camoff != 1.0:                         # CaM release from CaMKII, on top of the .g
            for name in CAMK_CAM_REAC:
                moose.element(lib + name).Kb *= camoff
        self._add_driver_chem(lib)
        if not rdes.buildModel("/model"):
            raise RuntimeError("model build failed")
        self.rdes = rdes
        chem = "/model/chem/kinetics/"
        self.chem = chem
        self.paths = {s: chem + n for s, n in self.SPECIES.items()}
        moose.reinit()
        self.n_vox = len(moose.vec(self.paths["cytosol"]))
        assert self.n_vox == int(round(LENGTH / chem_dx)), (self.n_vox, LENGTH / chem_dx)
        self.vox_vol = np.pi * (0.5 * DIA) ** 2 * chem_dx
        self.x = (np.arange(self.n_vox) + 0.5) * chem_dx
        self.compts = [moose.element(f"/model/elec/dend{i}") for i in range(n_seg)]
        self.x_compt = (np.arange(n_seg) + 0.5) * elec_dx
        self.t = 0.0

    def _add_driver_chem(self, lib):
        moose = self.moose
        pools = {}
        for s, n in self.SPECIES.items():
            pools[s] = moose.element(lib + n) if moose.exists(lib + n) else moose.Pool(lib + n)
        for s in ("membrane", "mem_gdp"):           # driver-only pools (Rac_GDP is the model's)
            pools[s].diffConst = 0.0
            pools[s].concInit = 0.0
        self.kpool = {}
        for r, (sub, prods) in self.REACTIONS.items():
            rc = moose.Reac(lib + "drv_" + r)
            moose.connect(rc, "sub", pools[sub], "reac")
            for pr in prods:
                moose.connect(rc, "prd", pools[pr], "reac")
            rc.Kf = rc.Kb = 0.0
            kp = moose.BufPool(lib + "k_" + r)
            kp.concInit = 0.0
            kp.diffConst = 0.0
            f = moose.Function(kp.path + "/f")
            f.expr = "x0"
            moose.connect(kp, "nOut", f.x[0], "input")
            moose.connect(f, "valueOut", rc, "setNumKf")

    # the MooseRD interface
    def get(self, name):
        return np.array(self.moose.vec(self.paths[name]).n)

    def set(self, name, arr):
        self.moose.vec(self.paths[name]).n = np.asarray(arr, float)

    def set_rate(self, rname, k):
        k = np.broadcast_to(np.asarray(k, float), (self.n_vox,)).copy()
        v = self.moose.vec(self.chem + "k_" + rname)
        v.nInit = k
        v.n = k

    def advance(self, T):
        self.moose.start(T)
        self.t += T

    def conc(self, name):
        return self.get(name) / (NA * self.vox_vol)

    def conc_of(self, path):
        """mM in every voxel of a kinetic-model pool, e.g. F4.CA."""
        return np.array(self.moose.vec(self.chem + path).conc)


# --------------------------------------------------------------- glutamate
class GluInput:
    """Glutamate pulses (t, x, y, source) played into every compartment.
    glu_d: glutamate diffusion constant (m^2/s); default 1e3 x ECD = 3e-10
    (300 um^2/s, the effective extracellular value of Rusakov & Kullmann 1998),
    as in the paper code and Fig 4.
    glu_tau: clearance (transporter uptake) time constant (s); the kernel is
    multiplied by exp(-t/glu_tau) and followed for 15 glu_tau. None: free
    diffusion for KERNEL_T (the paper's Eq. S36), whose slow 1/t tail reaches
    ~50 um and makes most of a compartment's glutamate come from distant
    releases."""

    def __init__(self, be, pulses, glu_dt=GLU_DT, kernel_t=KERNEL_T, glu_d=None, glu_tau=None):
        moose = be.moose
        self.tau = glu_tau
        if glu_tau:
            kernel_t = min(kernel_t, 15.0 * glu_tau)
        self.be, self.dt, self.kt = be, glu_dt, kernel_t
        self.D = F4.ECD * 1e3 if glu_d is None else glu_d
        p = np.asarray(sorted(pulses), float).reshape(-1, 4)
        self.tp, self.xp, self.yp, self.sp = p.T
        self.tabs = []
        for c in be.compts:
            tab = moose.StimulusTable(c.path + "/glu/tab")
            moose.connect(tab, "output", c.path + "/glu", "activation")
            moose.connect(tab, "output", c.path + "/NMDA", "activation")
            tab.stepSize = 0
            tab.vector = [0.0, 0.0]
            tab.startTime, tab.stopTime = 0.0, 1.0
            self.tabs.append(tab)

    def values(self, t0, t1):
        """(n_compt, K) glutamate activation at t0, t0 + dt, ..., t1 (Eq. S36)."""
        K = int(round((t1 - t0) / self.dt)) + 1
        t = t0 + np.arange(K) * self.dt
        g = np.zeros((len(self.be.compts), K))
        D = self.D
        xc = self.be.x_compt[:, None]
        sel = np.flatnonzero((self.tp > t0 - self.kt) & (self.tp < t1))
        for j in sel:
            k0 = max(int(np.floor((self.tp[j] - t0) / self.dt)) + 1, 0)
            k1 = min(int(np.floor((self.tp[j] + self.kt - t0) / self.dt)), K - 1)
            if k1 < k0:
                continue
            tt = t[k0:k1 + 1] - self.tp[j]
            tt = tt[tt > 0]
            k0 = k1 + 1 - len(tt)
            r2 = (xc - self.xp[j]) ** 2 + self.yp[j] ** 2
            kern = F4.GLU_AREA * self.sp[j] / (4 * np.pi * D * tt) * np.exp(-r2 / (4 * D * tt))
            if self.tau:
                kern = kern * np.exp(-tt / self.tau)
            g[:, k0:k1 + 1] += kern
        return g

    def fill(self, t0, t1):
        g = self.values(t0, t1)
        for tab, row in zip(self.tabs, g):
            tab.vector = row
            tab.startTime, tab.stopTime = t0, t1


# --------------------------------------------------------------- stimulus
def _bursts(times, locs, y, source=None):
    source = SOURCE if source is None else source      # read at call time (run_fig5 --source)
    return [(t + i * BURST_DT, x, y, source) for t, x in zip(times, locs) for i in range(BURST_N)]


def _poisson(rng, rate, T):
    n = rng.poisson(rate * T * 1.5) + 10
    t = np.cumsum(rng.exponential(1.0 / rate, n))
    while t[-1] < T:
        t = np.concatenate([t, t[-1] + np.cumsum(rng.exponential(1.0 / rate, n))])
    return t[t < T]


def _corr_trains(rng, rate, T, dt, C, n_syn, start_um, n_keep, cv_tol=0.1, syn_dx=1.0):
    """poisson_time.find_till_CV / neiburCorr: n_syn synapses, 1 um apart from
    start_um, each a Poisson train at rate/n_syn whose bins are switched to a
    shared reference train with probability sqrt(q), q = C/(p - p^2); then
    n_keep events are kept at random. Repeated until the CV of the merged
    train is within cv_tol of 1 (cv_tol None: the first train drawn)."""
    nb = int(T / dt)
    p = rate / n_syn * dt
    q = C / (p - p * p)
    for _ in range(200):
        ref = np.zeros(nb, bool)
        ref[(_poisson(rng, rate / n_syn, T) / dt).astype(int)] = True
        times, locs = [], []
        for s in range(n_syn):
            b = np.zeros(nb, bool)
            b[(_poisson(rng, rate / n_syn, T) / dt).astype(int)] = True
            sw = rng.random(nb) < np.sqrt(q)
            b[sw] = ref[sw]
            ft = np.flatnonzero(b) * dt
            times.append(ft)
            locs.append(rng.uniform(start_um + s * syn_dx, start_um + (s + 1) * syn_dx, len(ft)) * 1e-6)
        times, locs = np.concatenate(times), np.concatenate(locs)
        if len(times) > n_keep:
            drop = rng.choice(len(times), len(times) - n_keep, replace=False)
            keep = np.setdiff1d(np.arange(len(times)), drop)
            times, locs = times[keep], locs[keep]
        o = np.argsort(times)
        times, locs = times[o], locs[o]
        isi = np.diff(times)
        if cv_tol is None or abs(1.0 - isi.std() / isi.mean()) < cv_tol:
            return times, locs
    raise RuntimeError("no correlated train with CV near 1")


def main_pattern(seed, bfreq=1.0, runtime=200.0, n_stim=10, zone_start=25e-6, spacing=1e-6,
                 spine_spacing=30e-6, corr_C=None, scaling=3.0, mod_T=0.0, mod_dx=None):
    """Panels C-I (tag.py with --mixed True --NstimL 10 --spacing 1 --bfreq 1
    --dummy_spine_spacing 30 --ns 2). Returns (pulses, info).
    corr_C defaults to 2e-5 * bfreq (2e-5 at the paper's 1 Hz), which keeps the
    switching probability q = C/(p - p^2) of _corr_trains the same at any rate.

    mod_T > 0 makes the input non-stationary: each mod_dx (MOD_DX) stretch of
    dendrite switches its input on and off (random telegraph, mean dwell mod_T
    s in each state, independent stretches); the trains are drawn at
    2 x bfreq and the bursts in 'off' epochs dropped, so the mean rate stays
    bfreq."""
    if mod_T > 0:
        mod_dx = mod_dx or MOD_DX
        pulses, info = main_pattern(seed, 2.0 * bfreq, runtime, n_stim, zone_start, spacing,
                                    spine_spacing, corr_C if corr_C is not None else 2e-5 * bfreq,
                                    scaling)
        mrng = np.random.default_rng(10_000 + seed)
        nseg = int(np.ceil(LENGTH / mod_dx))
        segs = [_telegraph_switches(mrng, mod_T, runtime) for _ in range(nseg)]

        def on(t, x):
            return np.array([_telegraph(segs[min(int(xx // mod_dx), nseg - 1)], tt)
                             for tt, xx in zip(t, x)], bool)
        for k in ("stim", "bg"):
            m = on(info[k + "_t"], info[k + "_x"])
            info[k + "_t"], info[k + "_x"] = info[k + "_t"][m], info[k + "_x"][m]
        info["mod_switches"] = segs
        pulses = _bursts(info["stim_t"], info["stim_x"], Y_POS) + \
            _bursts(info["bg_t"], info["bg_x"], Y_POS)
        return pulses, info
    if corr_C is None:
        corr_C = 2e-5 * bfreq
    rng = np.random.default_rng(seed)
    T = runtime - 5.0
    spine0 = (LENGTH - spine_spacing) / 2                  # 10 um; the paper's 2 'dummy' spines
    spines = [spine0, spine0 + spine_spacing]              # 10 and 40 um
    stim_locs = [zone_start + i * spacing for i in range(n_stim)]
    bg_sources, pos, i = [], 0.0, 0
    while pos < zone_start - spacing:                      # 10 ... 24 um
        bg_sources.append(spine0 + i * spacing); pos = bg_sources[-1]; i += 1
    pos, i = 0.0, 1
    while pos < spines[-1]:                                # 35 ... 40 um
        bg_sources.append(stim_locs[-1] + i * spacing); pos = bg_sources[-1]; i += 1
    # The CV test of _corr_trains is met only by the occasional train (CV is
    # typically ~1.4), and over more than ~200 s practically never, so a long
    # input is made of equal blocks of at most BLOCK_T, each drawn as the
    # paper's single 195 s block. A 200 s run is one block.
    nblk = int(np.ceil(T / BLOCK_T - 1e-9))
    Tb = T / nblk
    parts = []
    for k in range(nblk):
        bt = _poisson(rng, bfreq * 2.0 / scaling, Tb)
        bx = np.asarray(bg_sources)[rng.integers(0, len(bg_sources), len(bt))]
        stt, stx = _corr_trains(rng, bfreq, Tb, 1e-3, corr_C, n_stim, zone_start * 1e6, len(bt))
        n = min(len(bt), len(stt))
        parts.append((bt[:n] + k * Tb, bx[:n], stt[:n] + k * Tb, stx[:n]))
    bg_t, bg_x, st_t, st_x = (np.concatenate(z) for z in zip(*parts))
    pulses = _bursts(st_t, st_x, Y_POS) + _bursts(bg_t, bg_x, Y_POS)
    info = dict(stim_t=st_t, stim_x=st_x, bg_t=bg_t, bg_x=bg_x, seeds=spines,
                zone=(zone_start, stim_locs[-1] + spacing), bg_sources=bg_sources)
    return pulses, info


def _jitter_trains(rng, rate_syn, T, P, sigma, n_syn, start_um, syn_dx=1.0):
    """Correlated-with-jitter trains (uniform_pattern corr_p): reference events
    Poisson at rate_syn; synapse s (a point at start_um + (s + 0.5) syn_dx)
    joins each with probability P, shifted by N(0, sigma), plus independent
    Poisson bursts at (1 - P) rate_syn. Bursts outside (0.5 s, T) dropped."""
    ev = _poisson(rng, rate_syn, T) if P > 0 else np.zeros(0)
    times, locs = [], []
    for s in range(n_syn):
        j = ev[rng.random(len(ev)) < P]
        if sigma > 0:
            j = j + rng.normal(0.0, sigma, len(j))
        ind = _poisson(rng, (1.0 - P) * rate_syn, T) if P < 1 else np.zeros(0)
        tt = np.sort(np.r_[j, ind])
        tt = tt[(tt > 0.5) & (tt < T)]
        times.append(tt)
        locs.append(np.full(len(tt), (start_um + (s + 0.5) * syn_dx) * 1e-6))
    times, locs = np.concatenate(times), np.concatenate(locs)
    o = np.argsort(times, kind="stable")
    return times[o], locs[o]


UNI_ZONE = (20e-6, 30e-6)   # m, correlated zone of uniform_pattern (centred)
UNI_SEEDS = (10e-6, 40e-6)  # m, the two seeded nuclei (as main_pattern)
UNI_ANALYSIS = (5e-6, 45e-6)  # m, analysed stretch (5 um from each sealed end left out)


def uniform_pattern(seed, rate_um=0.1, runtime=200.0, zone=UNI_ZONE, n_stim=10, corr_C=None,
                    length=LENGTH, corr_q=None, syn_dx=1.0, corr_p=None, jitter=0.0):
    """Input along the whole dendrite at the same rate per um (bursts per s per
    um), correlated in a 10 um zone and uncorrelated elsewhere:
      zone        n_stim synapses 1 um apart over `zone`, each a Poisson train
                  of rate_um bursts/s whose 1 ms bins are copied from a shared
                  reference train with probability sqrt(q), q = C/(p - p^2)
                  (_corr_trains); total rate_um * 10 um bursts/s. corr_C
                  defaults to 2e-5 x the zone's rate, which keeps q at the
                  paper's value (q ~ 0.2); no events are dropped, and the
                  paper's CV test is not applied (shared bins make coincident
                  bursts, so a correlated train has CV > 1; at 0.1 /s/um no
                  train passes it, and at 0.05 the ones that do are those
                  with fewer bursts)
      background  one Poisson train at rate_um x (length - 10 um) bursts/s,
                  each burst at a uniformly random position outside the zone
    Unlike main_pattern (tag.py), the background is not cut to the zone's
    number of bursts, so both get the same rate per um and differ only in
    correlation. The ends are sealed (zero flux), so no stretch is left silent;
    leave UNI_ANALYSIS's 5 um at each end out of the analysis.
    corr_p (participation P, 0-1) replaces the bin-switching scheme with
    correlated-with-jitter input: reference events are Poisson at the
    per-synapse rate; each synapse joins each event with probability P, its
    burst shifted by Gaussian jitter (s.d. `jitter` s), and adds independent
    Poisson bursts at (1 - P) x the per-synapse rate, so every synapse bursts
    at the same mean rate whatever P and jitter are. Synapses are fixed points
    syn_dx apart (slot centres). corr_p 0: independent Poisson trains.
    Returns (pulses, info) as main_pattern."""
    rng = np.random.default_rng(seed)
    T = runtime - 5.0
    z0, z1 = zone
    zrate = rate_um * (z1 - z0) * 1e6
    if corr_q is not None:                     # q set directly (0.2 = the default C; 1 = synchronous)
        p = zrate / n_stim * 1e-3
        corr_C = corr_q * (p - p * p)
    if corr_C is None:
        corr_C = 2e-5 * zrate
    # syn_dx (um) < 1: the n_stim synapses packed syn_dx apart, centred in the
    # zone, at the same total rate (so a higher rate per um there); the rest
    # of the zone gets no input
    zs = (z0 + z1) / 2 * 1e6 - n_stim * syn_dx / 2
    if corr_p is not None:
        st_t, st_x = _jitter_trains(rng, zrate / n_stim, T, corr_p, jitter, n_stim, zs, syn_dx)
    else:
        st_t, st_x = _corr_trains(rng, zrate, T, 1e-3, corr_C, n_stim, zs, n_keep=10 ** 9,
                                  cv_tol=None, syn_dx=syn_dx)
    lbg = length - (z1 - z0)
    bg_t = _poisson(rng, rate_um * lbg * 1e6, T)
    u = rng.uniform(0.0, lbg, len(bg_t))
    bg_x = np.where(u < z0, u, u + (z1 - z0))
    pulses = _bursts(st_t, st_x, Y_POS) + _bursts(bg_t, bg_x, Y_POS)
    info = dict(stim_t=st_t, stim_x=st_x, bg_t=bg_t, bg_x=bg_x, seeds=list(UNI_SEEDS),
                zone=zone, analysis=UNI_ANALYSIS)
    return pulses, info


def _telegraph_switches(rng, mean_dwell, T):
    """A random telegraph starting in a random state: (state at 0, switch times)."""
    s0 = bool(rng.random() < 0.5)
    sw = np.cumsum(rng.exponential(mean_dwell, int(3 * T / mean_dwell) + 20))
    return s0, sw[sw < T + 10]


def _telegraph(seg, t):
    s0, sw = seg
    return s0 ^ bool(np.searchsorted(sw, t) % 2)


def pair_pattern(spacing, freq, nb=8, first=1.0):
    """Panel A: nb bursts at freq Hz at two sites `spacing` (m) apart,
    centred on the dendrite (seeds at the same two sites)."""
    x0 = (LENGTH - spacing) / 2
    sites = [x0, x0 + spacing]
    times = first + np.arange(nb) / freq
    pulses = []
    for x in sites:
        pulses += _bursts(times, [x] * nb, Y_POS)
    return pulses, dict(seeds=sites, stim_t=times)


def prepair_pattern(spacing, freq, nb=8, first=11.0, nb1=8, first1=1.0, freq1=None, grid=None):
    """Panel A (new protocol): nb1 bursts at freq Hz at site 1 from first1 s
    make the first spine (seeded by the caller); then nb bursts at freq Hz at
    site 2 only, `spacing` (m) away, from `first` s. A spine cannot exist
    without input (the GTP-core existence test needs the local bulk above the
    nucleation threshold), so the first spine is made by input rather than
    pre-formed. The two sites are centred on the dendrite; with grid (m),
    site 1 is moved to the nearest multiple of it (unchanged when the
    spacing is a multiple of 2 grid)."""
    x0 = (LENGTH - spacing) / 2
    if grid:                     # put site 1 on a voxel edge, so any spacing that is a
        x0 = (round(x0 / grid) + 1e-3) * grid   # multiple of the grid keeps both sites on it
                                 # (just past the voxel edge, so x // dx is exact)
    sites = [x0, x0 + spacing]
    t1 = first1 + np.arange(nb1) / (freq1 or freq)          # site 1 at freq1 if given
    t2 = first + np.arange(nb) / freq
    pulses = _bursts(t1, [sites[0]] * nb1, Y_POS) + _bursts(t2, [sites[1]] * nb, Y_POS)
    return pulses, dict(seeds=sites, stim_t=t2, stim_t1=t1)


# --------------------------------------------------------------- run
def preload_seeds(density, n=PRELOAD_N, span=PRELOAD_SPAN, t=0.0):
    """Pre-formed domes of n dimers, evenly spaced at `density` per um over
    span, placed at time t (a start near the target steady state).  Place
    them once the input has raised the bulk above c* (the main pattern's seed
    time, 6 s): at t = 0 the bulk is ~15 nM, at which a pre-formed dome's
    optimal shape is flat and the existence rule dissolves it at once."""
    from protospine_2nd_order.dendrite import SpineSeed
    k = max(int(round((span[1] - span[0]) * 1e6 * density)), 1)
    xs = span[0] + (np.arange(k) + 0.5) * (span[1] - span[0]) / k
    return [SpineSeed(t, float(x), n=float(n)) for x in xs]


def make_dendrite(be, seed, seeds=(), stochastic=True, khat=KHAT, kagg=KAGG, mu0=MU0_KCAL,
                  threshold=THRESHOLD, field_dt=FIELD_DT, edge_kT=EDGE_KT, k71=0.0, kb=KB,
                  k_hydro=0.0, k_release=0.0, gate_h=0.0, core_n=CORE_N, core_to="inactive",
                  rim_w=0.0, death_c="max", death_edge=None, death_mult=1.0):
    """The protospine_2nd_order driver on backend be. k71 (1/s) is the turnover
    of bound IRSp53 (Turnover option 7.1: membrane -> inactive + Rac_GDP).

    Ageing domes (Turnover option 7.2 with GTP gating), when k_hydro > 0:
      hydrolysis  the bound Rac_GTP.IRSp53 (membrane, the dome's GTP core)
                  becomes Rac_GDP.IRSp53 (mem_gdp) at k_hydro; the GDP form
                  stays in the dome and counts toward its shape (gdp_counts)
                  but leaves only at k_release (-> IRSp53_inactive + Rac_GDP):
                  with k_release << k_hydro it builds up as the dome ages, an
                  ageing rim around the core where new dimers are recruited
      gating      the binding rate of every dome voxel is multiplied by
                  (1 - f)^gate_h, f = the dome's GDP fraction: a dome made
                  mostly of the GDP form recruits weakly
      death       any dome, flat or curved, whose GTP core (membrane) is
                  smaller than max(core_n, N*(c_far)) is dissolved (reason
                  'aged' in dissolution_log). Death test options (17 Dec
                  2026), for the GTP-core test only; nucleation and the
                  driver's flat-patch test keep edge_kT and the max:
                    death_c     'max': c_far = the highest bulk concentration
                                within 2 um beyond the saddle (the driver's;
                                it picks up the dome's own hotspot, so N* ~ 10);
                                'mean': the mean over the same two 2 um bands
                    death_edge  edge energy (kT) of N* in the test (None:
                                edge_kT)
                    death_mult  need = max(core_n, death_mult * N*)
      release     with ageing, core_to 'inactive' (default since 16 Dec 2026): a dissolved
                  dome, aged or not, returns all its dimers, core and rim, to
                  IRSp53_inactive + Rac_GDP (the Rac hydrolyses as the dome comes
                  apart). core_to 'active' (screens 6-7): the core returns to
                  the active bulk, where its tens of dimers nucleated a
                  successor on the same spot within ~0.5 s (88% of births),
                  and the rim to IRSp53_inactive + Rac_GDP
      rim release rim_w > 0 (m): the GDP form sits at the dome's edge (dimers
                  are recruited at the centre and age outward) and only the
                  part in an edge band of width rim_w can leave: release flux
                  k_release * min(G, n_band), n_band = 2 pi r_base rim_w phi
                  phisat (r_base = r_m sin theta), i.e. first order in G while
                  the GDP form fits in the band, then ~ perimeter ~ sqrt(N).
                  rim_w = 0: release from the whole dome, k_release * G
    Without k_hydro the domes behave as before."""
    from protospine_2nd_order.dendrite import Dendrite, Turnover
    from protospine_2nd_order.energy import PAPER_PARAMS
    from protospine_2nd_order.nucleation import Nucleation

    class Dendrite5(Dendrite):
        """Stores the fields every field_dt only, with Ca and the bulk IRSp53,
        and logs every merger in merge_log (the merged dome keeps the smaller
        uid; the other is the dome lost by the merger)."""
        merge_log = None
        drop_log = None

        def __init__(self, *a, **k):
            self._nuc_uids = set()       # uids created by nucleate(), before super() places seeds
            self._pre_uids = {}          # pre-formed dome uid -> time placed
            self._undone = set()         # pre-formed domes dissolved at once (placement undone)
            super().__init__(*a, **k)

        def _gather(self, m, a, b):
            if self.merge_log is None:
                self.merge_log = []
            gone = b if m.uid == a.uid else a
            self.merge_log.append(dict(time=self.be.t, uid=gone.uid, into=m.uid,
                                       location=m.location, N=gone.phitot,
                                       N_into=(a if gone is b else b).phitot))
            super()._gather(m, a, b)

        def update_shapes(self):
            """As Dendrite.update_shapes, and logs in drop_log every dome that
            leaves the list without a merger or an existence-rule dissolution:
            'renamed' if a new uid appears within RENAME_DX of it (the same
            patch re-identified), 'absorbed' if it lies within a voxel of a surviving
            dome's footprint or match range (a merger at birth that the driver
            does not log), otherwise 'dropped' (below the detection threshold). Its bound dimers stay on the membrane."""
            if self.drop_log is None:
                self.drop_log = []
            before = {s.uid: s for s in self.spines}
            n_diss, n_merge = len(self.dissolution_log), len(self.merge_log or [])
            super().update_shapes()
            for r in self.dissolution_log[n_diss:]:
                if r["uid"] in self._undone:
                    r["reason"] = "preload_undone"
            gone = set(before) - {s.uid for s in self.spines}
            gone -= {r["uid"] for r in self.dissolution_log[n_diss:]}
            gone -= {r["uid"] for r in (self.merge_log or [])[n_merge:]}
            new = [s for s in self.spines if s.uid not in before]
            dL = self.be.diffL
            for u in sorted(gone):
                s = before[u]
                x = s.location
                if any(abs(q.location - x) < RENAME_DX for q in new):
                    kind = "renamed"
                elif any(q.saddle_start - dL <= x <= q.saddle_end + dL or
                         abs(q.location - x) < max(q.dome_width, 0.25e-6) + dL
                         for q in self.spines):
                    kind = "absorbed"           # folded into a neighbour's bound region
                else:
                    kind = "dropped"
                self.drop_log.append(dict(time=self.be.t, uid=u, location=x, N=s.phitot,
                                          reason=kind, born=s.uid in self._nuc_uids))

        def _gdp_fraction(self, s, m=None, g=None):
            """(GTP core, GDP rim) dimers of dome s, in its footprint."""
            m = self.be.get("membrane") if m is None else m
            g = self.be.get("mem_gdp") if g is None else g
            a, b = s.dome_voxels(self.be.diffL, self.be.n_vox)
            return float(m[a:b + 1].sum()), float(g[a:b + 1].sum())

        def _apply_rates(self):
            """Binding rate x (1 - f)^gate_h: GTP-gated recruitment."""
            if self.turnover.k_hydro <= 0:
                for s in self.spines:
                    s.gdp_frac = 0.0
                return super()._apply_rates()
            be = self.be
            m, g = be.get("membrane"), be.get("mem_gdp")
            kf = np.zeros(be.n_vox)
            krel = np.full(be.n_vox, self.turnover.k_release)    # stray GDP form: all edge
            for s in self.spines:
                a, b = s.dome_voxels(be.diffL, be.n_vox)
                core, rim = self._gdp_fraction(s, m, g)
                f = rim / (core + rim) if core + rim > 0 else 0.0
                s.gdp_frac = f
                kf[a:b + 1] = s.binding_rate(self.Kb, b - a + 1, be.vox_vol) * (1.0 - f) ** gate_h
                if rim_w > 0:
                    n_band = 2 * np.pi * s.rm * np.sin(s.theta) * rim_w * s.phi * self.P.phisat
                    s.edge_frac = min(1.0, n_band / rim) if rim > 0 else 1.0
                    krel[a:b + 1] = self.turnover.k_release * s.edge_frac
            be.set_rate("bind", kf)
            if rim_w > 0:
                be.set_rate("release", krel)

        def _existence(self, spines, cytc):
            """Dendrite._existence, then the GTP-core test for every dome."""
            keep = super()._existence(spines, cytc)
            if self.turnover.k_hydro <= 0:
                return keep
            m, g = self.be.get("membrane"), self.be.get("mem_gdp")
            out = []
            for s in keep:
                core, rim = self._gdp_fraction(s, m, g)
                c_far = self._c_death(s, cytc)
                n_star = death_mult * float(np.nan_to_num(nucm_death.critical(c_far)[0], posinf=1e12))
                need = max(core_n, n_star)
                if core >= need:
                    out.append(s)
                    continue
                self._dissolve(s)
                self.dissolution_log.append(dict(time=self.be.t, uid=s.uid, location=s.location,
                                                 N=s.phitot, theta=s.theta, c_far=c_far,
                                                 n_star=n_star, reason="aged", core=core, rim=rim))
                m, g = self.be.get("membrane"), self.be.get("mem_gdp")
            return out

        def _c_death(self, s, cytc):
            """c_far of the GTP-core death test: the driver's max, or the mean
            over the 2 um bands beyond the saddle (death_c 'mean')."""
            if death_c == "max":
                return self._c_far(s, cytc)
            x, far = self.be.x, self.nucleation.far_distance
            side = ((x >= s.saddle_start - far) & (x < s.saddle_start)) | \
                   ((x > s.saddle_end) & (x <= s.saddle_end + far))
            return float(cytc[side].mean()) if side.any() else float(cytc.mean())

        def _dissolve(self, s):
            """core_to 'inactive': core and rim -> IRSp53_inactive + Rac_GDP.
            core_to 'active': as Dendrite._dissolve (core -> active bulk), but
            the GDP rim returns its Rac too (mem_gdp -> IRSp53_inactive +
            Rac_GDP; the driver sends it to the inactive pool only).
            A pre-formed dome dissolved within PRELOAD_UNDO s of placement
            returns its dimers to the inactive pool it came from (the placement
            is undone), not to the active bulk, where they would set off a
            burst of nucleation that the steady state does not have."""
            be = self.be
            i0 = max(int(s.saddle_start // be.diffL), 0)
            i1 = min(int(s.saddle_end // be.diffL), be.n_vox - 1)
            t0 = self._pre_uids.get(s.uid)
            undo = t0 is not None and self.be.t - t0 <= PRELOAD_UNDO
            if not undo and (core_to == "active" or not k_hydro):
                rim, ina, rac = be.get("mem_gdp"), be.get("inactive"), be.get("rac_gdp")
                ina[i0:i1 + 1] += rim[i0:i1 + 1]
                rac[i0:i1 + 1] += rim[i0:i1 + 1]
                rim[i0:i1 + 1] = 0.0
                be.set("mem_gdp", rim)
                be.set("inactive", ina)
                be.set("rac_gdp", rac)
                return super()._dissolve(s)           # membrane -> cytosol
            ina, rac = be.get("inactive"), be.get("rac_gdp")
            for src in ("membrane", "mem_gdp"):           # each dimer carries one Rac
                m = be.get(src)
                ina[i0:i1 + 1] += m[i0:i1 + 1]
                rac[i0:i1 + 1] += m[i0:i1 + 1]
                m[i0:i1 + 1] = 0.0
                be.set(src, m)
            be.set("inactive", ina)
            be.set("rac_gdp", rac)
            if undo:
                self._undone.add(s.uid)

        def nucleate(self, location, kind="seed", n=None):
            if n is not None:
                # a pre-formed dome: take its dimers evenly from the inactive
                # pool and its Rac from Rac_GDP (the driver takes the complex
                # from the active bulk, which holds only ~1000), via the bulk
                # so the driver's bookkeeping is kept
                ina, rac, cyt = (self.be.get(k) for k in ("inactive", "rac_gdp", "cytosol"))
                if ina.sum() < n or rac.sum() < n:
                    return super().nucleate(location, kind, n)
                take = ina * (n / ina.sum())
                self.be.set("inactive", ina - take)
                self.be.set("rac_gdp", rac - rac * (n / rac.sum()))
                self.be.set("cytosol", cyt + take)
            s = super().nucleate(location, kind, n)
            if s is not None:
                self._nuc_uids.add(s.uid)
                if n is not None:
                    self._pre_uids[s.uid] = self.be.t
            return s

        def _log_shapes(self):
            super()._log_shapes()
            self.shape_log[-1]["gdp_frac"] = [getattr(s, "gdp_frac", 0.0) for s in self.spines]

        def _log_fields(self):
            if self.field_log["t"] and self.be.t < self.field_log["t"][-1] + field_dt - 1e-9:
                return
            super()._log_fields()
            self.field_log.setdefault("Ca", []).append(self.be.conc_of(F4.CA))
            self.field_log.setdefault("inactive", []).append(self.be.get("inactive"))
            self.field_log.setdefault("rac_gdp", []).append(self.be.get("rac_gdp"))

    P = PAPER_PARAMS["v2"].with_(khat_kT=khat, k_agg=kagg, mu0_kcal=mu0)
    nuc = Nucleation(stochastic=stochastic, rng_seed=seed, edge_kT=edge_kT)
    from protospine_2nd_order.nucleation import NucleationModel
    nucm_death = NucleationModel(P, Nucleation(edge_kT=edge_kT if death_edge is None else death_edge),
                                 kb, dend_dia=be.dia)
    return Dendrite5(be, P, Kb=kb, threshold=threshold, shape_dt=SHAPE_DT, record_dt=RECORD_DT,
                     seeds=seeds, nucleation=nuc,
                     turnover=Turnover(k71=k71, k_hydro=k_hydro, k_release=k_release,
                                       gdp_counts=True))


def run(d, glu, runtime, log=None, chunk=1.0, max_spines=None, max_wall=None,
        checkpoint=None, checkpoint_dt=50.0):
    """Advance d to runtime, refilling the glutamate tables every `chunk` s and
    writing one heartbeat line per simulated second to `log` (a file).
    Stops early, with a '# stopped' line, if there are more than max_spines
    domes or the wall time exceeds max_wall (s). Calls checkpoint() every
    checkpoint_dt simulated seconds, to write the results so far.
    Returns (wall time, reason)."""
    t_wall0 = time.time()
    last = t_wall0
    nuc0 = diss0 = drop0 = 0

    def beat():
        nonlocal last, nuc0, diss0, drop0
        be = d.be
        nuc = sum(r["ok"] for r in d.nucleation_log)
        diss = len(d.dissolution_log)
        drops = [r for r in (d.drop_log or []) if r["reason"] != "renamed"]
        drop = len(drops)
        N = sorted((round(s.phitot) for s in d.spines), reverse=True)
        aged = sum(r["reason"] == "aged" for r in d.dissolution_log)
        f = [getattr(s, "gdp_frac", 0.0) for s in d.spines]
        ca = be.conc_of(F4.CA).max() * 1e3
        cyt = be.conc("cytosol")
        now = time.time()
        line = (f"t {be.t:7.1f} s  wall {now - t_wall0:8.1f} s (+{now - last:5.1f})  "
                f"spines {len(d.spines):2d}  nuc +{nuc - nuc0} ({nuc})  diss +{diss - diss0} ({diss})  "
                f"drops +{drop - drop0} ({drop})  "
                f"merges {d.n_merges}  N {N[:8]}  Ca_max {ca:6.2f} uM  "
                f"cyt mean {cyt.mean()*1e3:.3f} max {cyt.max()*1e3:.3f} uM  "
                f"bound {be.get('membrane').sum():.0f}"
                + (f"  gdp {be.get('mem_gdp').sum():.0f}  aged {aged}  "
                   f"f mean {np.mean(f) if f else 0:.2f} max {max(f) if f else 0:.2f}"
                   if d.turnover.k_hydro > 0 else ""))
        last, nuc0, diss0, drop0 = now, nuc, diss, drop
        if log:
            print(line, file=log, flush=True)
        return line

    while d.be.t < runtime - 1e-9:
        t0 = d.be.t
        t1 = min(t0 + chunk, runtime)
        glu.fill(t0, t1)
        d.run(t1)
        beat()
        if checkpoint and int(d.be.t / checkpoint_dt + 1e-9) > int(t0 / checkpoint_dt + 1e-9):
            checkpoint()
        why = None
        if max_spines is not None and len(d.spines) > max_spines:
            why = f"more than {max_spines} spines"
        elif max_wall is not None and time.time() - t_wall0 > max_wall:
            why = f"wall time over {max_wall:g} s"
        if why:
            if log:
                print(f"# stopped at t {d.be.t:.1f} s: {why}", file=log, flush=True)
            return time.time() - t_wall0, why
    return time.time() - t_wall0, None
