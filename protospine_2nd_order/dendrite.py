# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""
Driver for one or more proto-spines on a dendrite coupled to a reaction-diffusion
backend (MooseRD or NumpyRD).

Per shape update (every `shape_dt`, 0.2 s in the figures) this reproduces
essential_lists()/update()/magic_diff() from makeNewSpine.py:

  1. find contiguous runs of voxels with membrane IRSp53 > mem_min;
  2. for each run whose local total IRSp53 conc exceeds `threshold`
     (0.4 uM in the figures) minimise the dome energy at fixed
     (phitot = membrane molecules in the run, conc = mean bulk conc);
  3. merge spines whose saddles overlap (sum phitot, mean conc, re-optimise);
  4. re-define the runs as the voxels under each new dome and repeat 2-3
     (up to n_iter times; stops early when footprints stop changing);
  5. spread the membrane molecules of each dome uniformly over its voxels;
  6. set the per-voxel cyt->mem binding rate from each spine's potential
     (ProtoSpine.binding_rate: steady state = energy minimum, per dimer).

Upstream chemistry that supplies active IRSp53 to particular regions is given
as `sources` (ActivationSource objects or any callable (x, t) -> rate array),
which drive the backend's `activate` reaction (inactive -> cytosol).

Spines start as nuclei (nucleation.py, NUCLEATION.md sections 3 and 5): a
compact patch of ceil(N*) + extra dimers taken from the local bulk.  Nuclei are
placed at the SpineSeed times and positions, and, with
Nucleation(stochastic=True), also at random: each step every voxel outside
the existing domes nucleates with probability 1 - exp(-j(c) * area * dt),
where j(c) is the classical nucleation rate with edge energy `edge_kT`.
"""
from __future__ import annotations

import copy
from dataclasses import dataclass, field
from typing import Callable, List, Optional, Sequence

import numpy as np
import pandas as pd

from .energy import EnergyParams, ProtoSpine, NA
from .nucleation import Nucleation, NucleationModel


@dataclass
class ActivationSource:
    """Local supply of active IRSp53: inactive -> cytosol at `rate` (1/s) in [x0, x1]."""
    x0: float
    x1: float
    rate: float
    t_on: float = 0.0
    t_off: float = np.inf

    def __call__(self, x, t):
        on = self.t_on <= t < self.t_off
        return np.where((x >= self.x0) & (x <= self.x1) & on, self.rate, 0.0)


@dataclass
class Turnover:
    """Spine turnover options (section 7 of NOTES.md); rates in 1/s.

    k71        : Rac1.GTP.IRSp53(mem) -> inactive IRSp53 + Rac1.GDP (bulk)      [7.1]
    k_hydro    : Rac1.GTP.IRSp53(mem) -> Rac1.GDP.IRSp53(mem)                  [7.2]
    k_release  : Rac1.GDP.IRSp53(mem) -> inactive IRSp53 + Rac1.GDP (bulk)      [7.2]
    gdp_counts : whether Rac1.GDP.IRSp53 still counts toward phitot (it still
                 carries the I-BAR curvature, but no longer binds the membrane
                 through Rac1.GTP).
    """
    k71: float = 0.0
    k_hydro: float = 0.0
    k_release: float = 0.0
    gdp_counts: bool = True


@dataclass
class SpineSeed:
    """A nucleation event at a prescribed time and position.  (width and theta
    only apply to the legacy flat dummy seed, Dendrite.add_spine().)

    n: if given, a pre-formed dome of n dimers is placed instead of a critical
    nucleus, with the dimers taken evenly from the whole bulk (as the paper's
    initial_phitot); otherwise ceil(N*) + extra dimers from the nearby bulk.
    """
    time: float
    location: float
    width: float = 0.5e-6
    theta: float = 0.2
    n: Optional[float] = None


class Dendrite:
    def __init__(self, backend, params: Optional[EnergyParams] = None, Kb: float = 40.0,
                 threshold: float = 4e-4, shape_dt: float = 0.2,
                 n_iter: int = 6, mem_min: float = 0.1, seeds: Sequence[SpineSeed] = (),
                 sources: Sequence[Callable] = (), turnover: Optional[Turnover] = None,
                 nucleation: Optional[Nucleation] = None,
                 record_dt: float = 0.05, verbose: bool = False):
        self.be = backend
        self.P = params or EnergyParams()
        self.Kb, self.threshold, self.shape_dt = Kb, threshold, shape_dt
        self.n_iter, self.mem_min = n_iter, mem_min
        self.seeds = sorted(seeds, key=lambda s: s.time)
        self.sources = list(sources)
        self.turnover = turnover or Turnover()
        self.nucleation = nucleation or Nucleation()
        self.nucm = NucleationModel(self.P, self.nucleation, Kb, dend_dia=backend.dia)
        self.rng = np.random.default_rng(self.nucleation.rng_seed)
        self.nucleation_log = []   # one dict per nucleation attempt
        self.dissolution_log = []  # one dict per dome removed by the existence rule
        self.record_dt = record_dt
        self.verbose = verbose
        self.spines: List[ProtoSpine] = []
        self._next_uid = 0
        self._last_update = -np.inf
        self.n_merges = 0
        # bulk a pre-formed seed (SpineSeed.n) is taken from: "cytosol" (active
        # Rac_GTP.IRSp53, the default) or "inactive" (IRSp53 + Rac_GDP, one each
        # per bound dimer, so IRSp53 and Rac are both conserved)
        self.seed_pool = "cytosol"
        # timed actions: (time, fn) pairs; fn(self) is called once, at the
        # first step whose start time is past `time` (e.g. a local infusion)
        self.actions = []
        self.shape_log = []        # one dict per shape update
        self.field_log = {"t": [], "cytosol": [], "membrane": [], "mem_gdp": []}
        self.be.set_rate("unbind", Kb)
        self._apply_turnover()

    # ------------------------------------------------------------ nucleation
    def nucleate(self, location, kind="seed", n=None):
        """Place a nucleus of ceil(N*) + extra dimers at `location` (m).

        The dimers are taken from the bulk (cytosol), nearest voxels first, and
        put on the membrane in the voxel at `location`, so IRSp53 is conserved.
        With n given, a pre-formed dome of n dimers is placed instead, taken
        evenly from the whole bulk.
        Returns the new ProtoSpine, or None if the local bulk has no driving
        force (|dmu| <= 0) or not enough dimers.
        """
        be = self.be
        i = int(np.clip(location // be.diffL, 0, be.n_vox - 1))
        cyt = be.get("cytosol")
        c_loc = cyt[i] / (NA * be.vox_vol)
        preformed = n is not None
        if not preformed:
            n = self.nucm.nucleus_size(c_loc)
        rec = dict(time=be.t, location=(i + 0.5) * be.diffL, conc=c_loc, n=n, kind=kind, ok=False)
        from_inactive = preformed and self.seed_pool == "inactive"
        src = [be.get("inactive"), be.get("rac_gdp")] if from_inactive else [cyt]
        if n is None or (preformed and min(a.sum() for a in src) < n):
            self.nucleation_log.append(rec)
            return None
        if from_inactive:
            for name, a in zip(("inactive", "rac_gdp"), src):
                be.set(name, a * (1.0 - n / a.sum()))
        elif preformed:
            cyt = cyt * (1.0 - n / cyt.sum())
            c_loc = cyt[i] / (NA * be.vox_vol)
        else:
            lo = hi = i
            while cyt[lo:hi + 1].sum() < n:
                if lo == 0 and hi == be.n_vox - 1:
                    self.nucleation_log.append(rec)
                    return None
                lo, hi = max(lo - 1, 0), min(hi + 1, be.n_vox - 1)
            window = cyt[lo:hi + 1]
            cyt[lo:hi + 1] = window - window * (n / window.sum())
        mem = be.get("membrane")
        mem[i] += n
        be.set("cytosol", cyt)
        be.set("membrane", mem)
        s = ProtoSpine(location=(i + 0.5) * be.diffL, params=self.P, uid=self._next_uid)
        self._next_uid += 1
        s.optimize(float(n), c_loc, warm=False)
        self.spines.append(s)
        self.spines.sort(key=lambda q: q.location)
        self._apply_rates()
        rec["ok"] = True
        self.nucleation_log.append(rec)
        if self.verbose:
            print(f"t={be.t:.2f} nucleus ({kind}) at {s.location*1e6:.2f} um: "
                  f"{n} dimers, c={c_loc*1e3:.3f} uM")
        return s

    def _free(self, x):
        """True if x is outside every dome's saddle by more than the exclusion distance."""
        e = self.nucleation.exclusion
        return all(not (s.saddle_start - e <= x <= s.saddle_end + e) for s in self.spines)

    def _stochastic_nucleation(self, dt):
        be = self.be
        c = be.get("cytosol") / (NA * be.vox_vol)
        lam = self.nucm.rate_per_area(c) * (np.pi * be.dia * be.diffL) * dt
        hits = np.flatnonzero(self.rng.random(be.n_vox) < -np.expm1(-lam))
        if hits.size == 0:
            return
        self.rng.shuffle(hits)
        for i in hits:
            x = (i + 0.5) * be.diffL
            if self._free(x):
                self.nucleate(x, "stochastic")

    # ------------------------------------------------------------------ setup
    def add_spine(self, location, width=0.5e-6, theta=0.2):
        """Legacy flat dummy seed of the first-order driver (no dimers).  In the
        second-order model it does not grow (NUCLEATION.md section 1); seeds now
        use nucleate()."""
        s = ProtoSpine.dummy_spine(location, self.P, width=width, theta=theta)
        s.uid = self._next_uid
        self._next_uid += 1
        self.spines.append(s)
        self.spines.sort(key=lambda q: q.location)
        self._apply_rates()
        return s

    def _apply_turnover(self):
        T = self.turnover
        self.be.set_rate("turn71", T.k71)
        self.be.set_rate("hydro", T.k_hydro)
        self.be.set_rate("release", T.k_release)

    # --------------------------------------------------------------- helpers
    @staticmethod
    def _runs(mask):
        idx = np.flatnonzero(mask)
        if idx.size == 0:
            return []
        breaks = np.flatnonzero(np.diff(idx) > 1) + 1
        return [r for r in np.split(idx, breaks)]

    def _membrane_count(self):
        m = self.be.get("membrane")
        if self.turnover.gdp_counts and (self.turnover.k_hydro > 0):
            m = m + self.be.get("mem_gdp")
        return m

    def _match(self, loc, prev):
        if not prev:
            return None
        d = [abs(p.location - loc) for p in prev]
        i = int(np.argmin(d))
        return prev[i] if d[i] < max(prev[i].dome_width, 0.25e-6) else None

    def _merge_overlaps(self, spines):
        spines = sorted(spines, key=lambda s: s.location)
        merged = True
        while merged and len(spines) > 1:
            merged = False
            for i in range(len(spines) - 1):
                if spines[i].overlaps(spines[i + 1]):
                    m = ProtoSpine.merge(spines[i], spines[i + 1])
                    self._gather(m, spines[i], spines[i + 1])
                    if self.verbose:
                        print(f"t={self.be.t:.2f} merge {spines[i].location*1e6:.2f}+"
                              f"{spines[i+1].location*1e6:.2f} -> {m.location*1e6:.2f} um")
                    spines[i:i + 2] = [m]
                    self.n_merges += 1
                    merged = True
                    break
        return spines

    @staticmethod
    def _source_span(a, b, runs0):
        """[a, b] widened to every starting bound region (runs0) it overlaps."""
        lo, hi = a, b
        for r0, r1 in runs0:
            if r0 <= b and r1 >= a:
                lo, hi = min(lo, r0), max(hi, r1)
        return lo, hi

    def _move_bound(self, lo, hi, a, b):
        """Move membrane and mem_gdp in voxels lo..hi evenly into a..b."""
        for name in ("membrane", "mem_gdp"):
            v = self.be.get(name)
            tot = v[lo:hi + 1].sum()
            v[lo:hi + 1] = 0.0
            v[a:b + 1] = tot / (b - a + 1)
            self.be.set(name, v)

    def _gather(self, m, a, b):
        """Move the bound dimers of merging domes a, b into the merged dome m.

        m holds a.phitot + b.phitot, but its footprint is narrower than the two
        old domes together. Without this, the next pass of update_shapes counts
        only the dimers inside m's footprint, and those left outside (no binding
        rate there) unbind to the bulk. Membrane and mem_gdp in the union of the
        three footprints are moved, spread evenly, into m's footprint.
        """
        dL, nv = self.be.diffL, self.be.n_vox
        spans = [s.dome_voxels(dL, nv) for s in (a, b, m)]
        lo, hi = min(p[0] for p in spans), max(p[1] for p in spans)
        self._move_bound(lo, hi, *spans[2])

    # -------------------------------------------------------- shape update
    def update_shapes(self):
        be, dL, nv = self.be, self.be.diffL, self.be.n_vox
        mem = self._membrane_count()
        cyt = be.get("cytosol")
        cytc = cyt / (NA * be.vox_vol)
        prev = self.spines
        runs = self._runs(mem > self.mem_min)
        runs0 = [(int(z[0]), int(z[-1])) for z in runs]   # the bound regions at the start
        footprints = None
        new = []
        for it in range(self.n_iter):
            new = []
            for z in runs:
                # count the dimers of every bound region this run touches, not only
                # those inside it: on later passes a run is a dome's footprint,
                # which can be narrower than the region the dome came from
                a, b = self._source_span(int(z[0]), int(z[-1]), runs0)
                memN, cytN = mem[a:b + 1].sum(), cyt[z].sum()
                local = (memN + cytN) / (NA * be.vox_vol * len(z))
                if local <= self.threshold:
                    continue
                loc = z[len(z) // 2] * dL
                old = self._match(loc, prev)
                if old is not None:
                    s = copy.copy(old)
                else:
                    s = ProtoSpine(location=loc, params=self.P, dummy=True, uid=self._next_uid)
                    self._next_uid += 1
                s.location = loc
                s.optimize(memN, cytc[z].mean())
                new.append(s)
            n_before = self.n_merges
            new = self._merge_overlaps(new)
            if self.n_merges > n_before:              # dimers moved by _gather: recount
                mem = self._membrane_count()
            fp = [s.dome_voxels(dL, nv) for s in new]
            if fp == footprints:
                break
            footprints = fp
            runs = [np.arange(a, b + 1) for a, b in fp]
            prev = new
        for s in new:                                  # bring them into the footprint
            a, b = s.dome_voxels(dL, nv)
            lo, hi = self._source_span(a, b, runs0)
            if (lo, hi) != (a, b):
                self._move_bound(lo, hi, a, b)
        if self.nucleation.existence:
            new = self._existence(new, cytc)
        self.spines = new
        self._redistribute()
        self._apply_rates()
        self._log_shapes()

    def _c_far(self, s, cytc):
        """Highest bulk concentration within far_distance beyond the dome's saddle."""
        be, far = self.be, self.nucleation.far_distance
        x = be.x
        side = ((x >= s.saddle_start - far) & (x < s.saddle_start)) | \
               ((x > s.saddle_end) & (x <= s.saddle_end + far))
        return float(cytc[side].max()) if side.any() else float(cytc.max())

    def _existence(self, spines, cytc):
        """Dissolve domes below the 1-dimer floor, and flat patches below N*(c_far).

        A dissolved dome's bound dimers return to the bulk in the voxels it
        covered (membrane -> cytosol, GDP form -> inactive), conserving IRSp53.
        """
        ns = self.nucleation
        keep = []
        for s in spines:
            c_far = self._c_far(s, cytc)
            n_star = float(self.nucm.critical(c_far)[0])
            flat = s.theta < ns.theta_flat
            if s.phitot >= ns.n_floor and not (flat and s.phitot < n_star):
                keep.append(s)
                continue
            why = "floor" if s.phitot < ns.n_floor else "subcritical"
            self._dissolve(s)
            self.dissolution_log.append(dict(time=self.be.t, uid=s.uid, location=s.location,
                                             N=s.phitot, theta=s.theta, c_far=c_far,
                                             n_star=n_star, reason=why))
            if self.verbose:
                print(f"t={self.be.t:.2f} dissolve {s.uid} at {s.location*1e6:.2f} um: N={s.phitot:.1f} "
                      f"({why}; N*={n_star:.1f} at c_far={c_far*1e3:.3f} uM)")
        return keep

    def _dissolve(self, s):
        be = self.be
        i0 = max(int(s.saddle_start // be.diffL), 0)
        i1 = min(int(s.saddle_end // be.diffL), be.n_vox - 1)
        sl = slice(i0, i1 + 1)
        for src, dst in (("membrane", "cytosol"), ("mem_gdp", "inactive")):
            m, d = be.get(src), be.get(dst)
            d[sl] += m[sl]
            m[sl] = 0.0
            be.set(src, m)
            be.set(dst, d)

    def _redistribute(self):
        """magic_diff(): spread membrane molecules uniformly under each dome."""
        for name in ("membrane", "mem_gdp"):
            m = self.be.get(name)
            if not m.any():
                continue
            for s in self.spines:
                a, b = s.dome_voxels(self.be.diffL, self.be.n_vox)
                m[a:b + 1] = m[a:b + 1].sum() / (b - a + 1)
            self.be.set(name, m)

    def _apply_rates(self):
        kf = np.zeros(self.be.n_vox)
        for s in self.spines:
            a, b = s.dome_voxels(self.be.diffL, self.be.n_vox)
            kf[a:b + 1] = s.binding_rate(self.Kb, b - a + 1, self.be.vox_vol)
        self.be.set_rate("bind", kf)

    def _apply_sources(self, t):
        if not self.sources:
            return
        ka = np.zeros(self.be.n_vox)
        for src in self.sources:
            ka += src(self.be.x, t)
        self.be.set_rate("activate", ka)

    # ----------------------------------------------------------------- logs
    def _log_shapes(self):
        S = self.spines
        self.shape_log.append(dict(
            time=self.be.t,
            uid=[s.uid for s in S],
            location=[s.location for s in S],
            phitot=[s.phitot for s in S],
            phi=[s.phi for s in S],
            hmean=[s.H for s in S],
            theta=[s.theta for s in S],
            rp=[s.rp for s in S],
            sstart=[s.saddle_start for s in S],
            height=[s.height for s in S],
            mConc=[s.mem_conc for s in S],
            cConc=[s.conc for s in S],
            energy=[s.energy_kT for s in S],
        ))

    def _log_fields(self):
        self.field_log["t"].append(self.be.t)
        self.field_log["cytosol"].append(self.be.get("cytosol"))
        self.field_log["membrane"].append(self.be.get("membrane"))
        self.field_log["mem_gdp"].append(self.be.get("mem_gdp"))

    # ------------------------------------------------------------------ run
    def run(self, runtime):
        """Advance to `runtime` in steps of record_dt (0.05 s, as plot_save_dt).

        The schedule mirrors the main loop of makeNewSpine.py exactly: seeds are
        created when t > their time, and a shape update follows a step when
        (t - t_last_update) > shape_dt, where t is the accumulated float time at
        the *start* of the step.  With 0.05 s steps, float round-off makes the
        interval alternate between 0.2 and 0.25 s (median 0.25 s in the
        published runs).  This matters close to the existence threshold: it sets
        how long a new seed accumulates before it is first tested.
        """
        eps = 1e-9
        while self.be.t < runtime - eps:
            t = self.be.t
            while self.seeds and t > self.seeds[0].time:
                sd = self.seeds.pop(0)
                self.nucleate(sd.location, "seed" if sd.n is None else "preformed", n=sd.n)
            while self.actions and t > min(a[0] for a in self.actions):
                act = min(self.actions, key=lambda a: a[0])
                self.actions.remove(act)
                act[1](self)
            if self.nucleation.stochastic:
                self._stochastic_nucleation(self.record_dt)
            self._apply_sources(t)
            self.be.advance(self.record_dt)
            if (self.spines or self.shape_log) and (t - self._last_update) > self.shape_dt:
                self.update_shapes()
                self._last_update = t
            self._log_fields()
        return self

    # --------------------------------------------------------------- output
    def save(self, tag, outdir=".", xml=False):
        """Write CSVs in the same layout as makeNewSpine.py so the existing
        figure scripts (fig3.py etc.) can read them, plus an .npz of the fields.

        Time stamps in the CSVs follow makeNewSpine.py: it records the time at
        the *start* of each record_dt step although the data are taken at its
        end, so CSV times are (true time - record_dt).  shape_log / field_log
        keep the true times.

        xml=True also writes <tag>cytosol.xml and <tag>membrane.xml (molecule
        numbers per voxel per record) in the writeXML.py format, which fig3.py
        needs for panels D-H when it rebuilds xml_cache/.
        """
        import os
        os.makedirs(outdir, exist_ok=True)
        base = os.path.join(outdir, tag)
        log = self.shape_log
        lag = self.record_dt
        pd.DataFrame([r["time"] - lag for r in log]).to_csv(base + "shapeTimes.csv")
        pd.DataFrame({"time": np.asarray(self.field_log["t"]) - lag}).to_csv(base + "chemTimes.csv")
        if xml:
            for name in ("cytosol", "membrane"):
                _write_xml_td(self.field_log[name], base + name + ".xml")
        for key, fname in (("phi", "phi"), ("hmean", "hmean"), ("theta", "theta"), ("rp", "rp"),
                           ("sstart", "sstart"), ("location", "locations"), ("mConc", "mConc"),
                           ("cConc", "cConc"), ("phitot", "phitot"), ("height", "height"),
                           ("uid", "uid")):
            pd.DataFrame([r[key] for r in log]).to_csv(base + fname + ".csv")
        np.savez_compressed(base + "fields.npz", x=self.be.x,
                            **{k: np.asarray(v) for k, v in self.field_log.items()})
        return base

    def n_spines_history(self):
        """(times, number of spines) at each shape update."""
        return np.array([r["time"] for r in self.shape_log]), \
            np.array([len(r["uid"]) for r in self.shape_log])


def _write_xml_td(rows, filename):
    """Same file format as writeXML.writeXML_td() in the figure folders, but it
    always writes a fresh file (writeXML appends to an existing one)."""
    import os
    import xml.etree.ElementTree as ET
    tagname = os.path.basename(filename)
    root = ET.Element("Data")
    for i, row in enumerate(rows):
        e = ET.SubElement(root, "time_d" + str(i) + tagname)
        e.text = "".join(str(float(v)) + " " for v in row) + "\n"
    ET.ElementTree(root).write(filename)
