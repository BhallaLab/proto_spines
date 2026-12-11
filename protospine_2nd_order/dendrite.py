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
"""
from __future__ import annotations

import copy
from dataclasses import dataclass, field
from typing import Callable, List, Optional, Sequence

import numpy as np
import pandas as pd

from .energy import EnergyParams, ProtoSpine, NA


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
    time: float
    location: float
    width: float = 0.5e-6
    theta: float = 0.2


class Dendrite:
    def __init__(self, backend, params: Optional[EnergyParams] = None, Kb: float = 40.0,
                 threshold: float = 4e-4, shape_dt: float = 0.2,
                 n_iter: int = 6, mem_min: float = 0.1, seeds: Sequence[SpineSeed] = (),
                 sources: Sequence[Callable] = (), turnover: Optional[Turnover] = None,
                 record_dt: float = 0.05, verbose: bool = False):
        self.be = backend
        self.P = params or EnergyParams()
        self.Kb, self.threshold, self.shape_dt = Kb, threshold, shape_dt
        self.n_iter, self.mem_min = n_iter, mem_min
        self.seeds = sorted(seeds, key=lambda s: s.time)
        self.sources = list(sources)
        self.turnover = turnover or Turnover()
        self.record_dt = record_dt
        self.verbose = verbose
        self.spines: List[ProtoSpine] = []
        self._next_uid = 0
        self._last_update = -np.inf
        self.n_merges = 0
        self.shape_log = []        # one dict per shape update
        self.field_log = {"t": [], "cytosol": [], "membrane": [], "mem_gdp": []}
        self.be.set_rate("unbind", Kb)
        self._apply_turnover()

    # ------------------------------------------------------------------ setup
    def add_spine(self, location, width=0.5e-6, theta=0.2):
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
                    if self.verbose:
                        print(f"t={self.be.t:.2f} merge {spines[i].location*1e6:.2f}+"
                              f"{spines[i+1].location*1e6:.2f} -> {m.location*1e6:.2f} um")
                    spines[i:i + 2] = [m]
                    self.n_merges += 1
                    merged = True
                    break
        return spines

    # -------------------------------------------------------- shape update
    def update_shapes(self):
        be, dL, nv = self.be, self.be.diffL, self.be.n_vox
        mem = self._membrane_count()
        cyt = be.get("cytosol")
        cytc = cyt / (NA * be.vox_vol)
        prev = self.spines
        runs = self._runs(mem > self.mem_min)
        footprints = None
        new = []
        for it in range(self.n_iter):
            new = []
            for z in runs:
                memN, cytN = mem[z].sum(), cyt[z].sum()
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
            new = self._merge_overlaps(new)
            fp = [s.dome_voxels(dL, nv) for s in new]
            if fp == footprints:
                break
            footprints = fp
            runs = [np.arange(a, b + 1) for a, b in fp]
            prev = new
        self.spines = new
        self._redistribute()
        self._apply_rates()
        self._log_shapes()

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
                self.add_spine(sd.location, sd.width, sd.theta)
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
