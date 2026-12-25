# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""
Reaction-diffusion backends for a 1-D dendrite.

Both backends expose the same small interface used by dendrite.Dendrite:

    n_vox, diffL, vox_vol, t
    get(name) / set(name, n_array)          molecule numbers per voxel
    set_rate(rname, k_array)                per-voxel first-order rate (1/s)
    advance(dt)

Species (all per voxel):
    cytosol   : active IRSp53 in the bulk (diffusing)          [as in the paper]
    membrane  : Rac1.GTP.IRSp53 bound in the dome membrane       [as in the paper]
    inactive  : inactive IRSp53 (dimer) in the bulk (diffusing)
    mem_gdp   : Rac1.GDP.IRSp53 still in the membrane           [turnover option 7.2]
    rac_gdp   : Rac1.GDP released to the bulk (diffusing)       [turnover options 7.1/7.2]

Reactions (first order; k may vary per voxel where marked *):
    bind*     : cytosol  -> membrane          kf from the spine energy
    unbind    : membrane -> cytosol           Kb (40/s in all figures)
    activate* : inactive -> cytosol           local activation by upstream RD (Rac/Tiam...)
    deact     : cytosol  -> inactive          basal inactivation
    turn71*   : membrane -> inactive + rac_gdp            (option 7.1)
    hydro*    : membrane -> mem_gdp                        (option 7.2, GTP hydrolysis)
    release*  : mem_gdp  -> inactive + rac_gdp             (option 7.2)

The figures used only bind/unbind (activate=0, turnover off).
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import solve_banded

NA = 6.022140e23
SPECIES = ("cytosol", "membrane", "inactive", "mem_gdp", "rac_gdp")
# reaction name -> (substrate, products)
REACTIONS = {
    "bind": ("cytosol", ("membrane",)),
    "unbind": ("membrane", ("cytosol",)),
    "activate": ("inactive", ("cytosol",)),
    "deact": ("cytosol", ("inactive",)),
    "turn71": ("membrane", ("inactive", "rac_gdp")),
    "hydro": ("membrane", ("mem_gdp",)),
    "release": ("mem_gdp", ("inactive", "rac_gdp")),
}


class _Base:
    def __init__(self, length=20e-6, dia=1e-6, diffL=20e-9):
        self.length, self.dia, self.diffL = length, dia, diffL
        self.n_vox = int(round(length / diffL))
        self.vox_vol = np.pi * (0.5 * dia) ** 2 * diffL
        self.x = (np.arange(self.n_vox) + 0.5) * diffL
        self.t = 0.0

    def conc(self, name):
        """mol/m^3 (== mM)."""
        return self.get(name) / (NA * self.vox_vol)


class NumpyRD(_Base):
    """Small, dependency-free RD solver (Strang splitting).

    Diffusion: backward Euler (unconditionally stable, tridiagonal, no-flux ends).
    Reactions: backward Euler on the per-voxel linear system (batched 5x5 solve),
    which is L-stable for the very fast binding rates (kf can exceed 1e4/s).
    """

    def __init__(self, length=20e-6, dia=1e-6, diffL=20e-9, D=None, init_conc=None,
                 rates=None, dt=1e-3):
        super().__init__(length, dia, diffL)
        D = {"cytosol": 0.4e-12, "inactive": 0.4e-12, "rac_gdp": 1e-12, **(D or {})}
        self.D = {s: D.get(s, 0.0) for s in SPECIES}
        self.n = {s: np.zeros(self.n_vox) for s in SPECIES}
        for s, c in (init_conc or {}).items():
            self.n[s][:] = c * NA * self.vox_vol
        self.k = {r: np.zeros(self.n_vox) for r in REACTIONS}
        for r, v in {"unbind": 40.0, **(rates or {})}.items():
            self.k[r][:] = v
        self.dt = dt
        self._ab = {}
        self._idx = {s: i for i, s in enumerate(SPECIES)}

    def get(self, name):
        return self.n[name].copy()

    def set(self, name, arr):
        self.n[name][:] = arr

    def set_rate(self, rname, k):
        self.k[rname][:] = k

    def _diff_matrix(self, D, dt):
        key = (D, dt)
        if key not in self._ab:
            a = D * dt / self.diffL**2
            ab = np.zeros((3, self.n_vox))
            ab[0, 1:] = -a
            ab[2, :-1] = -a
            ab[1, :] = 1 + 2 * a
            ab[1, 0] = ab[1, -1] = 1 + a
            self._ab[key] = ab
        return self._ab[key]

    def _react(self, dt):
        active = [r for r in REACTIONS if self.k[r].any()]
        if set(active) <= {"bind", "unbind"}:
            # closed-form backward Euler for the cytosol <-> membrane pair
            a, b = dt * self.k["bind"], dt * self.k["unbind"]
            c, m = self.n["cytosol"], self.n["membrane"]
            det = 1.0 + a + b
            c_new = ((1.0 + b) * c + b * m) / det
            self.n["membrane"][:] = (a * c + (1.0 + a) * m) / det
            self.n["cytosol"][:] = c_new
            return
        m = len(SPECIES)
        A = np.zeros((self.n_vox, m, m))       # dn/dt = A n
        for r, (sub, prods) in REACTIONS.items():
            k = self.k[r]
            if not np.any(k):
                continue
            i = self._idx[sub]
            A[:, i, i] -= k
            for p in prods:
                A[:, self._idx[p], i] += k
        M = np.eye(m)[None] - dt * A
        y = np.stack([self.n[s] for s in SPECIES], axis=1)
        y = np.linalg.solve(M, y[..., None])[..., 0]
        for s in SPECIES:
            self.n[s][:] = np.maximum(y[:, self._idx[s]], 0.0)

    def _diffuse(self, dt):
        for s, D in self.D.items():
            if D > 0:
                self.n[s][:] = solve_banded((1, 1), self._diff_matrix(D, dt), self.n[s])

    def advance(self, T):
        nsteps = max(1, int(round(T / self.dt)))
        h = T / nsteps
        for _ in range(nsteps):
            self._react(0.5 * h)
            self._diffuse(h)
            self._react(0.5 * h)
        self.t += T


class MooseRD(_Base):
    """MOOSE (Ksolve + Dsolve on a CylMesh) implementation of the same system.

    Per-voxel rates are delivered to each Reac through a BufPool -> Function ->
    Reac.setNumKf link, the same mechanism that chemModel.py used, but the value
    is computed in Python once per shape update instead of being re-evaluated
    by MOOSE Functions every chemical timestep.

    `extra_chem(compt_path)` is an optional callable run before the solvers are
    built.  Use it to add an upstream signalling network that produces active
    IRSp53: it may create reactions whose products/substrates are the pools
    <compt>/cytosol, <compt>/inactive, <compt>/rac_gdp etc., or set
    `activate` rates through set_rate().  See load_kkit_into() for loading an
    existing kkit model such as acc49_IR_v4_high_RT.g.
    """

    def __init__(self, length=20e-6, dia=1e-6, diffL=20e-9, D=None, init_conc=None,
                 rates=None, dt=1e-3, path="/rd", method="gsl", extra_chem=None):
        import moose
        self.moose = moose
        super().__init__(length, dia, diffL)
        if moose.exists(path):
            moose.delete(path)
        moose.Neutral(path)
        c = moose.CylMesh(path + "/dend")
        c.x0, c.x1 = 0.0, length
        c.r0 = c.r1 = 0.5 * dia
        c.diffLength = diffL
        self.cp = c.path
        D = {"cytosol": 0.4e-12, "inactive": 0.4e-12, "rac_gdp": 1e-12, **(D or {})}
        self.pools = {}
        for s in SPECIES:
            p = moose.Pool(f"{self.cp}/{s}")
            p.diffConst = D.get(s, 0.0)
            p.concInit = (init_conc or {}).get(s, 0.0)
            self.pools[s] = p
        self.reacs, self.kpool = {}, {}
        consts = {"unbind": 40.0, **(rates or {})}
        for r, (sub, prods) in REACTIONS.items():
            rc = moose.Reac(f"{self.cp}/{r}")
            moose.connect(rc, "sub", self.pools[sub], "reac")
            for pr in prods:
                moose.connect(rc, "prd", self.pools[pr], "reac")
            rc.Kb = 0.0
            # every reaction gets a per-voxel driver so any of them can be patterned
            kp = moose.BufPool(f"{self.cp}/k_{r}")
            kp.concInit = 0.0
            f = moose.Function(f"{kp.path}/f")
            f.expr = "x0"
            moose.connect(kp, "nOut", f.x[0], "input")
            moose.connect(f, "valueOut", rc, "setNumKf")
            self.reacs[r], self.kpool[r] = rc, kp
        if extra_chem is not None:
            extra_chem(self.cp)
        ks = moose.Ksolve(self.cp + "/ksolve")
        ks.method = method
        ds = moose.Dsolve(self.cp + "/dsolve")
        st = moose.Stoich(self.cp + "/stoich")
        st.compartment, st.ksolve, st.dsolve = c, ks, ds
        st.reacSystemPath = self.cp + "/##"
        for i in range(10, 19):
            moose.setClock(i, dt)
        moose.reinit()
        n = len(moose.vec(self.pools["cytosol"].path).n)
        assert n == self.n_vox, (n, self.n_vox)
        for r, v in consts.items():
            self.set_rate(r, v)

    def get(self, name):
        return np.array(self.moose.vec(self.pools[name].path).n)

    def set(self, name, arr):
        self.moose.vec(self.pools[name].path).n = np.asarray(arr, float)

    def set_rate(self, rname, k):
        k = np.broadcast_to(np.asarray(k, float), (self.n_vox,)).copy()
        v = self.moose.vec(self.kpool[rname].path)
        v.nInit = k
        v.n = k

    def advance(self, T):
        self.moose.start(T)
        self.t += T


def load_kkit_into(kkit_file, compt_path, rename=None):
    """Load a kkit (.g) model and move its pools/reactions into `compt_path`.

    rename maps model pool names onto the backend species, e.g.
        {"cytosol": "cytosol", "IRSp53_dimer": "inactive"}
    so that the model's own activation chemistry (Rac/Tiam/CaMKII -> cyt_act_reac)
    feeds the IRSp53 pools that the proto-spine driver reads.  Pools with the
    same name as a backend species are merged by re-wiring their reactions.
    """
    import moose
    lib = "/library_kkit"
    if moose.exists(lib):
        moose.delete(lib)
    moose.Neutral(lib)
    moose.loadModel(kkit_file, lib + "/m", "ee")
    kin = moose.element(lib + "/m/kinetics")
    rename = rename or {}
    # 1. remember concInit (conc is preserved across a move only if we restore it)
    concs = {p.path: p.concInit for p in moose.wildcardFind(kin.path + "/##[ISA=PoolBase]")}
    # 2. re-wire reactions that touch pools which map onto existing backend pools
    for model_name, species in rename.items():
        src = moose.element(f"{kin.path}/{model_name}") if moose.exists(f"{kin.path}/{model_name}") \
            else moose.wildcardFind(f"{kin.path}/##/{model_name}")[0]
        dst = moose.element(f"{compt_path}/{species}")
        _rewire(src, dst)
        dst.concInit = concs[src.path]
        moose.delete(src)
    # 3. move everything else across
    for child in [moose.element(c) for c in kin.children]:
        if child.name in ("info", "mesh") or child.className in ("CubeMesh",):
            continue
        moose.move(child.path, compt_path)
    for path, ci in concs.items():
        new = path.replace(kin.path, compt_path)
        if moose.exists(new):
            moose.element(new).concInit = ci


def _rewire(src, dst):
    """Connect every reaction/enzyme that uses `src` as sub or prd to `dst` instead."""
    import moose
    n = 0
    # NB: in MOOSE 4 'ReacBase' is not an ISA class; Reac and EnzBase are.
    for reac in moose.wildcardFind("/library_kkit/##[ISA=Reac]") + \
            moose.wildcardFind("/library_kkit/##[ISA=EnzBase]"):
        for side in ("sub", "prd"):
            for p in reac.neighbors[side]:
                if moose.element(p).path == src.path:
                    moose.connect(reac, side, dst, "reac")
                    n += 1
    for f in moose.wildcardFind("/library_kkit/##[ISA=Function]"):
        for v in moose.wildcardFind(f.path + "/##[ISA=Variable]"):
            for p in v.neighbors["input"]:
                if moose.element(p).path == src.path:
                    print(f"load_kkit_into: WARNING Function {f.path} reads {src.name}; not rewired")
    return n
