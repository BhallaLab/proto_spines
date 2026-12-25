#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Run one Fig 5 simulation (fig5_model.py) with a heartbeat log.

Writes, in --out (default runs/):
  <tag>.log         one line per simulated second (time, wall time, spines,
                    nucleations, dissolutions, merges, dimers per spine,
                    peak Ca, bulk IRSp53, bound IRSp53)
  <tag>pulses.csv   the glutamate pulses (t, x, y, source)
  <tag>*.csv, <tag>fields.npz   the driver's output (Dendrite.save): one row per
                    shape update for each spine quantity; fields every FIELD_DT
  <tag>events.csv   nucleations, dissolutions, mergers and drops (domes
                     lost below the detection threshold, absorbed or renamed)
All but the log are written every --checkpoint-dt simulated seconds (default
50) as well as at the end, so a running screen can be summarised.

Usage:
  python3 run_fig5.py --pattern main --seed 0 --kcat 50 --runtime 200
  python3 run_fig5.py --pattern pair --spacing 2 --freq 1 --nb 8
Options --chem-dx, --elec-dx (um), --dt (s) change the numerics.
"""
import argparse
import os
import sys
import time
import traceback

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fig5_model as M                                     # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--pattern", choices=["main", "pair", "prepair"], default="main",
                    help="prepair: --nb1 bursts at site 1 from 1 s and a seed there at --seed1-t; "
                         "then --nb bursts at site 2 only, from --gap s after the seed")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--kcat", type=float, default=50.0, help="Tiam1/Enz_Tiam kcat (1/s)")
    ap.add_argument("--runtime", type=float, default=200.0)
    ap.add_argument("--spacing", type=float, default=2.0, help="pair: um")
    ap.add_argument("--freq", type=float, default=1.0, help="pair: bursts per s")
    ap.add_argument("--nb", type=int, default=8, help="pair: number of bursts")
    ap.add_argument("--nb1", type=int, default=8, help="prepair: bursts at site 1")
    ap.add_argument("--basal-tiam", type=float, default=0.0,
                    help="uniform background: Tiam_Rev_Reac Kb (1/s), a basal Tiam1 activation "
                         "everywhere (0.003 / 0.01 / 0.03 hold active IRSp53 at ~0.016 / 0.049 / "
                         "0.125 uM after ~20 s)")
    ap.add_argument("--freq1", type=float, default=None,
                    help="prepair: burst rate (Hz) at site 1; default --freq")
    ap.add_argument("--first1", type=float, default=1.0,
                    help="prepair: time (s) of the first site 1 burst")
    ap.add_argument("--seed-n", type=float, default=0.0,
                    help="prepair: seeds are pre-formed domes of this many dimers (0: critical nucleus)")
    ap.add_argument("--seed1-n", type=float, default=0.0,
                    help="prepair: site 1 seed size (dimers); default --seed-n")
    ap.add_argument("--seed-pool", choices=("cytosol", "inactive"), default="cytosol",
                    help="bulk a pre-formed seed is taken from: active (cytosol) or "
                         "inactive IRSp53 + Rac_GDP")
    ap.add_argument("--infuse2", type=float, default=0.0,
                    help="prepair: add this many active IRSp53 (from IRSp53_inactive + Rac_GDP) "
                         "at site 2, spread over --infuse-w um, --infuse-t s after site 2's first "
                         "burst, and place a critical nucleus there 0.05 s later (replaces the "
                         "timed site 2 seed)")
    ap.add_argument("--infuse-t", type=float, default=5.0)
    ap.add_argument("--nuc2-n", type=float, default=0.0,
                    help="with --infuse2: site 2 nucleus of this many dimers (taken from "
                         "--seed-pool); 0: a critical nucleus from the local bulk")
    ap.add_argument("--infuse-w", type=float, default=0.4)
    ap.add_argument("--no-stochastic", action="store_true",
                    help="no chance nucleation: domes start only at the seeds")
    ap.add_argument("--seed2-t", type=float, default=None,
                    help="prepair: seed site 2 at this time (s), with or without bursts there")
    ap.add_argument("--elevate", type=float, default=0.0,
                    help="raise free active IRSp53 everywhere by this much (uM) at t = 0, taking "
                         "it from IRSp53_inactive and Rac_GDP (the excess decays, tau ~4 s)")
    ap.add_argument("--seed1-t", type=float, default=6.0, help="prepair: seed time at site 1 (s)")
    ap.add_argument("--gap", type=float, default=5.0,
                    help="prepair: site 2 bursts start this long after the site 1 seed (s)")
    ap.add_argument("--seed-site2", type=int, default=0,
                    help="prepair: also seed site 2 just after its k-th burst (0: no seed)")
    ap.add_argument("--chem-dx", type=float, default=M.CHEM_DX * 1e6, help="um")
    ap.add_argument("--elec-dx", type=float, default=M.ELEC_DX * 1e6, help="um")
    ap.add_argument("--dt", type=float, default=M.CHEM_DT, help="chemDt = diffDt (s)")
    ap.add_argument("--edge", type=float, default=M.EDGE_KT, help="nucleus edge energy (kT)")
    ap.add_argument("--dimer", type=float, default=M.DIMER_CONC, help="IRSp53_inactive (mM)")
    ap.add_argument("--bfreq", type=float, default=1.0, help="main: burst rate (Hz)")
    ap.add_argument("--mu0", type=float, default=M.MU0_KCAL, help="binding free energy (kcal/mol)")
    ap.add_argument("--kagg", type=float, default=M.KAGG, help="aggregation coefficient k_agg")
    ap.add_argument("--khat", type=float, default=M.KHAT, help="curvature-mismatch rigidity (kT)")
    ap.add_argument("--threshold", type=float, default=M.THRESHOLD,
                    help="driver's dome detection threshold (mM, local bound + free)")
    ap.add_argument("--kb", type=float, default=M.KB, help="membrane (un)binding rate constant (1/s)")
    ap.add_argument("--k71", type=float, default=0.0, help="turnover of bound IRSp53 (1/s)")
    ap.add_argument("--khydro", type=float, default=0.0,
                    help="ageing domes: Rac_GTP hydrolysis of bound IRSp53 (1/s); 0: off")
    ap.add_argument("--krel", type=float, default=0.0,
                    help="ageing domes: release of the bound GDP form (1/s)")
    ap.add_argument("--gate-h", type=float, default=1.0,
                    help="ageing domes: binding rate x (1 - GDP fraction)^gate-h")
    ap.add_argument("--core-n", type=float, default=M.CORE_N,
                    help="ageing domes: floor of the GTP-core existence test (dimers)")
    ap.add_argument("--core-to", choices=("inactive", "active"), default="inactive",
                    help="ageing domes: where a dissolved dome's GTP core goes (active: "
                         "screens 6-7, which re-seeded a dome on the spot)")
    ap.add_argument("--rim-w", type=float, default=0.0,
                    help="ageing domes: release only from an edge band this wide (nm); 0: whole dome")
    ap.add_argument("--glu-d", type=float, default=300.0,
                    help="glutamate diffusion constant (um^2/s); 300 = the paper's 1e3 x ECD")
    ap.add_argument("--glu-tau", type=float, default=None,
                    help="glutamate clearance time constant (s); default none (free diffusion for 2 s)")
    ap.add_argument("--source", type=float, default=M.SOURCE,
                    help="glutamate molecules per pulse")
    ap.add_argument("--no-corr", action="store_true",
                    help="uniform input: the 20-30 um zone uncorrelated too (independent Poisson)")
    ap.add_argument("--corr-q", type=float, default=None,
                    help="uniform input: correlation q of the 20-30 um zone (default ~0.2; 1 = synchronous)")
    ap.add_argument("--corr-p", type=float, default=None,
                    help="uniform input: correlated-with-jitter zone, each synapse joining each "
                         "reference event with this probability (0 = independent Poisson; "
                         "replaces --corr-q's bin switching)")
    ap.add_argument("--jitter", type=float, default=0.0,
                    help="uniform input with --corr-p: s.d. of each synapse's burst time about "
                         "the reference event (s)")
    ap.add_argument("--burst-n", type=int, default=M.BURST_N,
                    help="pulses per burst (100 Hz); fewer = less glutamate per burst")
    ap.add_argument("--burst-dt", type=float, default=M.BURST_DT,
                    help="interval between the pulses of a burst (s): 0.01 = 100 Hz, 0.025 = 40 Hz")
    ap.add_argument("--single", action="store_true",
                    help="prepair: no spine at site 1 (Supp Fig 4: site 2 alone)")
    ap.add_argument("--syn-dx", type=float, default=1.0,
                    help="uniform input: spacing of the zone's synapses (um), centred in the zone")
    ap.add_argument("--death-c", choices=("max", "mean"), default="max",
                    help="ageing domes: c_far of the GTP-core death test (max = driver's; mean over 2 um bands)")
    ap.add_argument("--death-edge", type=float, default=None,
                    help="ageing domes: edge energy (kT) of N* in the death test (default --edge)")
    ap.add_argument("--death-mult", type=float, default=1.0,
                    help="ageing domes: death when core < max(core-n, death-mult x N*)")
    ap.add_argument("--camkii", type=float, default=1.0,
                    help="total CaMKII x this (test only)")
    ap.add_argument("--tiam", type=float,
                    help="total Tiam (mM; the .g file has 2e-3)")
    ap.add_argument("--pp1", type=float, default=1.0,
                    help="CaMKII: PP1 dephosphorylation Vmax multiplier on top of the .g file, "
                         "which already has x5 (test only; needs --rate-test)")
    ap.add_argument("--camoff", type=float, default=1.0,
                    help="CaMKII: CaM off-rate multiplier on top of the .g file, which already "
                         "has x5 (test only; needs --rate-test)")
    ap.add_argument("--rate-test", action="store_true",
                    help="allow --pp1/--camoff other than 1")
    ap.add_argument("--rate-um", type=float, default=0.0,
                    help="main: uniform input along the whole dendrite at this many bursts per s "
                         "per um, correlated in 20-30 um (uniform_pattern); 0: the paper's "
                         "pattern set by --bfreq")
    ap.add_argument("--camk-tau", type=float,
                    help="removed 20 Dec 2026 (its table was relative to acc49_IR_v4_high_RT.g)")
    ap.add_argument("--max-spines", type=int, help="stop if there are more domes than this")
    ap.add_argument("--max-wall", type=float, help="stop after this many wall seconds")
    ap.add_argument("--checkpoint-dt", type=float, default=50.0,
                    help="write the results so far every this many simulated s")
    ap.add_argument("--mod-T", type=float, default=0.0,
                    help="non-stationary input: each 5 um stretch switches on/off with mean dwell "
                         "mod-T s (0: stationary)")
    ap.add_argument("--rac", type=float, default=None, help="total Rac (mM); default the model's 2 uM")
    ap.add_argument("--preload", type=float, default=0.0,
                    help="start with pre-formed domes at this density (per um) over 10-40 um at 6 s, "
                         "in place of the two seeds")
    ap.add_argument("--preload-n", type=float, default=M.PRELOAD_N,
                    help="dimers per pre-formed dome (taken from the inactive pool)")
    ap.add_argument("--no-seeds", action="store_true", help="no seeded nuclei")
    ap.add_argument("--out", default=os.path.join(HERE, "runs"))
    ap.add_argument("--tag")
    a = ap.parse_args()
    from protospine_2nd_order.dendrite import SpineSeed
    if a.camk_tau is not None:
        sys.exit("--camk-tau was removed: IRSp53_activation.g has the CaMKII rates "
                 "(tau ~15 s); screens 1-13 used it with acc49_IR_v4_high_RT.g")
    if (a.pp1, a.camoff) != (1.0, 1.0) and not a.rate_test:
        sys.exit("--pp1/--camoff multiply the rates of IRSp53_activation.g, which already has "
                 "PP1 x5 and CaM off x5 (screens 1-13 passed x5 to the old .g); "
                 "add --rate-test to scale further")

    M.BURST_N = a.burst_n                                  # read by _bursts at pattern time
    M.BURST_DT = a.burst_dt
    M.SOURCE = a.source                                    # likewise
    if a.pattern == "main":
        if a.rate_um > 0:
            pulses, info = M.uniform_pattern(a.seed, a.rate_um, a.runtime,
                                             corr_C=0.0 if a.no_corr else None, corr_q=a.corr_q,
                                             syn_dx=a.syn_dx, corr_p=a.corr_p,
                                             jitter=a.jitter)
        else:
            pulses, info = M.main_pattern(a.seed, bfreq=a.bfreq, runtime=a.runtime, mod_T=a.mod_T)
        seed_t = 6.0                                       # settle 1 s + spine_create_delay 5 s
        stim = f"ru{a.rate_um:g}_" if a.rate_um > 0 else f"bf{a.bfreq:g}_"
        tag = a.tag or (f"main_kcat{a.kcat:g}_e{a.edge:g}_dim{a.dimer*1e3:g}_{stim}"
                        f"mu{a.mu0:g}_kagg{a.kagg:g}_khat{a.khat:g}_k71{a.k71:g}_"
                        + (f"kb{a.kb:g}_" if a.kb != M.KB else "") +
                        (f"thr{a.threshold:g}_" if a.threshold != M.THRESHOLD else "") +
                        (f"pre{a.preload:g}n{a.preload_n:g}_" if a.preload else "") +
                        (f"mod{a.mod_T:g}_" if a.mod_T else "") +
                        (f"rac{a.rac*1e3:g}_" if a.rac is not None else "") +
                        (f"kh{a.khydro:g}kr{a.krel:g}h{a.gate_h:g}c{a.core_n:g}{'ci' if a.core_to == 'inactive' else ''}"
                         f"{f'rim{a.rim_w:g}' if a.rim_w else ''}_"
                         if a.khydro else "") +
                        (f"tiam{a.tiam*1e3:g}_" if a.tiam is not None else "") +
                        (f"glu{a.glu_d:g}_" if a.glu_d != 300.0 else "") +
                        (f"gtau{a.glu_tau * 1e3:g}_" if a.glu_tau else "") +
                        (f"src{a.source:g}_" if a.source != 8000.0 else "") +
                        ("nocorr_" if a.no_corr else "") +
                        (f"q{a.corr_q:g}_" if a.corr_q is not None else "") +
                        (f"P{a.corr_p:g}j{a.jitter*1e3:g}_" if a.corr_p is not None else "") +
                        (f"sdx{a.syn_dx:g}_" if a.syn_dx != 1.0 else "") +
                        (f"bn{a.burst_n}_" if a.burst_n != 4 else "") +
                        (f"bdt{a.burst_dt * 1e3:g}_" if a.burst_dt != 0.01 else "") +
                        (f"d{a.death_c}e{a.death_edge if a.death_edge is not None else a.edge:g}m{a.death_mult:g}_"
                         if (a.death_c, a.death_edge, a.death_mult) != ("max", None, 1.0) else "") +
                        (f"pp{a.pp1:g}co{a.camoff:g}_" if (a.pp1, a.camoff) != (1.0, 1.0) else "") +
                        (f"ck{a.camkii:g}_" if a.camkii != 1.0 else "") +
                        f"seed{a.seed}_dx{a.chem_dx:g}_dt{a.dt:g}_")
    elif a.pattern == "pair":
        pulses, info = M.pair_pattern(a.spacing * 1e-6, a.freq, a.nb)
        seed_t = 6.0
        tag = a.tag or f"pair_sp{a.spacing:g}_f{a.freq:g}_nb{a.nb}_dx{a.chem_dx:g}_dt{a.dt:g}_"
    else:
        first2 = a.seed1_t + a.gap
        pulses, info = M.prepair_pattern(a.spacing * 1e-6, a.freq, a.nb, first=first2, nb1=a.nb1,
                                         first1=a.first1, freq1=a.freq1, grid=a.chem_dx * 1e-6)
        seed_t = a.seed1_t
        tag = a.tag or (f"prepair_sp{a.spacing:g}_f{a.freq:g}_nb{a.nb}_nbA{a.nb1}_g{a.gap:g}_"
                        f"{f'el{a.elevate:g}_' if a.elevate else ''}"
                        f"{f'bt{a.basal_tiam:g}_' if a.basal_tiam else ''}"
                        f"{'det_' if a.no_stochastic else ''}"
                        f"{f'sn{a.seed_n:g}_' if a.seed_n else ''}"
                        f"{f'sA{a.seed1_n:g}_' if a.seed1_n else ''}"
                        f"{'spI_' if a.seed_pool == 'inactive' else ''}"
                        f"{f'inf{a.infuse2:g}t{a.infuse_t:g}_' if a.infuse2 else ''}"
                        f"{f'nc{a.nuc2_n:g}_' if a.nuc2_n else ''}"
                        f"{f'f1t{a.first1:g}_' if a.first1 != 1.0 else ''}"
                        f"{f'fA{a.freq1:g}_' if a.freq1 else ''}"
                        f"{f's2t{a.seed2_t:g}_' if a.seed2_t is not None else ''}"
                        f"{f's2b{a.seed_site2}_' if a.seed_site2 else ''}dx{a.chem_dx:g}_dt{a.dt:g}_")
    os.makedirs(a.out, exist_ok=True)
    base = os.path.join(a.out, tag)
    pd.DataFrame(pulses, columns=["t", "x", "y", "source"]).to_csv(base + "pulses.csv", index=False)
    with open(base + ".log", "w", buffering=1) as log:
        print(f"# {' '.join(sys.argv)}", file=log)
        t0 = time.time()
        be = M.JarRD(elec_dx=a.elec_dx * 1e-6, chem_dx=a.chem_dx * 1e-6, chem_dt=a.dt,
                     kcat_tiam=a.kcat, dimer_conc=a.dimer, rac_conc=a.rac,
                     pp1=a.pp1, camoff=a.camoff, tiam_conc=a.tiam,
                     camkii=a.camkii)
        glu = M.GluInput(be, pulses, glu_d=a.glu_d * 1e-12, glu_tau=a.glu_tau)
        if a.basal_tiam > 0:                       # uniform, deterministic background activity
            be.moose.vec(be.chem + "IRSp53_gr/Tiam_Rev_Reac").Kb = a.basal_tiam
            print(f"# basal Tiam1 activation: Tiam_Rev_Reac Kb {a.basal_tiam:g} /s", file=log)
        if a.elevate > 0:                          # global initial elevation of active IRSp53
            add = a.elevate * 1e-3 * M.NA * be.vox_vol
            ina, rac = be.get("inactive"), be.get("rac_gdp")
            add = np.minimum(add, np.minimum(ina, rac))
            be.set("cytosol", be.get("cytosol") + add)
            be.set("inactive", ina - add)
            be.set("rac_gdp", rac - add)
            print(f"# elevated active IRSp53 by {add.mean() / (1e-3 * M.NA * be.vox_vol):.3f} uM",
                  file=log)
        if a.pattern == "prepair":                  # spine at site 1 from t = 0; site 2 by the input
            sn = a.seed_n or None
            seeds = [] if a.single else [SpineSeed(seed_t, info["seeds"][0], n=a.seed1_n or sn)]
            if a.seed2_t is not None:
                seeds.append(SpineSeed(a.seed2_t, info["seeds"][1], n=sn))
            elif a.seed_site2:                     # 50 ms after its k-th burst
                seeds.append(SpineSeed(float(info["stim_t"][a.seed_site2 - 1]) + 0.05, info["seeds"][1], n=sn))
        else:
            seeds = [] if a.no_seeds else [SpineSeed(seed_t, x) for x in info["seeds"]]
        if a.preload:
            seeds = M.preload_seeds(a.preload, a.preload_n, t=seed_t)   # once the bulk is up
        d = M.make_dendrite(be, seed=a.seed, seeds=seeds, stochastic=not a.no_stochastic,
                            edge_kT=a.edge, mu0=a.mu0,
                            kagg=a.kagg, khat=a.khat, k71=a.k71, kb=a.kb, threshold=a.threshold,
                            k_hydro=a.khydro, k_release=a.krel, gate_h=a.gate_h, core_n=a.core_n,
                            core_to=a.core_to, rim_w=a.rim_w * 1e-9, death_c=a.death_c,
                            death_edge=a.death_edge, death_mult=a.death_mult)
        d.seed_pool = a.seed_pool
        if a.pattern == "prepair" and a.infuse2 > 0:
            t_inf, x2 = first2 + a.infuse_t, info["seeds"][1]

            def infuse(dd, n=a.infuse2, w=a.infuse_w * 1e-6):
                b_ = dd.be
                xc = (np.arange(b_.n_vox) + 0.5) * b_.diffL
                sel = np.abs(xc - x2) <= w / 2 + 1e-12
                if not sel.any():
                    sel[int(np.clip(x2 // b_.diffL, 0, b_.n_vox - 1))] = True
                ina, rac, cyt = b_.get("inactive"), b_.get("rac_gdp"), b_.get("cytosol")
                add = np.zeros(b_.n_vox)
                add[sel] = n / sel.sum()
                add = np.minimum(add, np.minimum(ina, rac))
                b_.set("cytosol", cyt + add)
                b_.set("inactive", ina - add)
                b_.set("rac_gdp", rac - add)
                print(f"# t {b_.t:.2f} s: infused {add.sum():.0f} active IRSp53 at site 2 over "
                      f"{sel.sum()} voxels", file=log, flush=True)

            d.actions.append((t_inf, infuse))
            d.seeds.append(SpineSeed(t_inf + 0.05, x2, n=a.nuc2_n or None))
            d.seeds.sort(key=lambda q: q.time)
            print(f"# site 2: infusion of {a.infuse2:g} active IRSp53 over {a.infuse_w:g} um at "
                  f"{t_inf:g} s, {'%g-dimer' % a.nuc2_n if a.nuc2_n else 'critical'} nucleus at {t_inf + 0.05:g} s", file=log)
        print(f"# built in {time.time() - t0:.1f} s: {be.n_vox} voxels, {len(be.compts)} "
              f"compartments, {len(pulses)} pulses", file=log)
        def save():
            d.save(tag, a.out)
            pd.DataFrame([r.get("gdp_frac", []) for r in d.shape_log]).to_csv(base + "gdpfrac.csv")
            ev = [dict(r, event="nucleation") for r in d.nucleation_log] + \
                 [dict(r, event="dissolution") for r in d.dissolution_log] + \
                 [dict(r, event="merge") for r in (d.merge_log or [])] + \
                 [dict(r, event="drop") for r in (d.drop_log or [])]
            pd.DataFrame(ev).to_csv(base + "events.csv", index=False)

        try:
            wall, why = M.run(d, glu, a.runtime, log=log, max_spines=a.max_spines,
                              max_wall=a.max_wall, checkpoint=save,
                              checkpoint_dt=a.checkpoint_dt)
        except Exception:
            print("# failed: " + traceback.format_exc().replace("\n", "\n# "), file=log)
            raise
        finally:
            save()
        print(f"# done: {wall:.0f} s wall for {d.be.t:g} of {a.runtime:g} s"
              + (f" (stopped: {why})" if why else ""), file=log)


if __name__ == "__main__":
    main()
