#!/usr/bin/env python3
"""Write the job list for a Fig 5 parameter screen (run it with run_screen.sh).

The screen looks for settings with both nucleation and loss of spines at a
density of about 1 per um. It varies:

  mu0    binding free energy (kcal/mol). Sets the bulk level c* below which a
         dome loses dimers: about 15, 34, 80 and 180 nM at -4.5, -4.0, -3.5
         and -3.0 (khat 40, k_agg -60), nearly independent of dome size.
         The nucleation driving force depends on c/c*, so raising c* also
         slows nucleation unless the bulk rises too.
  edge   edge energy of a nucleus (kT); with c/c* it sets the nucleation rate.
  k71    turnover of bound IRSp53 (1/s). Without it a dome is a permanent sink
         and grows until the bulk falls to c*; with it a dome's size follows
         its supply, so it shrinks when the bulk falls and is lost when it
         drops below the critical size N*.
  dimer  total IRSp53_dimer (mM), which scales the activated bulk.
  bfreq  burst rate (Hz) of the panel C-I stimulus.

Combinations whose predicted nucleation rate, at the bulk level that dimer is
expected to give, is far too low (nothing forms) or far too high (the
dendrite fills at once) are left out; --all keeps them.

Writes runs/<name>/jobs.txt (one command per line) and runs/<name>/params.csv.

Usage: python3 make_screen.py --name screen3 [--seeds 0 1] [--runtime 400]
(the presets are in PRESETS)
The commands in jobs.txt are relative to this folder, so the folder can be copied anywhere.
"""
import argparse
import itertools
import os
import shlex
import sys
import warnings

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fig5_model as M                                     # noqa: E402

# Each screen: the grid of options, the fixed options, and whether to filter
# combinations on the predicted nucleation rate.
PRESETS = {
    # overnight 13-14 Dec 2026: c* (mu0) x edge x turnover x dimer x burst rate
    "screen2": dict(grid=dict(mu0=[-4.5, -4.0, -3.5, -3.0], edge=[2.5, 3.0, 3.5, 4.0, 4.5],
                              k71=[0.0, 0.1, 0.3, 1.0], dimer=[5e-3, 10e-3, 20e-3],
                              bfreq=[0.5, 0.25], kcat=[50.0]),
                    runtime=200.0, seeds=[0, 1], filter=True, max_wall=6 * 3600.0),
    # sustained turnover at a physiological 2 uM IRSp53 (<= ~950 dimers per um
    # of dendrite): faster membrane binding (kb; nucleation rate is
    # proportional to it, equilibria unchanged), a higher activated bulk
    # (kcat, burst rate), lower edge energy, slower turnover, 400 s runs.
    "screen3": dict(grid=dict(mu0=[-4.5, -4.0], edge=[3.0, 3.25, 3.5],
                              k71=[0.02, 0.05, 0.1], dimer=[2e-3], kb=[40.0, 400.0],
                              bfreq=[0.5, 1.0], kcat=[100.0, 200.0]),
                    runtime=400.0, seeds=[0, 1], filter=False, max_wall=12 * 3600.0),
    # 14 Dec 2026, after the Rac fix (turnover now returns Rac to Rac_GDP;
    # screens 2-3 lost it). With Rac kept, domes grow on a supply that keeps
    # rising for ~300 s (CaMKII, tau ~94 s), so: faster turnover to cap dome
    # size (<= 2000 dimers), lower kcat / burst rate, and each set started both
    # empty and pre-loaded at 1 per um (preload 0 / 1) to bracket the steady state.
    "screen4": dict(grid=dict(mu0=[-4.5, -4.0], edge=[3.0, 3.5], k71=[0.02, 0.05, 0.1, 0.3],
                              dimer=[2e-3], kb=[400.0], bfreq=[0.25, 0.5], kcat=[50.0, 100.0],
                              preload=[0.0, 1.0]),
                    runtime=400.0, seeds=[0], filter=False, max_wall=12 * 3600.0,
                    extra=dict(checkpoint_dt=50.0)),
    # 15 Dec 2026: screen4 gave stable spines with almost no loss under
    # stationary input. Try for loss and competition with (a) non-stationary
    # input: each 5 um stretch switches its input on/off, mean dwell mod_T s
    # (0 = stationary), same mean rate; (b) less IRSp53 and/or Rac (>= 1 uM).
    "screen5": dict(grid=dict(mu0=[-4.5, -4.0], edge=[3.0, 3.5], k71=[0.05, 0.1, 0.3],
                              dimer=[1e-3, 2e-3], rac=[1e-3, 2e-3], kb=[400.0],
                              bfreq=[0.5], kcat=[100.0], mod_T=[0.0, 20.0, 60.0, 150.0]),
                    runtime=500.0, seeds=[0, 1], filter=False, max_wall=14 * 3600.0,
                    extra=dict(checkpoint_dt=50.0)),
    # 15 Dec 2026: ageing domes (Rac_GTP hydrolysis to a GDP rim that leaves
    # slowly, GTP-gated recruitment, death when the GTP core < N*), no k71,
    # and faster CaMKII (decay 80, 40 or 20 s, by script for now). Short tests
    # (khydro 0.05-0.1, krel 0.002-0.005) gave deaths of age from ~30 s on at
    # ~0.6 domes per um, but domes of 1000-3200 dimers: khydro 0.2 and
    # gate_h 2 (which gave ~1000-1700) are there to bring them down;
    # krel 0.02 is the control where domes should persist (h 1).
    "screen6": dict(grid=dict(mu0=[-4.5, -4.0], edge=[3.5], k71=[0.0],
                              khydro=[0.05, 0.1, 0.2], krel=[0.002, 0.005, 0.02],
                              gate_h=[1.0, 2.0], camk_tau=[80.0, 40.0, 20.0],
                              dimer=[2e-3], kb=[400.0], bfreq=[0.5], kcat=[100.0],
                              mod_T=[0.0, 60.0]),
                    runtime=400.0, seeds=[0, 1], filter=False, max_wall=14 * 3600.0,
                    extra=dict(checkpoint_dt=50.0)),
    # 16 Dec 2026 (overnight): ageing domes aimed at ~60 s lifetimes
    # (experimental range 10-120 s; screen6 gave life ~ 3/khydro, so khydro
    # 0.03-0.07) with steeper gating to keep domes <= ~2000 dimers; CaMKII as
    # in the .g file; uniform input along the whole dendrite (uniform_pattern:
    # the same rate per um everywhere, correlated in 20-30 um), at the paper's
    # 0.1 /s/um and half that; Tiam kcat 100 and the .g file's 50. A local
    # check (kcat 100, 2 uM, 0.1 /s/um) gave ~53 domes on 50 um by 6 s and
    # ~30 s wall per simulated s, so 600 s jobs take ~5-6 h: 240 jobs = two
    # rounds on 128 cores. Ordered so that kcat 50 starts last.
    "screen7": dict(grid=dict(kcat=[100.0, 50.0], dimer=[2e-3], mu0=[-4.5], edge=[3.5],
                              k71=[0.0], kb=[400.0], bfreq=[1.0], rate_um=[0.1, 0.05],
                              khydro=[0.025, 0.03, 0.04, 0.05, 0.07], gate_h=[2.0, 3.0, 4.0],
                              krel=[0.002, 0.01]),
                    runtime=600.0, seeds=[0, 1], filter=False, max_wall=5.5 * 3600.0,
                    extra=dict(checkpoint_dt=50.0)),
    # 17 Dec 2026, overnight: slower membrane (un)binding Kb (slower core
    # exchange and nucleation; does a dying dome's hotspot disperse before a
    # successor forms there?), CaMKII 20 s, glutamate D, a gentler gate,
    # input rate, rim release, correlation off, long runs, chem-only spread.
    # Dissolving domes release everything as IRSp53_dimer + Rac_GDP (core_to
    # inactive, the default). A block's grid overrides the base grid.
    "screen8": dict(grid=dict(kcat=[100.0], dimer=[2e-3], mu0=[-4.5], edge=[3.5], k71=[0.0],
                              bfreq=[1.0], rate_um=[0.1], gate_h=[2.0], krel=[0.01],
                              khydro=[0.04], kb=[4.0]),
                    runtime=600.0, seeds=[0, 1], filter=False, max_wall=5.5 * 3600.0,
                    extra=dict(checkpoint_dt=50.0),
                    blocks=[
                        # H: long runs, first so they start in the first wave (seeds 10-11:
                        # tags distinct from block A's)
                        dict(name="H_long", grid=dict(kb=[4.0, 10.0], khydro=[0.06], kcat=[200.0]),
                             seeds=[10, 11], runtime=1200.0, max_wall=12 * 3600.0),
                        dict(name="A_kb", grid=dict(kb=[0.4, 1.0, 4.0, 10.0], khydro=[0.04, 0.06, 0.08],
                                                    kcat=[100.0, 200.0]), seeds=[0, 1, 2]),
                        dict(name="B_camk20", grid=dict(camk_tau=[20.0], kb=[0.4, 1.0, 4.0, 10.0],
                                                        khydro=[0.04, 0.06, 0.08], kcat=[200.0])),
                        dict(name="C_kb400", grid=dict(kb=[400.0], khydro=[0.04], kcat=[100.0]),
                             seeds=[0, 1, 2]),
                        dict(name="J_glu100_kb400", grid=dict(glu_d=[100.0], kb=[400.0], khydro=[0.04],
                                                              kcat=[100.0]), seeds=[0, 1, 2]),
                        dict(name="J_glu100", grid=dict(glu_d=[100.0], kb=[4.0, 10.0], khydro=[0.06],
                                                        kcat=[200.0])),
                        dict(name="D_h1", grid=dict(gate_h=[1.0], kb=[1.0, 4.0, 10.0],
                                                    khydro=[0.04, 0.06, 0.08], kcat=[100.0, 200.0])),
                        dict(name="E_rate", grid=dict(rate_um=[0.05, 0.2], kb=[1.0, 4.0, 10.0],
                                                      khydro=[0.06], kcat=[200.0])),
                        dict(name="G_rim", grid=dict(rim_w=[20.0], krel=[0.025], kb=[4.0, 10.0],
                                                     khydro=[0.04, 0.06], kcat=[200.0])),
                        dict(name="I_nocorr", grid=dict(kb=[4.0, 10.0], khydro=[0.06], kcat=[200.0]),
                             extra=dict(no_corr=True)),
                        # F: chem only (no domes: edge 30, no seeds, no ageing)
                        dict(name="F_chemonly", grid=dict(edge=[30.0], khydro=[0.0], kb=[400.0],
                                                          glu_d=[300.0, 100.0], camk_tau=[96.0, 20.0]),
                             seeds=[0], runtime=240.0, extra=dict(no_seeds=True)),
                    ]),
    # 18 Dec 2026: Kb <= 1 only (the user: Kb in the hundreds is unreasonable).
    # (1) A death test separate from nucleation: c_far = the mean over the 2 um
    # bands beyond the saddle (not the max, which sees the dome's own hotspot
    # and gives N* ~ 10) with a larger edge energy or a multiple of N*, so that
    # young domes in low supply die (a selection stage) and lifetime depends
    # on the supply around a dome; nucleation edge 3.5 or 2.5 (more births,
    # for spacing 1-2 um). (2) Correlation encoding: zone correlation q 0.2
    # (default) or 1 (synchronous), x CaMKII total 1 / 0.5 / 0.25 (PP1 x4 for
    # the lower two: 3x the single-voxel coincidence gain, memory 17-31 s).
    "screen9": dict(grid=dict(kcat=[100.0], dimer=[2e-3], mu0=[-4.5], edge=[3.5], k71=[0.0],
                              bfreq=[1.0], rate_um=[0.1], gate_h=[2.0], krel=[0.01],
                              khydro=[0.06], kb=[1.0]),
                    runtime=600.0, seeds=[0, 1], filter=False, max_wall=6 * 3600.0,
                    extra=dict(checkpoint_dt=50.0),
                    blocks=[
                        dict(name="A_death_edge", grid=dict(kb=[0.4, 1.0], khydro=[0.04, 0.06, 0.08],
                                                            edge=[3.5, 2.5], death_edge=[5.0, 7.0]),
                             extra=dict(death_c="mean")),
                        dict(name="A0_control", grid=dict(kb=[0.4, 1.0], khydro=[0.04, 0.06, 0.08],
                                                          edge=[2.5])),
                        dict(name="D_death_mult", grid=dict(kb=[0.4, 1.0], khydro=[0.06],
                                                            death_mult=[3.0, 10.0]),
                             extra=dict(death_c="mean")),
                        dict(name="B_ck1", grid=dict(corr_q=[0.2, 1.0])),
                        dict(name="B_ck0.5", grid=dict(corr_q=[0.2, 1.0], camkii=[0.5], pp1=[4.0])),
                        dict(name="B_ck0.25", grid=dict(corr_q=[0.2, 1.0], camkii=[0.25], pp1=[4.0])),
                        dict(name="B_nocorr", grid=dict(camkii=[1.0, 0.25], pp1=[4.0]),
                             extra=dict(no_corr=True)),
                        dict(name="C_death_ck", grid=dict(khydro=[0.04, 0.06], camkii=[0.5], pp1=[4.0],
                                                          death_edge=[7.0]),
                             extra=dict(death_c="mean")),
                        # chem only (no domes): the same correlation x CaMKII grid
                        dict(name="F_chem_ck1", grid=dict(edge=[30.0], khydro=[0.0], corr_q=[0.2, 1.0]),
                             seeds=[0], runtime=240.0, extra=dict(no_seeds=True)),
                        dict(name="F_chem_ck", grid=dict(edge=[30.0], khydro=[0.0], corr_q=[0.2, 1.0],
                                                         camkii=[0.5, 0.25], pp1=[4.0]),
                             seeds=[0], runtime=240.0, extra=dict(no_seeds=True)),
                    ]),
    # 18 Dec 2026, overnight: the transient regime. Half the input rate (0.05
    # bursts/s per synapse and per um of background), CaMKII x0.25 with a 20 s
    # turn-off, so active IRSp53 swings (0.12-0.6 uM chem-only) instead of
    # sitting at the Rac ceiling; the zone either synchronous (corr_q 1: all 10
    # synapses burst together) or independent Poisson (no_corr). Chem-only, the
    # synchronous zone spent 27% of the time above 1.5x the background median
    # of active IRSp53, the Poisson zone 0%. Domes: edge 2.5 (spacing 1-2 um,
    # size < 2000 in screen9), Kb <= 1, the driver's death test.
    "screen10": dict(grid=dict(kcat=[100.0], dimer=[2e-3], mu0=[-4.5], edge=[2.5], k71=[0.0],
                               bfreq=[1.0], rate_um=[0.05], gate_h=[2.0], krel=[0.01],
                               khydro=[0.06], kb=[1.0], camkii=[0.25], camk_tau=[20.0]),
                     runtime=900.0, seeds=[0, 1, 2], filter=False, max_wall=10 * 3600.0,
                     extra=dict(checkpoint_dt=50.0),
                     blocks=[
                         # E first, so the long runs start in the first wave
                         dict(name="E_long", grid=dict(corr_q=[1.0]), seeds=[10, 11], runtime=1800.0,
                              max_wall=16 * 3600.0),
                         dict(name="E_long_nc", grid=dict(), seeds=[10, 11], runtime=1800.0,
                              max_wall=16 * 3600.0, extra=dict(no_corr=True)),
                         dict(name="A_sync", grid=dict(corr_q=[1.0], kb=[0.4, 1.0], khydro=[0.04, 0.06]),
                              seeds=[0, 1, 2, 3]),
                         dict(name="A_pois", grid=dict(kb=[0.4, 1.0], khydro=[0.04, 0.06]),
                              seeds=[0, 1, 2, 3], extra=dict(no_corr=True)),
                         dict(name="A_sync_ck1", grid=dict(corr_q=[1.0], kb=[0.4, 1.0], khydro=[0.04, 0.06],
                                                           camkii=[1.0], camk_tau=[96.0]), seeds=[0, 1, 2, 3]),
                         dict(name="A_pois_ck1", grid=dict(kb=[0.4, 1.0], khydro=[0.04, 0.06],
                                                           camkii=[1.0], camk_tau=[96.0]),
                              seeds=[0, 1, 2, 3], extra=dict(no_corr=True)),
                         dict(name="B_rac_sync", grid=dict(corr_q=[1.0], rac=[3e-3, 4e-3])),
                         dict(name="B_rac_pois", grid=dict(rac=[3e-3, 4e-3]), extra=dict(no_corr=True)),
                         dict(name="C_rate_sync", grid=dict(corr_q=[1.0], rate_um=[0.025, 0.1])),
                         dict(name="C_rate_pois", grid=dict(rate_um=[0.025, 0.1]), extra=dict(no_corr=True)),
                         dict(name="D_bn2_sync", grid=dict(corr_q=[1.0], burst_n=[2])),
                         dict(name="D_bn2_pois", grid=dict(burst_n=[2]), extra=dict(no_corr=True)),
                         dict(name="D_bn2_sync_ck1", grid=dict(corr_q=[1.0], burst_n=[2], camkii=[1.0],
                                                               camk_tau=[96.0])),
                         dict(name="D_bn2_pois_ck1", grid=dict(burst_n=[2], camkii=[1.0], camk_tau=[96.0]),
                              extra=dict(no_corr=True)),
                         # F: chem only (no domes)
                         dict(name="F_chem_sync", grid=dict(corr_q=[1.0], edge=[30.0], khydro=[0.0]),
                              seeds=[0], runtime=600.0, extra=dict(no_seeds=True)),
                         dict(name="F_chem_pois", grid=dict(edge=[30.0], khydro=[0.0]),
                              seeds=[0], runtime=600.0, extra=dict(no_seeds=True, no_corr=True)),
                         dict(name="F_chem_sync_ck1", grid=dict(corr_q=[1.0], edge=[30.0], khydro=[0.0],
                                                                camkii=[1.0], camk_tau=[96.0]),
                              seeds=[0], runtime=600.0, extra=dict(no_seeds=True)),
                         dict(name="F_chem_pois_ck1", grid=dict(edge=[30.0], khydro=[0.0], camkii=[1.0],
                                                                camk_tau=[96.0]),
                              seeds=[0], runtime=600.0, extra=dict(no_seeds=True, no_corr=True)),
                     ]),
    # screen11: correlated-with-jitter zone (--corr-p participation, --jitter
    # s.d. in s) vs independent Poisson (corr_p 0), same per-synapse rate
    "screen11": dict(grid=dict(kcat=[100.0], dimer=[2e-3], mu0=[-4.5], edge=[2.5], k71=[0.0],
                               bfreq=[1.0], rate_um=[0.05], gate_h=[2.0], krel=[0.01],
                               khydro=[0.04], kb=[0.4, 1.0], camkii=[0.25], camk_tau=[20.0]),
                     runtime=900.0, seeds=[0, 1, 2], filter=False, max_wall=10 * 3600.0,
                     extra=dict(checkpoint_dt=50.0),
                     blocks=[
                         dict(name="E_long", grid=dict(corr_p=[0.0, 0.7], jitter=[0.1], kb=[0.4]),
                              seeds=[10, 11], runtime=1800.0, max_wall=16 * 3600.0),
                         dict(name="A_jit", grid=dict(corr_p=[0.45, 0.7], jitter=[0.03, 0.1]),
                              seeds=[0, 1, 2, 3]),
                         dict(name="A_pois", grid=dict(corr_p=[0.0]), seeds=[0, 1, 2, 3]),
                         dict(name="A_kh06", grid=dict(corr_p=[0.0, 0.7], jitter=[0.1], khydro=[0.06])),
                         dict(name="B_j300", grid=dict(corr_p=[0.45, 0.7], jitter=[0.3])),
                         dict(name="C_sync", grid=dict(corr_p=[1.0], jitter=[0.0], kb=[0.4])),
                         dict(name="D_bn2", grid=dict(corr_p=[0.0, 0.45, 0.7], jitter=[0.1], burst_n=[2])),
                         dict(name="F_chem", grid=dict(corr_p=[0.0, 0.45, 0.7], jitter=[0.1], edge=[30.0],
                                                       khydro=[0.0], kb=[1.0]),
                              seeds=[0], runtime=600.0, extra=dict(no_seeds=True)),
                     ]),
    # screen12: 1 or 2 pulses per burst x easier nucleation (edge 2.0, 2.25) x
    # Tiam kcat 20-200, correlated-with-jitter zone vs Poisson, 10 seeds;
    # for Fig 5 panels B (Poisson, C vs NC) and G-I (C vs NC over kcat)
    "screen12": dict(grid=dict(kcat=[20.0, 50.0, 100.0, 200.0], dimer=[2e-3], mu0=[-4.5],
                               edge=[2.0, 2.25], k71=[0.0], bfreq=[1.0], rate_um=[0.05],
                               gate_h=[2.0], krel=[0.01], khydro=[0.04], kb=[0.4], camkii=[0.25],
                               camk_tau=[20.0], burst_n=[1, 2]),
                     runtime=900.0, seeds=list(range(10)), filter=False, max_wall=5 * 3600.0,
                     extra=dict(checkpoint_dt=50.0),
                     blocks=[
                         dict(name="corr", grid=dict(corr_p=[0.7], jitter=[0.1])),
                         dict(name="pois", grid=dict(corr_p=[0.0])),
                     ]),
    # screen13: glutamate clearance (tau 10 ms, 8000 molecules/pulse, 4 pulses),
    # which removes the 1/t spillover tail behind screen12's end dip and spurious
    # Poisson-zone excess; CaMKII back at 70 uM (camkii 1) with pp1 x5 and CaM
    # off-rate x5 or x7 (single-voxel decay ~15 or ~10 s). Tiam kcat 20-200 x
    # edge 2.0-2.5, correlated-with-jitter zone vs Poisson, 10 seeds.
    "screen13": dict(grid=dict(kcat=[20.0, 50.0, 100.0, 200.0], dimer=[2e-3], mu0=[-4.5],
                               edge=[2.0, 2.25, 2.5], k71=[0.0], bfreq=[1.0], rate_um=[0.05],
                               gate_h=[2.0], krel=[0.01], khydro=[0.04], kb=[0.4], camkii=[1.0],
                               pp1=[5.0], camoff=[5.0, 7.0], glu_tau=[0.01], burst_n=[4]),
                     runtime=900.0, seeds=list(range(10)), filter=False, max_wall=5 * 3600.0,
                     extra=dict(checkpoint_dt=50.0),
                     blocks=[
                         dict(name="corr", grid=dict(corr_p=[0.7], jitter=[0.1])),
                         dict(name="pois", grid=dict(corr_p=[0.0])),
                     ]),
    # prod1: Fig 5 production with IRSp53_activation.g (CaMKII rates x5 in the
    # .g, so no --pp1/--camoff): edge 2.0, Tiam kcat 20, 50, 200 (D-I; 50 is the
    # reference for B, C), correlated zone (P 0.7, jitter 100 ms) and Poisson
    # control, 20 seeds: 120 jobs, one wave on 128 cores. Screen13 runs at these
    # settings took 3.4-4.9 h; --max-wall 8 h.
    # 22 Dec 2026: khat 80, mu0 -6.0 (paramset v2 of Figs 1-3): domes curve
    # within a few hundred dimers (khat 40 left them flat below ~600), and mu0
    # -6.0 keeps the nucleation threshold where khat 40, mu0 -4.5 had it. A 200 s
    # test (seed 5) ran at the screen13 speed.
    "prod1": dict(grid=dict(kcat=[20.0, 50.0, 200.0], dimer=[2e-3], mu0=[-6.0], khat=[80.0],
                            edge=[2.0], k71=[0.0], bfreq=[1.0], rate_um=[0.05],
                            gate_h=[2.0], krel=[0.01], khydro=[0.04], kb=[0.4], camkii=[1.0],
                            glu_tau=[0.01], burst_n=[4]),
                  runtime=900.0, seeds=list(range(20)), filter=False, max_wall=8 * 3600.0,
                  extra=dict(checkpoint_dt=50.0),
                  blocks=[
                      dict(name="corr", grid=dict(corr_p=[0.7], jitter=[0.1])),
                      dict(name="pois", grid=dict(corr_p=[0.0])),
                  ]),
}
FIXED = dict(chem_dx=0.2, dt=1e-3)
# Activated bulk (mM) expected per mM of IRSp53_dimer, for the screen2 filter.
# (screen1 reached 0.2-0.45 uM with 5 uM dimer without turnover; with
# turnover screen2 settled at ~0.05 uM, so this overestimates it there.)
BULK_PER_DIMER = 0.06
RATE_MIN, RATE_MAX = 1e-4, 30.0      # nucleations per um of dendrite per s
MAX_SPINES = 150                     # 3 per um: stop a run that fills the dendrite


def nucleation_rate(mu0, edge, conc, kb=M.KB, khat=M.KHAT):
    """Predicted nucleations per um of dendrite per s at bulk conc (mM)."""
    from protospine_2nd_order.energy import PAPER_PARAMS
    from protospine_2nd_order.nucleation import Nucleation, NucleationModel
    P = PAPER_PARAMS["v2"].with_(khat_kT=khat, k_agg=M.KAGG, mu0_kcal=mu0)
    nm = NucleationModel(P, Nucleation(stochastic=True, edge_kT=edge), Kb=kb,
                         dend_dia=M.DIA)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return float(nm.rate_per_area(conc)) * np.pi * M.DIA * 1e-6


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--name", default="screen3", choices=list(PRESETS))
    ap.add_argument("--seeds", type=int, nargs="+", help="default: the preset's")
    ap.add_argument("--runtime", type=float, help="default: the preset's")
    ap.add_argument("--all", action="store_true", help="keep every combination")
    ap.add_argument("--python", default="python3")
    a = ap.parse_args()
    pre = PRESETS[a.name]
    GRID = pre["grid"]
    seeds = a.seeds or pre["seeds"]
    runtime = a.runtime or pre["runtime"]
    rel = os.path.join("runs", a.name)          # jobs run from this folder (run_screen.sh)
    out = os.path.join(HERE, rel)
    os.makedirs(out, exist_ok=True)
    rows, cache = [], {}
    # a preset is one grid, or blocks: each a grid over the base grid, with its
    # own seeds, runtime, max_wall and extra options if given
    blocks = pre.get("blocks") or [dict(name="", grid={})]
    jobs = []
    for blk in blocks:
        bgrid = dict(GRID, **blk["grid"])
        bseeds = a.seeds or blk.get("seeds", seeds)
        bruntime = a.runtime or blk.get("runtime", runtime)
        bwall = blk.get("max_wall", pre["max_wall"])
        bextra = dict(pre.get("extra", {}), **blk.get("extra", {}))
        keys = list(bgrid)
        brows = []
        for vals in itertools.product(*bgrid.values()):
            p = dict(zip(keys, vals))
            k = (p["mu0"], p["edge"], p["dimer"], p.get("kb", M.KB), p.get("khat", M.KHAT))
            if k not in cache:
                cache[k] = nucleation_rate(p["mu0"], p["edge"], BULK_PER_DIMER * p["dimer"], k[3], k[4])
            p["pred_rate"] = cache[k]
            p["kept"] = a.all or not pre["filter"] or RATE_MIN <= p["pred_rate"] <= RATE_MAX
            for seed in bseeds:
                brows.append(dict(p, seed=seed, block=blk["name"], runtime=bruntime,
                                  **{kk: v for kk, v in bextra.items() if kk != "checkpoint_dt"}))
        bdf = pd.DataFrame(brows)
        rows += brows
        for r in bdf[bdf.kept].itertuples():
            args = dict(pattern="main", seed=r.seed, kcat=r.kcat, runtime=bruntime,
                        chem_dx=FIXED["chem_dx"], dt=FIXED["dt"], edge=r.edge, dimer=r.dimer,
                        bfreq=r.bfreq, mu0=r.mu0, k71=r.k71, max_spines=MAX_SPINES,
                        max_wall=bwall, out=rel)
            for kk in bgrid:                  # any other option in the grid (kb, preload, ...)
                if kk not in args:
                    args[kk] = getattr(r, kk)
            args.update(bextra)               # fixed run_fig5 options of this preset/block
            cmd = [a.python, "run_fig5.py"]
            for kk, v in args.items():
                if v is True:                 # an on/off option
                    cmd += ["--" + kk.replace("_", "-")]
                elif v is not False:
                    cmd += ["--" + kk.replace("_", "-"), f"{v:g}" if isinstance(v, float) else str(v)]
            jobs.append(" ".join(shlex.quote(c) for c in cmd))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out, "params.csv"), index=False)
    with open(os.path.join(out, "jobs.txt"), "w") as f:
        f.write("\n".join(jobs) + "\n")
    print(f"{len(jobs)} jobs of {len(df)} combinations -> {out}/jobs.txt")
    tab = df.drop_duplicates(["mu0", "edge", "dimer"]).pivot_table(
        index=["mu0", "edge"], columns="dimer", values="pred_rate")
    print("predicted nucleations per um per s (columns: IRSp53_dimer, mM):")
    print(tab.map(lambda v: f"{v:.1e}").to_string())


if __name__ == "__main__":
    main()
