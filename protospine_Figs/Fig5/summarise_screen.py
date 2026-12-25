#!/usr/bin/env python3
# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Summarise a Fig 5 screen: one row per run, ranked by how close it is to
the target (nucleation and loss, ~1 spine per um).

Usage: python3 summarise_screen.py runs/prod1 [--top 40]

Writes <dir>/summary.csv. Per run:
  status       done / stopped (too many spines, wall time) / failed / running
  t_end        simulated time reached (s)
  sp_max, t_sp_max, sp_end   number of domes: most, when, at the end
  dens_end     domes per um over STIM_SPAN (the 30 um that gets input) at the end
  nuc          random nucleations; nuc_late: those after 50 s
  lost         domes that disappeared after LOSS_AFTER s (dissolved or merged)
  life_lost    median lifetime (s) of the lost domes
  flicker      domes that lived less than MIN_LIFE s (abortive nuclei)
  lost5, life5 as lost, life_lost, for domes that lived at least MIN_LIFE s
  drops, absorbs   all domes dropped below the detection threshold / absorbed
               into another dome's footprint without a logged merger (since the
               drop log; NaN before)
  by_merge, by_collapse, by_drop, by_absorb, by_fade
               lost5 split by cause: absorbed by a merger
               (logged since screen3; earlier runs count them as 'fade'),
               dissolved by the existence rule, or no longer detected (its
               bound IRSp53 fell below the detection level)
  sp_late      mean number of domes over the second half of the run
  dens_late    sp_late per um over STIM_SPAN
  born_late    domes born in the second half that lived at least MIN_LIFE s
  N_med_end    median dimers per dome at the end
  bulk_end     mean activated IRSp53 at the end (uM)
  supply, B_win, sustain   over SUPPLY_WIN: supply F = dB/dt + k71 B to the
               domes (dimers/s), mean bound B, and S = F / (k71 B), the
               fraction of the domes' turnover that the supply replaces
  sp_trend     mean domes in the last quarter minus the third quarter (drift)
  birth_rate   born_late per s of the second half
  score        0 is best: |log2(dens_late / 1 per um)|, +2 if no lost5,
               +1 if no born_late (sustained turnover at the target density)
"""
import argparse
import glob
import os
import re
import shlex

import numpy as np
import pandas as pd

STIM_SPAN = 30.0        # um, 10-40 um
LOSS_AFTER = 10.0       # s, ignore seeds dissolved at placement
TARGET_DENSITY = 1.0    # per um
SUPPLY_WIN = (15.0, 45.0)   # s, window for the supply / sustain estimate
MIN_LIFE = 5.0          # s, shorter-lived domes count as abortive nuclei
OPTS = ["kcat", "edge", "dimer", "bfreq", "mu0", "kagg", "khat", "k71", "kb", "threshold", "preload", "preload_n", "mod-T", "rac", "khydro", "krel", "gate-h", "core-n",
        "pp1", "camoff", "camk-tau", "rate-um", "glu-d", "glu-tau", "source", "rim-w", "tiam", "seed",
        "camkii", "corr-q", "death-c", "death-edge", "death-mult", "burst-n", "syn-dx", "corr-p", "jitter"]
CHOICES = {"death-c": {"max": 0.0, "mean": 1.0}}   # string options, coded as numbers
FLAGS = ["no-corr", "no-seeds"]            # on/off options: 1 if given


def parse_cmd(header):
    argv = shlex.split(header.lstrip("# ").strip())
    p = {}
    for i, a in enumerate(argv):
        if a.startswith("--") and a[2:] in OPTS and i + 1 < len(argv):
            v = argv[i + 1]
            p[a[2:]] = CHOICES[a[2:]][v] if a[2:] in CHOICES else float(v)
        elif a.startswith("--") and a[2:] in FLAGS:
            p[a[2:]] = 1.0
    return p


def heartbeat(line):
    f = {"t": float(line.split()[1])}
    f["spines"] = int(re.search(r"spines +(\d+)", line).group(1))
    f["N"] = eval(re.search(r"N (\[.*?\])", line).group(1))
    f["bulk"] = float(re.search(r"cyt mean ([\d.]+)", line).group(1))
    f["wall"] = float(re.search(r"wall +([\d.]+)", line).group(1))
    m = re.search(r"bound (\d+)", line)
    f["bound"] = float(m.group(1)) if m else np.nan
    m = re.search(r"f mean ([\d.]+)", line)           # ageing domes: mean GDP fraction
    f["fgdp"] = float(m.group(1)) if m else np.nan
    return f


# Zones (um) for the zone columns: the correlated input zone, the uncorrelated
# background, and the rest (no input in main_pattern; the 5 um at each sealed
# end in uniform_pattern). Analysed stretch: corr + bg.
ZONES_MAIN = {"corr": [(25, 35)], "bg": [(10, 25), (35, 41)], "ends": [(0, 10), (41, 50)]}
ZONES_UNI = {"corr": [(20, 30)], "bg": [(5, 20), (30, 45)], "ends": [(0, 5), (45, 50)]}


def zone_stats(base, zones, aged_uids):
    """Per zone: time-averaged density over the second half (dens_<z>, per um),
    median lifetime of domes that died of age after living >= MIN_LIFE s
    (life_<z>), and deaths of age per um per s over the second half
    (death_<z>). A dome belongs to the zone of its mean position."""
    try:
        uid = pd.read_csv(base + "uid.csv", index_col=0).values
        loc = pd.read_csv(base + "locations.csv", index_col=0).values
        ts = pd.read_csv(base + "shapeTimes.csv", index_col=0).iloc[:, 0].values
    except (FileNotFoundError, pd.errors.EmptyDataError, IndexError):
        return {}
    if len(ts) < 2 or uid.shape[1] == 0:
        return {}
    L = {k: sum(b - a for a, b in v) for k, v in zones.items()}

    def zone(x):
        for k, v in zones.items():
            if any(a <= x < b for a, b in v):
                return k
        return "ends"
    T = ts[-1]
    half = 0.5 * T
    life, cnt = {}, {k: [] for k in zones}
    for t, u, x in zip(ts, uid, loc):
        ok = ~np.isnan(u.astype(float))
        zc = dict.fromkeys(zones, 0)
        for uu, xx in zip(u[ok].astype(int), x[ok] * 1e6):
            b, _, xs = life.get(uu, (t, t, []))
            xs.append(xx)
            life[uu] = (b, t, xs)
            zc[zone(xx)] += 1
        if t >= half:
            for k in zones:
                cnt[k].append(zc[k])
    r = {}
    for k in zones:
        dz = [(b, e) for u, (b, e, xs) in life.items() if u in aged_uids and zone(np.mean(xs)) == k]
        lz = [e - b for b, e in dz if e - b >= MIN_LIFE]
        r["dens_" + k] = round(float(np.mean(cnt[k])) / L[k], 3) if cnt[k] else np.nan
        r["life_" + k] = round(float(np.median(lz)), 1) if lz else np.nan
        r["death_" + k] = round(sum(e >= half for b, e in dz) / max(T - half, 1e-9) / L[k], 4)
    span = L["corr"] + L["bg"]
    r["dens_an"] = round((r["dens_corr"] * L["corr"] + r["dens_bg"] * L["bg"]) / span, 3)
    return r


def lifetimes(base):
    """(birth, last seen) of every dome uid from the shape logs."""
    try:
        uid = pd.read_csv(base + "uid.csv", index_col=0)
        ts = pd.read_csv(base + "shapeTimes.csv", index_col=0)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return {}
    if ts.shape[1] == 0 or uid.shape[1] == 0:     # no dome yet (empty shape log)
        return {}
    ts = ts.iloc[:, 0].values
    life = {}
    for t, row in zip(ts, uid.values):
        for u in row[~np.isnan(row.astype(float))]:
            u = int(u)
            b, _ = life.get(u, (t, t))
            life[u] = (b, t)
    return life


def summarise(log):
    base = log[:-4]
    lines = open(log).read().splitlines()
    p = parse_cmd(lines[0]) if lines else {}
    beats = [heartbeat(l) for l in lines if l.startswith("t ")]
    status = "running"
    for l in lines:
        if l.startswith("# failed"):
            status = "failed"
        elif l.startswith("# stopped"):
            status = "stopped: " + l.split(":", 2)[-1].strip()
        elif l.startswith("# done") and status == "running":
            status = "done"
    r = dict(p, run=os.path.basename(base).rstrip("_"), status=status)
    if not beats:
        return r
    sp = np.array([b["spines"] for b in beats])
    t = np.array([b["t"] for b in beats])
    last = beats[-1]
    t_end = last["t"]
    r.update(t_end=t_end, wall_h=round(last["wall"] / 3600, 2), sp_max=int(sp.max()),
             t_sp_max=beats[int(sp.argmax())]["t"], sp_end=int(sp[-1]),
             dens_end=round(sp[-1] / STIM_SPAN, 3),
             N_med_end=float(np.median(last["N"])) if last["N"] else 0.0,
             N_max_end=float(max(last["N"])) if last["N"] else 0.0,
             bulk_end=last["bulk"], f_end=last["fgdp"])
    try:
        ev = pd.read_csv(base + "events.csv")
        nuc = ev[(ev.event == "nucleation") & (ev.ok == True) & (ev.kind == "stochastic")]  # noqa: E712
        r.update(nuc=len(nuc), nuc_late=int((nuc.time > 50).sum()))
    except (FileNotFoundError, pd.errors.EmptyDataError, AttributeError):
        r.update(nuc=np.nan, nuc_late=np.nan)
    life = lifetimes(base)
    # a running job's shape files are from its last checkpoint: judge losses up
    # to then, not up to the log's latest heartbeat
    t_shape = max((e for b, e in life.values()), default=t_end)
    t_loss = min(t_end, t_shape)
    lost = [(b, e) for b, e in life.values() if e < t_loss - 1.0 and e > LOSS_AFTER]
    r.update(lost=len(lost), life_lost=float(np.median([e - b for b, e in lost])) if lost else np.nan)
    real = {u: (b, e) for u, (b, e) in life.items() if e - b >= MIN_LIFE}
    lost5u = [u for u, (b, e) in real.items() if LOSS_AFTER < e < t_loss - 1.0]
    lost5 = [real[u] for u in lost5u]
    try:
        ev = pd.read_csv(base + "events.csv")
        merged = set(ev.loc[ev.event == "merge", "uid"].dropna().astype(int))
        dissolved = set(ev.loc[ev.event == "dissolution", "uid"].dropna().astype(int))
        dr = ev[ev.event == "drop"] if "reason" in ev else ev.iloc[:0]
        dropped = set(dr.loc[dr.reason == "dropped", "uid"].dropna().astype(int))
        absorbed = set(dr.loc[dr.reason == "absorbed", "uid"].dropna().astype(int))
        r.update(drops=int((dr.reason == "dropped").sum()), absorbs=int((dr.reason == "absorbed").sum()))
        ds = ev[ev.event == "dissolution"]
        aged = ds[ds.reason == "aged"] if "reason" in ds else ds.iloc[:0]
        r.update(zone_stats(base, ZONES_UNI if p.get("rate-um", 0) > 0 else ZONES_MAIN,
                            set(aged.uid.dropna().astype(int))))
        # ageing domes: deaths of age in all, and per s over the second half
        r.update(aged=len(aged), aged_rate=round(float((aged.time >= 0.5 * t_end).sum())
                                                 / max(0.5 * t_end, 1e-9), 3))
    except (FileNotFoundError, pd.errors.EmptyDataError, KeyError, AttributeError):
        merged, dissolved, dropped, absorbed = set(), set(), set(), set()
        r.update(drops=np.nan, absorbs=np.nan, aged=np.nan, aged_rate=np.nan)
    r.update(by_merge=sum(u in merged for u in lost5u),
             by_collapse=sum(u in dissolved and u not in merged for u in lost5u))
    r.update(by_drop=sum(u in dropped for u in lost5u), by_absorb=sum(u in absorbed for u in lost5u))
    # fade: lost without a logged cause (runs before drops were logged, or renamed)
    r["by_fade"] = len(lost5u) - r["by_merge"] - r["by_collapse"] - r["by_drop"] - r["by_absorb"]
    real = list(real.values())
    half = 0.5 * t_end
    r.update(flicker=len(life) - len(real), lost5=len(lost5),
             life5=float(np.median([e - b for b, e in lost5])) if lost5 else np.nan,
             sp_late=round(float(sp[t >= half].mean()), 2),
             born_late=sum(1 for b, e in real if b >= half))
    # supply to the domes, F = dB/dt + k71 B (bound dimers B), over SUPPLY_WIN,
    # and the sustain ratio S = F / (k71 B): >= 1 if the domes present can be
    # kept, << 1 if they drain at k71 (with a pre-loaded start, B is the
    # target density's)
    k71 = float(r.get("k71", 0) or 0)
    B = np.array([b["bound"] for b in beats])
    w = (t >= SUPPLY_WIN[0]) & (t <= SUPPLY_WIN[1]) & np.isfinite(B)
    if k71 > 0 and w.sum() >= 5 and B[w].mean() > 0:
        slope = np.polyfit(t[w], B[w], 1)[0]
        F = slope + k71 * B[w].mean()
        r.update(supply=round(float(F), 1), B_win=round(float(B[w].mean())),
                 sustain=round(float(F / (k71 * B[w].mean())), 3))
    else:
        r.update(supply=np.nan, B_win=np.nan, sustain=np.nan)
    q = t_end / 4                       # drift over the second half: last quarter - third quarter
    r["sp_trend"] = round(float(sp[t >= 3 * q].mean() - sp[(t >= 2 * q) & (t < 3 * q)].mean()), 2)
    r["birth_rate"] = round(r["born_late"] / max(t_end - half, 1e-9), 3)   # real births per s, 2nd half
    r["dens_late"] = round(r["sp_late"] / STIM_SPAN, 3)
    if p.get("rate-um", 0) > 0 and np.isfinite(r.get("dens_an", np.nan)):
        r["dens_late"] = r["dens_an"]          # whole dendrite has input: the 5-45 um stretch
    d = max(r["dens_late"], 1e-3)
    r["score"] = round(abs(np.log2(d / TARGET_DENSITY)) + 2 * (r["lost5"] == 0)
                       + 1 * (r["born_late"] == 0), 2)
    return r


def pairs(df, outdir):
    """For screens with empty and pre-loaded starts (the 'preload' option),
    put the two starts of each parameter set side by side in
    summary_pairs.csv. If they end near the same density the steady state is
    reached from both sides; a pre-loaded start that falls while the empty
    one stays low rules the set out."""
    if "preload" not in df or df.preload.fillna(0).eq(0).all():
        return
    df = df.copy()
    df["preload"] = df.preload.fillna(0)
    keys = [k for k in OPTS + FLAGS if k in df and k not in ("preload", "preload_n")]
    val = ["status", "t_end", "sustain", "supply", "B_win", "sp_late", "sp_end", "sp_trend", "birth_rate", "life5", "N_med_end"]
    e = df[df.preload == 0][keys + val]
    p = df[df.preload > 0][keys + val]
    m = e.merge(p, on=keys, how="outer", suffixes=("_empty", "_pre"))
    m["gap"] = (m.sp_end_pre - m.sp_end_empty).round(2)
    m["dens_pre_end"] = (m.sp_end_pre / STIM_SPAN).round(3)
    m = m.sort_values("sp_end_pre", ascending=False)
    m.to_csv(os.path.join(outdir, "summary_pairs.csv"), index=False)
    print(f"pairs of starts -> {outdir}/summary_pairs.csv ({len(m)} parameter sets)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument("--top", type=int, default=40)
    a = ap.parse_args()
    logs = sorted(f for f in glob.glob(os.path.join(a.dir, "*.log"))
                  if os.path.basename(f) != "consolidated.log")
    rows = []
    for f in logs:
        try:
            rows.append(summarise(f))
        except Exception as e:                      # one unreadable run must not stop the rest
            print(f"skipped {os.path.basename(f)}: {type(e).__name__}: {e}")
            rows.append(dict(run=os.path.basename(f), status="unreadable"))
    df = pd.DataFrame(rows)
    if df.empty:
        print("no runs")
        return
    df = df.sort_values("score", na_position="last")
    df.to_csv(os.path.join(a.dir, "summary.csv"), index=False)
    pairs(df, a.dir)
    cols = [c for c in ["mu0", "edge", "k71", "khydro", "krel", "gate-h", "camk-tau", "rate-um", "mod-T", "kb",
                        "preload", "kcat", "dimer", "bfreq", "seed", "status", "t_end",
                        "sp_max", "t_sp_max", "sp_late", "dens_late", "sp_end", "nuc", "flicker",
                        "born_late", "birth_rate", "sp_trend", "sustain", "lost5", "by_merge", "by_collapse", "by_drop", "by_absorb", "by_fade", "drops", "absorbs", "life5", "aged", "aged_rate", "dens_corr", "dens_bg", "dens_ends",
                        "life_corr", "life_bg", "death_corr", "death_bg", "f_end", "N_med_end", "N_max_end", "bulk_end", "wall_h", "score"]
            if c in df]
    pd.set_option("display.width", 250)
    print(df[cols].head(a.top).to_string(index=False))
    print(f"\n{len(df)} runs: " + ", ".join(f"{k} {v}" for k, v in df.status.value_counts().items()))


if __name__ == "__main__":
    main()
