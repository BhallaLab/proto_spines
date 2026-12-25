"""Spine lifetime after 90 % convergence of phi, using spine-identity tracking.

Fixes relative to track_life_converged.py:
  1. Spines are tracked by identity (one-to-one nearest-neighbour matching of
     sstart coordinates between consecutive frames, max jump MATCH_TOL) instead
     of fixed +-0.5 um coordinate bins.  Two spines can no longer share a bin
     and have their time summed.
  2. Only intervals that lie fully after T90 are counted: frame `it` (> it0)
     contributes st[it] - st[it-1].  So a lifetime can never exceed the window
     t_end - T90.
  3. Because spines alive at T90 / at t_end are censored, several measures are
     reported:
       *_life        : mean time each spine spends in the region inside the
                       window (censored, comparable to the old number)
       *_life_frac   : *_life / window (fraction of window survived)
       *_complete_life: mean lifetime of spines born AND removed within the
                       window (uncensored; NaN if none)
       *_born, *_died: number of spines born / removed in the window
       *_turnover    : (born + died) / window   [1/s]
  4. A coordinate exactly on the sync-range edge is counted only as sync
     (no double counting).

Convergence (per tracked spine alive at the last frame):
  dev(t) = |phi(t) - phi_final|; t90 = first time after which dev stays
  <= (1-CONV)*max(dev).  Trial T90 = max over those spines.

Usage: python track_life_tracked.py [n_trials]
  The window is always T90 -> t_end (convergence criterion is always applied).
  NOTE: in these runs spine births/deaths essentially all occur before T90,
  so every spine may survive the whole window and sync_life == out_life ==
  window.
Output: life_tracked.csv (all trials, all measures)
        onlyBG_tracked.csv (same columns as track_life.py output, filtered)
"""
import sys
import statistics
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
import types, matplotlib
matplotlib.use("Agg")
# reuse helpers/parameters from track_life.py without running its main loop
_src = open("track_life.py").read().split("yratio_list = [1.0]")[0]
tl = types.ModuleType("tl"); exec(_src, tl.__dict__)

CONV = 0.9
MATCH_TOL = 0.25e-6   # m; max movement of a spine between consecutive frames
MIN_WINDOW = 5.0     # s; trials whose post-convergence window is shorter are ignored
OUT_LO, OUT_HI = 10.5e-6, 39.5e-6
kcat, bfreq = tl.kcat, tl.bfreq
n_trials = int(sys.argv[1]) if len(sys.argv) > 1 else 20
POOL = {"sync": [], "out": []}   # (occupancy, lifetime, born, died) pooled over trials


def region(cd):
    if tl.start_sync_range <= cd <= tl.end_sync_range:
        return "sync"
    if OUT_LO < cd < OUT_HI:
        return "out"
    return None


def track_spines(ss, phi):
    """Return list of tracks; each track = list of (frame, coord, phi)."""
    tracks, active = [], []          # active: indices into tracks alive at previous frame
    for it in range(len(ss)):
        m = ~np.isnan(ss[it])
        cds, ps = ss[it][m], phi[it][m]
        matched_det, new_active = set(), []
        if active and len(cds):
            prev = np.array([tracks[k][-1][1] for k in active])
            cost = np.abs(prev[:, None] - cds[None, :])
            r, c = linear_sum_assignment(cost)
            for i, j in zip(r, c):
                if cost[i, j] <= MATCH_TOL:
                    tracks[active[i]].append((it, cds[j], ps[j]))
                    matched_det.add(j)
                    new_active.append(active[i])
        for j in range(len(cds)):
            if j not in matched_det:
                tracks.append([(it, cds[j], ps[j])])
                new_active.append(len(tracks) - 1)
        active = new_active
    return tracks


def convergence_time(tracks, st):
    last = len(st) - 1
    t90s = []
    for tr in tracks:
        if tr[-1][0] != last:
            continue
        fr = np.array([x[0] for x in tr])
        p = np.array([x[2] for x in tr])
        dev = np.abs(p - p[-1])
        outside = np.where(dev > (1 - CONV) * dev.max())[0]
        t90s.append(st[fr[outside[-1] + 1]] if len(outside) else st[fr[0]])
    return max(t90s)


def lifetime_stats(tracks, st, it0):
    last = len(st) - 1
    window = st[-1] - st[it0]
    out = {}
    for reg in ("sync", "out"):
        occ, complete, born, died = [], [], 0, 0
        for tr in tracks:
            fr = [x[0] for x in tr]
            # time spent in region within the window
            t_in = sum(st[f] - st[f - 1] for f, cd, _ in tr
                       if f > it0 and region(cd) == reg)
            if t_in <= 0:
                continue
            occ.append(t_in)
            b = fr[0] > it0          # born inside the window
            d = fr[-1] < last        # removed before the end
            born += b
            died += d
            if b and d:
                complete.append(st[fr[-1]] - st[fr[0]])
            POOL[reg].append((t_in, st[fr[-1]] - st[fr[0]], b, d))
        out[f"{reg}_life"] = statistics.mean(occ) if occ else np.nan
        out[f"{reg}_life_frac"] = out[f"{reg}_life"] / window if window > 0 else np.nan
        out[f"{reg}_complete_life"] = statistics.mean(complete) if complete else np.nan
        out[f"{reg}_n_spines"] = len(occ)
        out[f"{reg}_born"] = born
        out[f"{reg}_died"] = died
        out[f"{reg}_turnover"] = (born + died) / window if window > 0 else np.nan
    return out


def isd_density_from(it0, ss):
    isd_s, isd_o, den_s, den_o = [], [], [], []
    for it in range(it0, len(ss)):
        coords = np.asarray(tl.remove_nan(ss[it]))
        sync = tl.get_sync_spines(coords)
        left, right = tl.get_out_sync_spines(coords)
        isd_s.append(tl.isd_calc(sync))
        isd_o.append(tl.isd_calc(left) + tl.isd_calc(right))
        den_s.append(tl.spine_density(sync, "Rs"))
        den_o.append(tl.spine_density(left + right, "Rns"))
    m = statistics.mean
    return dict(sync_isd=m(isd_s), out_sync_isd=m(isd_o),
                sync_sp_density=m(den_s), out_sync_sp_density=m(den_o))


rows = []
for tr in range(n_trials):
    P = (f"NstimL_10.0_kcat_enz_tiam_{kcat}_spine_spacing_30.0_spacing_1.0_bfreq_{bfreq}"
         f"_coactive_1.0_mixed_True_trial_{tr}")
    phi = pd.read_csv(P + "phi.csv").values[:, 1:]
    ss = pd.read_csv(P + "sstart.csv").values[:, 1:]
    st = pd.read_csv(P + "shapeTimes.csv")["0"].values
    tracks = track_spines(ss, phi)
    T90 = convergence_time(tracks, st)
    it0 = int(np.argmax(st >= T90 - 1e-9))
    row = dict(trial=tr, T90=T90, win_start=st[it0], t_end=st[-1], window=st[-1] - st[it0],
               n_tracks=len(tracks))
    row.update(lifetime_stats(tracks, st, it0))
    row.update(isd_density_from(it0, ss))
    rows.append(row)
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()})

df = pd.DataFrame(rows)
df.to_csv("life_tracked.csv", index=False)

short = df["window"] < MIN_WINDOW
if short.any():
    print(f"\nIgnoring trials with window < {MIN_WINDOW} s: {df.loc[short, 'trial'].tolist()}")
dff = df[~short].reset_index(drop=True)
# same column names/format as track_life.py output
dff.rename(columns={"out_life": "out_sync_life"})[
    ["sync_life", "out_sync_life", "sync_isd", "out_sync_isd",
     "sync_sp_density", "out_sync_sp_density"]].to_csv("onlyBG.csv")

show = ["trial", "T90", "win_start", "window", "sync_life", "out_life", "sync_life_frac", "out_life_frac",
        "sync_complete_life", "out_complete_life", "sync_born", "sync_died",
        "out_born", "out_died"]
print(dff[show].round(2).to_string(index=False))
print("\nmean +- sd:")
print(dff[show[1:]].agg(["mean", "std"]).round(3).T)

print("\nPooled over trials (window = T90 -> t_end):")
for reg, v in POOL.items():
    a = np.array(v, dtype=float)
    if not len(a):
        continue
    died = a[a[:, 3] == 1]
    comp = a[(a[:, 2] == 1) & (a[:, 3] == 1)]
    print(f"  {reg:4s}: n={len(a):3d}  died={len(died):3d} ({len(died)/len(a):.2f})  "
          f"mean occupancy={a[:,0].mean():6.1f}s  "
          f"mean life of removed spines={died[:,1].mean() if len(died) else np.nan:6.1f}s  "
          f"complete (born+removed) n={len(comp)} mean={comp[:,1].mean() if len(comp) else np.nan:6.1f}s")
