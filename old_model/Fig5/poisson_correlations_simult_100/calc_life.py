"""Fixed version of calc_life.py.

Writes to the same output file (life_data.hdf5) with the same dataset names
("Freq_<bfreq>_Kcat_<kcat>_trial_<trial>_C" / "_NC"); existing datasets are
overwritten.

Changes relative to calc_life.py:
  * Contiguous runs are found with np.diff and stored as inclusive bin ranges
    (no dropped single-bin runs, no merging of a trailing isolated bin, no
    off-by-one in extent).
  * Domains are tracked frame-to-frame: a run in the current frame is matched
    to an active domain from the PREVIOUS frame (one-to-one, best Dice score
    above detect_threshold), and the domain's footprint is updated to the new
    run. Domains are no longer compared against a frozen reference footprint.
  * A domain dies the first frame it is not matched; reappearance later is a
    new domain (lifetimes must be contiguous in time).
  * Lifetime = (number of frames the domain is seen) * frame interval, i.e.
    t_last - t_first + dt. No double counting at initialisation.
  * Position used for zone assignment is the domain's time-averaged centre,
    and position / lifetime are stored together so they cannot misalign.
  * Domains still alive at the end of the simulation are included (as in the
    original); they are right-censored.
"""
import heatPanel
import numpy as np
import h5py

mem_threshold = 20        # same as calc_life.py
detect_threshold = 0.9    # Dice similarity (same measure as SequenceMatcher.ratio)
x_offset = 10e-6          # extract_heat_data starts at 10 um
bin_size = heatPanel.diffL  # 20 nm

bfreq_list = [1.0]
trial_list = np.arange(0, 15, 1)
kcat_list = [20.0, 50.0, 200.0]


def contiguous_runs(indices):
    """Return list of (start, end) inclusive bin ranges of consecutive indices."""
    indices = np.asarray(indices)
    if indices.size == 0:
        return []
    breaks = np.where(np.diff(indices) > 1)[0]
    starts = np.concatenate(([indices[0]], indices[breaks + 1]))
    ends = np.concatenate((indices[breaks], [indices[-1]]))
    return list(zip(starts.tolist(), ends.tolist()))


def dice(a, b):
    """2*overlap / (len_a + len_b) for inclusive ranges a=(s,e), b=(s,e)."""
    overlap = max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1)
    return 2.0 * overlap / ((a[1] - a[0] + 1) + (b[1] - b[0] + 1))


def track_domains(df):
    times = np.sort(df["Time (s)"].unique())
    dt = np.median(np.diff(times)) if len(times) > 1 else 0.0
    grouped = {t: g for t, g in df.groupby("Time (s)")}

    active = []    # domains matched in the previous frame
    finished = []
    for t in times:
        values = grouped[t].sort_values("x")["value"].to_numpy()
        runs = contiguous_runs(np.where(values > mem_threshold)[0])

        # Candidate pairs (score, active_idx, run_idx), greedy one-to-one.
        pairs = []
        for ai, dom in enumerate(active):
            for ri, run in enumerate(runs):
                s = dice(dom["run"], run)
                if s > detect_threshold:
                    pairs.append((s, ai, ri))
        pairs.sort(reverse=True)
        used_a, used_r = set(), set()
        next_active = []
        for s, ai, ri in pairs:
            if ai in used_a or ri in used_r:
                continue
            used_a.add(ai)
            used_r.add(ri)
            dom = active[ai]
            dom["run"] = runs[ri]
            dom["t_last"] = t
            dom["centres"].append(0.5 * (runs[ri][0] + runs[ri][1]))
            next_active.append(dom)

        # Unmatched active domains die.
        for ai, dom in enumerate(active):
            if ai not in used_a:
                finished.append(dom)

        # Unmatched runs are new domains.
        for ri, run in enumerate(runs):
            if ri not in used_r:
                next_active.append({"run": run, "t_first": t, "t_last": t,
                                    "centres": [0.5 * (run[0] + run[1])]})
        active = next_active

    finished.extend(active)  # still alive at end (censored)

    out = []
    for dom in finished:
        life = dom["t_last"] - dom["t_first"] + dt
        x_loc = x_offset + np.mean(dom["centres"]) * bin_size
        out.append((x_loc, life))
    return out


def zone_lives(domains):
    C_life, NC_life = [], []
    for x_loc, life in domains:
        if (11e-6 < x_loc < 25e-6) or (35e-6 < x_loc < 39e-6):
            NC_life.append(life)
        elif 25e-6 < x_loc < 35e-6:
            C_life.append(life)
    return C_life, NC_life


def write_dataset(f, name, value):
    if name in f:
        del f[name]
    f.create_dataset(name, data=value)


for bfreq in bfreq_list:
    for kcat in kcat_list:
        for trial in trial_list:
            print(bfreq, trial, kcat)
            df = heatPanel.extract_heat_data(bfreq, trial, kcat)
            domains = track_domains(df)
            C_life, NC_life = zone_lives(domains)
            print("C zone lives: ", C_life)
            print("NC zone lives: ", NC_life)
            C_mean = np.mean(C_life) if C_life else np.nan
            NC_mean = np.mean(NC_life) if NC_life else np.nan
            key = "Freq_" + str(bfreq) + "_Kcat_" + str(kcat) + "_trial_" + str(trial)
            with h5py.File("life_data.hdf5", "a") as f:
                write_dataset(f, key + "_C", C_mean)
                write_dataset(f, key + "_NC", NC_mean)
