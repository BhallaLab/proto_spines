import violin_script as vs
import matplotlib.pyplot as plt
import numpy as np
import h5py

kcat_list = [20.0, 50.0, 200.0]
trials = np.arange(0, 15, 1)
bfreq = 1.0


def plot_violin(ax, data, name, ylabel):
    # derive y-limits and ladder heights from the data so the plot survives regeneration of the hdf5 file
    with h5py.File(data, "r") as f:
        all_vals = np.concatenate([f[k][()] for k in f])
    lo, hi = all_vals.min(), all_vals.max()
    pad = 0.5 * (hi - lo)
    ylim = [max(0, lo - pad), hi + pad]
    ladder = list(np.linspace(lo, hi + 0.25 * pad, 3))
    vs.make_density_violin(ax, data, kcat_list, bfreq, trials, name, ylim, [-0.35] + ladder)
    ax.set_ylabel(ylabel)
    ax.set_xlabel("Kcat")
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.legend(frameon=False, loc='upper center', ncol=2)


fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 14))
plot_violin(ax1, "dia_data.hdf5", "diameter", "Diameter \n ($\mu m$)")
plot_violin(ax2, "height_data.hdf5", "height", "Height \n (nm)")
plt.subplots_adjust(bottom=0.15, left=0.18, hspace=0.8)
plt.savefig("dia_violin.png", dpi=150)
plt.show()
