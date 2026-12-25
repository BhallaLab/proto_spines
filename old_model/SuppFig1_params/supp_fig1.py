import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
sns.set_context("poster")


fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize = (30, 8))
ax1.text(-0.1, 1.1, 'A', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax1.transAxes)
ax2.text(-0.1, 1.1, 'B', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax2.transAxes)
ax3.text(-0.1, 1.1, 'C', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax3.transAxes)

Length = 20e-6
dendR = 0.5e-6
Na = 6.0223e23
V_cyt = np.pi * dendR**2 * Length

#k_agg_list = [-45.0, -50.0, -55.0, -60.0, -65.0]
k_agg_list = [-40.0, -60.0, -80.0, -100.0]

phi_entire_list = [500.0, 1000.0, 2000.0, 4000.0, 6000.0]

sample_phi_entire = 1000.0

def plot_error(phi_entire, axis):
    dE = []
    directory = "./"
    k_agg_list = [-40.0, -60.0, -80.0, -100.0]
    for k in k_agg_list:
       df_wave = pd.read_csv(directory + "/wave_sol/minData" + "_" + str(k) + ".csv")
       wave_energy = list(df_wave[df_wave["phi_entire"] == phi_entire]["energy"])
       df_sim = pd.read_csv(directory + "/stability_comparison_L20/sim.csv")
       df_sim_energy = df_sim[df_sim["phi_entire"] == phi_entire]
       df_sim_energy = df_sim_energy[df_sim_energy["Aggregation"] == k]
       sim_energy = list(df_sim_energy["energy"])
       dE.append(abs( (wave_energy[0] - sim_energy[0]) / wave_energy[0] ) * 100)
       print("Wave energy")
       print(wave_energy)
       print("Sim energy")
       print(sim_energy)
    conc = 1e3 * phi_entire / (Na * V_cyt)
    axis.plot(k_agg_list, dE, marker = "o", label = "Conc: " + str(round(conc, 2)) + " $\mu M$")
    axis.set_ylabel("Error")
    axis.set_xlabel("$k_{agg}$")
    axis.set_xticks(k_agg_list)
    axis.invert_xaxis()
    axis.legend(frameon = False)
    axis.spines[['right', 'top']].set_visible(False)

def k_agg_dE(phi_entire, axis):
    dE = []
    for k in k_agg_list:
        file_name = "mu-4.5_probability_" + str(k) + "_" + str(phi_entire) + "_5.0nm.csv"
        df = pd.read_csv(file_name)
        df_highEnergy = df["highEnergy"]
        min_highEnergy = np.nanmin(df_highEnergy)
        df_lowEnergy = df["lowEnergy"]
        min_lowEnergy = np.nanmin(df_lowEnergy)
        dE.append(min_highEnergy - min_lowEnergy)
    conc = 1e3 * phi_entire / (Na * V_cyt)
    axis.plot(k_agg_list, np.asarray(dE) / 1e3, label = str(round(conc, 2)) + " $\mu M$" )
    axis.invert_xaxis()
    axis.set_ylabel("dE ($10^{3} K_{B}T$)")
    axis.set_xlabel("$k_{agg}$")
    axis.legend(frameon = False)
    axis.spines[['right', 'top']].set_visible(False)

def smooth_curve(y, window = 11, n_mad = 3.0, smooth_window = 3):
    # Remove upward spikes (failed minimizations) using a rolling median, then lightly smooth
    y = pd.Series(np.asarray(y, dtype = float))
    med = y.rolling(window, center = True, min_periods = 1).median()
    resid = y - med
    mad = resid.abs().rolling(window * 3, center = True, min_periods = 1).median()
    y = y.mask(resid > n_mad * np.maximum(mad, 1e-12))
    y = y.interpolate(limit_direction = "both")
    return y.rolling(smooth_window, center = True, min_periods = 1).mean().to_numpy()

def sample_plot(axis, sample_k_agg, inset_pos = [0.74, 0.08, 0.26, 0.45], inset_xlim = None):
        file_name = "mu-4.5_probability_" + str(sample_k_agg) + "_" + str(sample_phi_entire) + "_5.0nm.csv"
        df = pd.read_csv(file_name)
        df_highEnergy = smooth_curve(df["highEnergy"])
        phitot_highE = df["phitot"].iloc[np.nanargmin(df_highEnergy)]
        df_lowEnergy = df["lowEnergy"]
        phitot_lowE = df["phitot"].iloc[np.nanargmin(df_lowEnergy)]
        print("k_agg = %s, phi_entire = %s: shallow (dotted) branch min E = %.3f K_BT at phitot = %s"
              % (sample_k_agg, sample_phi_entire, np.nanmin(df_lowEnergy), phitot_lowE))
        axis.plot(df["phitot"], np.asarray(df_highEnergy) / 1e3, "k")
        axis.set_ylabel("E ($10^{3} K_{B}T$)")
        axis.set_ylim(np.nanmin(df_highEnergy) / 1e3, 0)
        axis.plot(phitot_highE, np.nanmin(df_highEnergy) / 1e3, marker = "o", mfc = "b", mec = "b")
        axis.annotate("$E_{Sharp}^{min}$", xy = (phitot_highE, np.nanmin(df_highEnergy) / 1e3),
                      xytext = (phitot_highE, 0.7 * np.nanmin(df_highEnergy) / 1e3), ha = "center", va = "center",
                      arrowprops = dict(arrowstyle = "->", color = "b"))
        axis.set_xlabel("$\phi_{tot}$")
        axis.spines[['right', 'top']].set_visible(False)

        if inset_pos is None:
            # Reference plot: low energy (shallow) curve on the main axis
            axis.plot(df["phitot"], np.asarray(df_lowEnergy) / 1e3, color = "k",  linestyle = "-.")
            axis.plot(phitot_lowE, np.nanmin(df_lowEnergy) / 1e3, marker = "o", mfc = "b", mec = "b")
            axis.annotate("$E_{Shallow}^{min}$", xy = (phitot_lowE, np.nanmin(df_lowEnergy) / 1e3),
                          xytext = (0.05, 0.3), textcoords = "axes fraction",
                          arrowprops = dict(arrowstyle = "->", color = "b"))
            return

        # Low energy (shallow) curve as an inset, since it is not visible on the main axis scale
        inset = axis.inset_axes(inset_pos)
        inset.plot(df["phitot"], np.asarray(df_lowEnergy) / 1e3, color = "k",  linestyle = "-.")
        inset.plot(phitot_lowE, np.nanmin(df_lowEnergy) / 1e3, marker = "o", mfc = "b", mec = "b")
        inset.annotate("$E_{Shallow}^{min}$ = %.1f $K_{B}T$" % np.nanmin(df_lowEnergy), xy = (phitot_lowE, np.nanmin(df_lowEnergy) / 1e3),
                       xytext = (0.08, 0.7), textcoords = "axes fraction", fontsize = "small",
                       bbox = dict(fc = "white", ec = "none", pad = 1),
                       arrowprops = dict(arrowstyle = "->", color = "b"))
        if inset_xlim is None:
            inset.set_xlim(0, np.nanmax(df["phitot"][df["lowEnergy"].notna()]))
        else:
            # Zoom into low phi_tot so that the shallow minimum is visible
            inset.set_xlim(0, inset_xlim)
            in_range = df_lowEnergy[df["phitot"] <= inset_xlim] / 1e3
            pad = 0.1 * (np.nanmax(in_range) - np.nanmin(in_range))
            inset.set_ylim(np.nanmin(in_range) - pad, np.nanmax(in_range) + pad)
        inset.set_xlabel("$\phi_{tot}$", fontsize = "x-small")
        inset.set_ylabel("E ($10^{3} K_{B}T$)", fontsize = "x-small")
        inset.tick_params(labelsize = "x-small")
        inset.spines[['right', 'top']].set_visible(False)

# --- Panel C: wave-solution vs energy-landscape error across k_agg
# (adapted from ../Fig2/fig2_data/energy_compare.py)
fig2_dir = "../Fig2/"
err_phi_entire_list = [3000.0, 4000.0, 5000.0, 7000.0, 8000.0]
err_agg_list = [-70.0, -80.0, -100.0, -110.0]

def landscape_min_energy(phi_entire, kagg):
    df = pd.read_csv(fig2_dir + "mu-4.5_probability_" + str(kagg) + "_" + str(phi_entire) + "_5.0nm.csv")
    return np.nanmin(df["highEnergy"])

def wave_min_energy(phi_entire, kagg, mu0 = -4.5):
    df = pd.read_csv(fig2_dir + "wave_sol/Ws_" + str(phi_entire) + ".csv")
    df = df[(df["Agg. coeff."] == kagg) & (df["mu0"] == mu0)]
    if df.empty:
        raise ValueError("No wave solution for k_agg=%s, phi_entire=%s" % (kagg, phi_entire))
    return float(df["Energy"].iloc[0])

def plot_energy_error(axis):
    # Error (%) = 100/N * sum_i |E_ws,i - E_abs,i| / |E_abs,i|, averaged over phi_entire
    error_list = []
    for agg in err_agg_list:
        abs_e = np.array([landscape_min_energy(pe, agg) for pe in err_phi_entire_list])
        ws_e = np.array([wave_min_energy(pe, agg) for pe in err_phi_entire_list])
        error_list.append(100.0 * np.mean(np.abs(ws_e - abs_e) / np.abs(abs_e)))
    print("Error (%):", dict(zip(err_agg_list, error_list)))
    axis.plot(err_agg_list, error_list, marker = "o", color = "k")
    axis.set_xlabel("$k_{agg}$")
    axis.set_ylabel("Error (%)")
    axis.set_xticks(err_agg_list)
    axis.set_ylim(bottom = 0)
    axis.text(0.02, 0.98,
              r"Error = $\frac{100}{N}\sum_{i}\frac{|E_{ws,i} - E_{abs,i}|}{|E_{abs,i}|}$",
              transform = axis.transAxes, va = "top", fontsize = "small")
    axis.spines[['right', 'top']].set_visible(False)

sample_plot(ax2, -80.0, inset_pos = [0.32, 0.64, 0.24, 0.33])
sample_plot(ax3, -100.0, inset_pos = [0.42, 0.6, 0.33, 0.38], inset_xlim = 25)
plot_energy_error(ax1)
#sample_plot(ax4, -100.0, inset_pos = None)

"""
for phi_entire in phi_entire_list:
    plot_error(phi_entire, ax4)
"""
plt.tight_layout()
fig.savefig("SuppFig1_params.png", dpi=200)  # saved copy of the figure
plt.show()

