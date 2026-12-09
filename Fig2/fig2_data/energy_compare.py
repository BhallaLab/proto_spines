import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

import seaborn as sns
sns.set_context("poster", font_scale=0.6)  # all text at 0.6x poster size


#phi_entire_list = [2000.0, 3000.0, 4000.0, 5000.0]
phi_entire_list = [3000.0, 4000.0, 5000.0, 7000.0, 8000.0]
#agg_list = [-60.0, -70.0, -80.0, -100.0, -110.0]
agg_list = [-70.0, -80.0, -100.0, -110.0]

energy_calc_dir = "../"

# phi_entire (total molecules) -> concentration in uM, same convention as the
# conc column in minData_*.csv: conc = phi_entire / (Na * V_cyt).
Na = 6.022140e23
V_cyt_L = np.pi * (0.5e-6)**2 * 20e-6 * 1e3   # cytosol volume, litres (dendDia = 1 um, Length = 20 um)

def phi_to_conc(phi_entire):
    return 1e6 * np.asarray(phi_entire) / (Na * V_cyt_L)

SHOW_ENERGY_PANEL = False  # top-row min-energy comparison; set True to bring it back

if SHOW_ENERGY_PANEL:
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(6, 9))
else:
    fig, (ax2, ax3) = plt.subplots(2, 1, figsize=(6, 6))

size_kagg_list = [-100.0, -110.0]
size_phi_entire_list = [1000.0, 2000.0, 3000.0, 4000.0, 5000.0, 7000.0, 8000.0]

def optimalPhitot_calc(phi_entire, kagg): #Extracting from energy landscape calculations
    file = "mu-4.5_probability_" + str(kagg) + "_" + str(phi_entire) + "_" + "5.0nm.csv"
    df = pd.read_csv(energy_calc_dir + file)
    energy_list = list(df["highEnergy"])
    minEnergy_index = energy_list.index(np.nanmin(energy_list))
    minEnergy = np.nanmin(energy_list)
    phitot_list = list(df["phitot"])
    optimalPhitot = phitot_list[minEnergy_index]
    return optimalPhitot, minEnergy


def find_min_data(phi_entire, select_kagg, mu0=-4.5):
    # Wave-solution optimum, read straight from wave_sol/Ws_<phi_entire>.csv
    # (the minData_<kagg>.csv summaries only cover phi_entire = 2000-5000).
    df = pd.read_csv("../wave_sol/Ws_" + str(phi_entire) + ".csv")
    df = df[(df["Agg. coeff."] == select_kagg) & (df["mu0"] == mu0)]
    if df.empty:
        raise ValueError("No wave solution for k_agg=%s, phi_entire=%s in ../wave_sol/Ws_%s.csv"
                         % (select_kagg, phi_entire, phi_entire))
    return float(df["Phitot"].iloc[0]), float(df["Energy"].iloc[0])

def protrusion_size(phi_entire, k_agg):
    # Optimal (energy-landscape minimum) spine geometry = last row of the
    # geom_param file written by Fig1/compute_geom.py.
    row = pd.read_csv(energy_calc_dir + str(phi_entire) + "_" + str(k_agg) + "geom_param.csv").iloc[-1]
    rm, theta, rp = row["HRm"], row["HTheta"], row["HRp"]
    height = (rm + rp) * (1 - np.cos(theta)) * 1e6   # um
    r0 = (rm + rp) * np.sin(theta) * 1e6              # base radius (outer edge of saddle), um
    return height, r0

def calc_error(ws_e, abs_e):
    # Mean absolute percentage error of the wave-solution energy relative to
    # the energy-landscape energy, averaged over phi_entire values:
    #   error (%) = 100/N * sum_i |E_ws,i - E_abs,i| / |E_abs,i|
    ws_e = np.asarray(ws_e)
    abs_e = np.asarray(abs_e)
    error = 100.0 * np.mean(np.abs(ws_e - abs_e) / np.abs(abs_e))
    return error

def compute_eArray(select_kagg): 
   abs_energy_list = []
   w_energy_list = []

   for pe in phi_entire_list:
      abs_phitot, abs_energy = optimalPhitot_calc(pe, select_kagg)
      w_phitot, w_energy = find_min_data(pe, select_kagg)
      abs_energy_list.append(abs_energy/1e3)
      w_energy_list.append(w_energy/1e3)
   return abs_energy_list, w_energy_list


if SHOW_ENERGY_PANEL:
    abs_energy_list, w_energy_list = compute_eArray(-100.0)
    print(abs_energy_list)
    ax1.plot(phi_to_conc(phi_entire_list), abs_energy_list, marker="o", label="Energy landscape")
    ax1.plot(phi_to_conc(phi_entire_list), w_energy_list, marker="o", label="Wave solution")
    ax1.set_xlabel("Conc. ($\\mu M$)")
    ax1.set_ylabel("Min. energy ($10^{3} K_{B}T$)")
    ax1.set_title("$k_{agg}$ = -100")
    ax1.legend()

error_list = []
for agg in agg_list:
    abs_energy_list, w_energy_list = compute_eArray(agg)
    print(w_energy_list)
    error = calc_error(list(w_energy_list), list(abs_energy_list))
    error_list.append(error)

print("Error (%):", dict(zip(agg_list, error_list)))
ax2.plot(agg_list, error_list, marker="o")
ax2.set_xlabel("$k_{agg}$")
ax2.set_ylabel("Error (%)")
ax2.set_ylim(bottom=0)
ax2.text(0.02, 0.95,
         r"Error = $\frac{100}{N}\sum_{i}\frac{|E_{ws,i} - E_{abs,i}|}{|E_{abs,i}|}$",
         transform=ax2.transAxes, va="top")

size_colors = {-100.0: "tab:blue", -110.0: "tab:red"}
for k in size_kagg_list:
    sizes = np.array([protrusion_size(pe, k) for pe in size_phi_entire_list])
    base_diameter = 2 * sizes[:, 1]
    print("k_agg", k, "base diameter (um):", base_diameter.round(3).tolist())
    ax3.plot(phi_to_conc(size_phi_entire_list), base_diameter, marker="o", color=size_colors[k],
             label="$k_{agg}$ = %g" % k)
ax3.set_xlabel("Conc. ($\\mu M$)")
ax3.set_ylabel("Base diameter ($\\mu m$)")
ax3.set_ylim(bottom=0)
ax3.legend(frameon=False)

fig.tight_layout(rect=(0.03, 0, 1, 0.97))

# Panel labels: at the figure's left edge, level with the top of each axis.
for ax, lab in zip([ax2, ax3], ["A", "B"]):
    fig.text(0.01, ax.get_position().y1 + 0.01, lab, fontweight="bold",
             fontsize=plt.rcParams["axes.titlesize"], ha="left", va="bottom")


fig.savefig("energy_compare.png", dpi=200)  # saved copy of the figure
plt.show()
