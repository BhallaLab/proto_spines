import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import seaborn as sns
sns.set_context("poster")

Length = 20e-6
dendR = 0.5e-6
Na = 6.0223e23
V_cyt = np.pi * dendR**2 * Length
k_agg_list = [-45.0, -50.0, -55.0, -60.0]
phi_entire_list = [2000.0, 4000.0, 6000.0]


fig, ax = plt.subplots(1,1)


def plot_error(phi_entire):
    dE = []
    for k in k_agg_list:
       df_wave = pd.read_csv("../wave_sol/minData" + "_" + str(k) + ".csv")
       wave_energy = list(df_wave[df_wave["phi_entire"] == phi_entire]["energy"])
       df_sim = pd.read_csv("../fig2_data/sim.csv")
       df_sim_energy = df_sim[df_sim["phi_entire"] == phi_entire]
       df_sim_energy = df_sim_energy[df_sim_energy["Aggregation"] == k]
       sim_energy = list(df_sim_energy["energy"])
       dE.append(abs( (wave_energy[0] - sim_energy[0]) / wave_energy[0] ) * 100)
       print("Wave energy")
       print(wave_energy)
       print("Sim energy")
       print(sim_energy)
    conc = 1e3 * phi_entire / (Na * V_cyt)
    ax.plot(k_agg_list, dE, marker = "o", label = "Conc: " + str(round(conc, 2)) + " $\mu M$")
    ax.set_ylabel("Error")
    ax.set_xlabel("$k_{agg}$")
    ax.set_xticks(k_agg_list)
    ax.invert_xaxis()
    ax.legend()

for phi_entire in phi_entire_list:
    plot_error(phi_entire)

plt.show()




