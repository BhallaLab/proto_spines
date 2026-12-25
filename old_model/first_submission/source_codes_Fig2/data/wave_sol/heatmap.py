import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
import totalEnergy as TE
import numpy as np
sns.set_context('poster')

def line_plots(v_parameters, c_parameters, df, plot_name):
    plot_list = []
    for i in range(len(df)):
        if df[c_parameters[0]][i] == c_parameters[1]:
            print("Found: ", df[c_parameters[0]][i])
            for j in v_parameters[1]:
               print(j) 
               if df[v_parameters[0]][i] == j:
                   print("Found", df[v_parameters[0]][i])
                   print(df[plot_name][i] * TE.KBT / 1e-16)
                   plot_list.append(df[plot_name][i])
    return plot_list            


phi_entire_list = [4000, 5000, 6000, 7000]
agg_list = [-35.0, -40.0, -45.0, -50.0]
mu0_list = [-3.6, -4.0, -4.4, -4.6, -5.0]
var_param1 = agg_list
var_param2 = phi_entire_list
const_param1 = mu0_list[3]
const_param_name = "mu0"

fig, ax1 = plt.subplots(1, 1)
"""
res_p = df_dd.pivot(index = "Agg. coeff.", columns = "mu0", values = "Phitot")
sns.heatmap(res_p, fmt = 'g', cmap = 'cividis', ax = ax1)
ax1.invert_xaxis()
#ax1.invert_yaxis()
ax1.set_title("$\phi_{entire}$: " + str(phi_entire))
"""

for vp2 in var_param2:
  df = pd.read_csv("./rrWs_" + str(vp2) + ".csv")
  print(df)
  cyt_conc = (vp2 / (TE.V_cyt * TE.Na)) * 1e3  
  for vp1 in var_param1:
    plot_list = line_plots(["Agg. coeff.", var_param1], [const_param_name, const_param1], df, "Phitot")
    print("PLOT LIST: ", plot_list)
  ax1.plot(agg_list, np.asarray(plot_list), marker = "*", label = "$Conc$: " + str(round(cyt_conc,1)))
ax1.set_xlabel("$k_{agg}$")
ax1.set_ylabel("$\phi_{tot}$")
ax1.legend()
plt.show()    
