import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import dendShape
import plot_heat_kagg_khat as panelA
from scipy.signal import savgol_filter
import seaborn as sns
sns.set_context("poster")
#sns.set(font_scale = 0.5)

Length = 20e-6
Rc = 0.5e-6
V_cyt = np.pi * 0.5e-6**2 * Length
Na = 6.023e23
phisat =  1/50e-18


select_khat = 120.0
select_kagg = -100.0

figH = plt.figure(figsize = (14, 54))
ax01H = plt.subplot2grid((5, 2), (0, 0), colspan = 1)
ax02H = plt.subplot2grid((5, 2), (0, 1), colspan = 1)
ax11H = plt.subplot2grid((5, 2), (1, 0), colspan = 1)
ax12H = plt.subplot2grid((5, 2), (1, 1), colspan = 1)
ax21H = plt.subplot2grid((5, 2), (2, 0), colspan = 1)
ax22H = plt.subplot2grid((5, 2), (2, 1), rowspan = 1)
ax31H = plt.subplot2grid((5, 2), (3, 0), rowspan = 1)
ax32H = plt.subplot2grid((5, 2), (3, 1), rowspan = 1)
ax41H = plt.subplot2grid((5, 2), (4, 0), rowspan = 1)
ax42H = plt.subplot2grid((5, 2), (4, 1), rowspan = 1)
#ax51H = plt.subplot2grid((5, 2), (4, 0), rowspan = 1)
#ax52H = plt.subplot2grid((5, 2), (4, 1), rowspan = 1)
#ax61H = plt.subplot2grid((6, 2), (5, 0), rowspan = 1)
#ax62H = plt.subplot2grid((6, 2), (5, 1), rowspan = 1)

ax01H.text(-0.1, 1.1, 'A', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax01H.transAxes)
ax02H.text(-0.1, 1.1, 'B', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax02H.transAxes)
ax11H.text(-0.05, 1.1, 'C', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax11H.transAxes)

ax12H.text(-0.05, 1.1, 'D', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax12H.transAxes)


ax01H.spines[['right', 'top', 'bottom', 'left']].set_visible(False)
ax02H.spines[['right', 'top', 'bottom', 'left']].set_visible(False)
ax11H.spines[['right', 'top', 'bottom', 'left']].set_visible(False)
#ax12H.spines[['right', 'top', 'bottom', 'left']].set_visible(False)
ax01H.set_xticks([])
ax02H.set_xticks([])
ax01H.set_yticks([])
ax02H.set_yticks([])
ax11H.set_xticks([])
#ax12H.set_xticks([])
ax11H.set_yticks([])
#ax12H.set_yticks([])


#ax12H.text(-0.1, 1.1, 'B', weight = "bold",
#        horizontalalignment='left',
#        verticalalignment='bottom',
#        transform=ax12H.transAxes)

ax31H.text(-0.1, 1.1, 'G', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax31H.transAxes)

ax32H.text(-0.1, 1.1, 'H', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax32H.transAxes)

ax21H.text(-0.1, 1.1, 'E', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax21H.transAxes)

ax22H.text(-0.1, 1.1, 'F', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax22H.transAxes)

ax41H.text(-0.1, 1.1, 'I', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax41H.transAxes)

ax42H.text(-0.1, 1.1, 'J', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax42H.transAxes)
#ax51H.text(-0.1, 1.1, 'I',
#        horizontalalignment='left',
#        verticalalignment='bottom',
#        transform=ax51H.transAxes)
#ax52H.text(-0.1, 1.1, 'J',
#        horizontalalignment='left',
#        verticalalignment='bottom',
#        transform=ax52H.transAxes)
"""
ax61H.text(-0.1, 1.1, 'K',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax61H.transAxes)
ax62H.text(-0.1, 1.1, 'L',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax62H.transAxes)
"""
heat_pe = 1000.0
heat_conc = round(1e3 * heat_pe / (Na * V_cyt),2)
line_plots = True
panelA.plot_heat(ax12H, ax11H, heat_pe, [40.0, 70.0, 80.0],[-100.0, -80.0, -40.0], line_plots)
d_insets = ax11H.child_axes
ax12H.set_title(str(heat_conc) + "$\mu M$")
ax12H.plot(0.5, 2.5, marker = "o", color = "limegreen", markersize = 10, markerfacecolor = "none", markeredgewidth = 2)
ax12H.plot(3.5, 3.5, marker = "o", color = "orange",   markersize = 10, markerfacecolor = "none", markeredgewidth = 2)
ax12H.plot(4.5, 7.5, marker = "o", color = "cyan",     markersize = 10, markerfacecolor = "none", markeredgewidth = 2)
ax12H.yaxis.tick_right()
ax12H.yaxis.set_label_position('right')
plt.setp(ax12H.get_yticklabels(), rotation=0)
line_plots = False
heat_pe = 5000.0
panelA.plot_heat(ax22H, ax21H, heat_pe, [40.0, 70.0, 80.0],[-100.0, -80.0, -40.0], line_plots)
heat_conc = round(1e3 * heat_pe / (Na * V_cyt),2)
ax22H.set_title(str(heat_conc) + "$\mu M$")
ax22H.plot(7.5, 2.5, marker = "o", color = "red", markersize = 10, markerfacecolor = "none", markeredgewidth = 2)
ax22H.yaxis.tick_right()
ax22H.yaxis.set_label_position('right')
plt.setp(ax22H.get_yticklabels(), rotation=0)

shape_colors = ["b", "g", "k", "m", "c"]
bar_colors = ['tab:red', 'tab:blue', 'tab:red', 'tab:orange']
def low_phi_absolute():
   #phi_entire = 1800.0
   phi_entire = 1000.0
   k_agg1 = select_kagg
   return phi_entire, k_agg1

def high_phi_absolute():
   phi_entire = 5000.0
   k_agg1 = select_kagg
   return phi_entire, k_agg1

"""
phi_entire, k_agg1 = low_phi_absolute()
df_branches = pd.read_csv("change_k/mu-4.5_probability_" + str(k_agg1) + "_" + str(phi_entire) + "_" + str(select_khat) +  ".csv")
low_conc = round(1e3 * phi_entire / (Na * V_cyt), 3)
ax21H.plot(df_branches["phitot"], np.asarray(df_branches["lowEnergy"]) / 1e3, 'b', linestyle = "--")
ax21H.plot(df_branches["phitot"], np.asarray(df_branches["highEnergy"]) / 1e3, 'magenta', linestyle = "-")
LowEnergy_coord = list(df_branches["lowEnergy"])
minLowEnergy_coord_index = LowEnergy_coord.index(np.nanmin(LowEnergy_coord))
ax21H.text(df_branches.iloc[minLowEnergy_coord_index]["phitot"], np.nanmin(LowEnergy_coord)/1e3 + 0.5, "$E_{Shallow}$", color = "b")
ax21H.plot(df_branches.iloc[minLowEnergy_coord_index]["phitot"], np.nanmin(LowEnergy_coord)/1e3, marker = "X", markerfacecolor = "b", markeredgecolor = "b")
HighEnergy_coord = list(df_branches["highEnergy"])
minHighEnergy_coord_index = HighEnergy_coord.index(np.nanmin(HighEnergy_coord))
ax21H.text(df_branches.iloc[minHighEnergy_coord_index]["phitot"], np.nanmin(HighEnergy_coord)/1e3 - 0.5, "$E_{Sharp}$", color = "magenta")
ax21H.plot(df_branches.iloc[minHighEnergy_coord_index]["phitot"], np.nanmin(HighEnergy_coord)/1e3, marker = "X", markerfacecolor = "magenta", markeredgecolor = "magenta")
low_phi_phitot = df_branches.iloc[minLowEnergy_coord_index]["phitot"]
high_phi_phitot = df_branches.iloc[minHighEnergy_coord_index]["phitot"]
print("HCoords: ", df_branches.iloc[minHighEnergy_coord_index]["phitot"], np.nanmin(HighEnergy_coord)/1e3)
print("LCoords: ", df_branches.iloc[minLowEnergy_coord_index]["phitot"], np.nanmin(LowEnergy_coord)/1e3)
ax21H.set_ylim(-2.0, 2.0)
ax21H.set_ylabel("$10^{3} * K_{B}T$")
ax21H.set_title("Total conc. = " + str(round(low_conc,2)) + "$\mu M$")
ax21H.set_xlabel("$\phi_{tot}$")
ax21H.spines[['right', 'top']].set_visible(False)
ax21H.legend(frameon = False)
ax21H.set_xlim([0, max(df_branches["phitot"])])
"""
phi_entire, k_agg1 = high_phi_absolute()
###Reading phitots in the geom_param_file
df = pd.read_csv("./" + str(phi_entire) + "_" + str(k_agg1) + "geom_param.csv")

##Plotting branches for high phi
df_branches = pd.read_csv("change_k/mu-4.5_probability_" + str(k_agg1) + "_" + str(phi_entire) + "_" + str(select_khat) +  ".csv")
#df_branches = pd.read_csv("./mu-4.5_probability_" + str(k_agg1) + "_" + str(phi_entire) + "_5.0nm.csv")
high_conc = round(1e3 * phi_entire / (Na * V_cyt), 3)
low_branch_smooth = savgol_filter(np.asarray(df_branches["lowEnergy"]), window_length = 15, polyorder = 4)
ax21H.plot(df_branches["phitot"], np.asarray(df_branches["highEnergy"]) / 1e3, 'magenta', linestyle = "-", label = "$E_{Sharp}$")
ax21H.plot(df_branches["phitot"], np.asarray(low_branch_smooth) / 1e3, 'b', linestyle = "--", label = "$E_{Shallow}$")
ax21H.set_ylabel("$10^{3} * K_{B}T$")
ax21H.set_xlabel("$\phi_{tot}$")
LowEnergy_coord = list(low_branch_smooth)
minLowEnergy_coord_index = LowEnergy_coord.index(np.nanmin(LowEnergy_coord))
HighEnergy_coord = list(df_branches["highEnergy"])
minHighEnergy_coord_index = HighEnergy_coord.index(np.nanmin(HighEnergy_coord))
ax21H.plot(df_branches.iloc[minHighEnergy_coord_index]["phitot"], np.nanmin(HighEnergy_coord)/1e3, marker = "X", markerfacecolor = "magenta", markeredgecolor = "magenta")
ax21H.plot(df_branches.iloc[minLowEnergy_coord_index]["phitot"], np.nanmin(low_branch_smooth)/1e3, marker = "X", markerfacecolor = "b", markeredgecolor = "b")
ax21H.set_xlim([0, max(df_branches["phitot"])])
ax21H.set_ylim(top = 10)
ax21H.spines[['right', 'top']].set_visible(False)
ax21H.spines['left'].set_visible(True)
ax21H.yaxis.tick_left()
ax21H.yaxis.set_label_position('left')
axin_shallow = ax21H.inset_axes([0.55, 0.65, 0.42, 0.38])
axin_shallow.plot(df_branches["phitot"], np.asarray(low_branch_smooth)/1e3, 'b', linestyle = "--", label = "$E_{Shallow}$")
axin_shallow.plot(df_branches.iloc[minLowEnergy_coord_index]["phitot"], np.nanmin(low_branch_smooth)/1e3, marker = "X", markerfacecolor = "k", markeredgecolor = "k")
axin_shallow.set_ylim(np.nanmin(low_branch_smooth)/1e3 - 0.01, 10/1e3)
axin_shallow.set_xlim([0, 150])
axin_shallow.set_xlabel("$\phi_{tot}$")
axin_shallow.spines[['right', 'top']].set_visible(False)
ax21H.legend(frameon=False, loc='lower left', ncol=1)


def line_plot_energy():
   #phi_entires = [1000.0, 1400.0, 1800.0, 2000.0, 3000.0, 4000.0, 6000.0]
   phi_entires = [4000.0, 4500.0, 5000.0, 7000.0, 8000.0]
   k_agg1 = select_kagg
   LCON = []
   LEN = []
   LAG = []
   LME = []
   LMPot = [] 
   LCPot = []
   LRm = []
   LCtotalPot = []
   LTotal = []
   HCON = []
   HEN = []
   HAG = []
   HME = [] 
   HMPot = []
   HCPot = []
   HRm = []
   HCtotalPot = []
   HTotal = []
   Hsort = []
   Lsort = []
   for pe in phi_entires:
       print("PHI ENTIRE: ", pe)
       df = pd.read_csv("./" + str(pe) + "_" + str(k_agg1) + "geom_param.csv")
       minLowEnergy = df[df["lowTotal"] == np.nanmin(list(df["lowTotal"])[0:-2])]
       LME.append(minLowEnergy["LME"]) 
       LEN.append(minLowEnergy["LEN"]) 
       LAG.append(minLowEnergy["LAG"]) 
       LCON.append(minLowEnergy["LCON"])
       LMPot.append(minLowEnergy["LMPot"])
       LCE_per_molecule = minLowEnergy["LCE"] / minLowEnergy["phitot"]
       LCPot.append(LCE_per_molecule)
       LRm.append(minLowEnergy["LRm"])
       LCtotalPot.append(LCE_per_molecule + minLowEnergy["LMPot"])
       LTotal.append(minLowEnergy["lowTotal"])    
       """
       lowArea_t = 2 * np.pi * (minLowEnergy["LRm"])**2 * (1 - np.cos(minLowEnergy["LTheta"]))
       lowR0 = 2 * (minLowEnergy["LRm"] + minLowEnergy["LRp"]) * np.sin(minLowEnergy["LTheta"])
       lowArea_c = 2 * np.pi * Rc * Length - np.pi * lowR0**2
       low_phi_t = minLowEnergy["phitot"] / (phisat * lowArea_t)
       print(minLowEnergy["phitot"])
       low_phi_c = (pe - float(minLowEnergy["phitot"])) / (phisat * lowArea_c)
       Lsort.append(low_phi_t/ low_phi_c)
       """
       minHighEnergy = df[df["highTotal"] == np.nanmin(list(df["highTotal"])[0:-2])]
       HME.append(minHighEnergy["HME"]) 
       HEN.append(minHighEnergy["HEN"]) 
       HAG.append(minHighEnergy["HAG"]) 
       HCON.append(minHighEnergy["HCON"])
       HMPot.append(minHighEnergy["HMPot"])
       HRm.append(minLowEnergy["HRm"])
       HTotal.append(minLowEnergy["highTotal"])    
       HCE_per_molecule = np.asarray(minHighEnergy["HCE"]) / np.asarray(minHighEnergy["phitot"])
       HCtotalPot.append(HCE_per_molecule + minHighEnergy["HMPot"])
       HCPot.append(HCE_per_molecule)
       highArea_t = 2 * np.pi * (minHighEnergy["HRm"])**2 * (1 - np.cos(minHighEnergy["HTheta"]))
       highR0 = 2 * (minHighEnergy["HRm"] + minHighEnergy["HRp"]) * np.sin(minHighEnergy["HTheta"])
       highArea_c = 2 * np.pi * Rc * Length - np.pi * highR0**2
       high_phi_t = minHighEnergy["phitot"] / (phisat * highArea_t)
       high_phi_c = (pe - float(minHighEnergy["phitot"])) / (phisat * highArea_c)
       print("Surface fractions: ", high_phi_t, high_phi_c)
       Hsort.append(high_phi_t/ high_phi_c)
   print("Mech potential: ", LMPot)
   print(HMPot)
   conc_list = 1e3 * np.asarray(phi_entires) / (Na * V_cyt)    
   #ax51H.plot(conc_list, Hsort, "k", marker = "o", markerfacecolor = "k", markeredgecolor = "k", label = "High $\phi$")
   #ax51H.plot(conc_list, Lsort, "k", marker = "o", markerfacecolor = "None", markeredgecolor = "k", label = "Low $\phi$")
   #ax51H.set_ylabel("Sorting")
   #ax51H.legend(frameon = False)
   #ax52H.plot(conc_list, np.asarray(HCPot) + np.asarray(HMPot), "k", label = "$\mu_{total}$")
   #ax52H.set_ylabel("$K_{B}T$")
   #ax52H.set_xlabel("Conc $\mu M$")
   #ax51H.set_xlabel("Conc $\mu M$")
   #ax52H.legend()
   
   ax31H.plot(conc_list, np.asarray(LME) / 1e3, "b", label = "Mismatch", marker = "o", mfc = "b", mec = "b")    
   ax31H.plot(conc_list, np.asarray(LAG) / 1e3, "b", label = "Aggregation", marker = "x", mfc = "b", mec = "b")    
   ax31H.plot(conc_list, np.asarray(LEN) / 1e3, "b", label = "Entropy", marker = "*", mfc = "b", mec = "b")    
   ax31H.plot(conc_list, np.asarray(LCON) / 1e3, "b", label = "Constraint", marker = "v", mfc = "b", mec = "b")    
   ax31H.plot(conc_list, [0] * len(conc_list), 'k', linestyle = "--")
   print(LME)
   print(HME)
   ax31H.set_xlabel("Conc $\mu M$")
   ax31H.set_ylabel("$10^{3} * K_{B}T$")
   
   print(HME)
   ax32H.plot(conc_list, np.asarray(HME) / 1e3, "magenta", label = "Mismatch", marker = "o", mfc = "magenta", mec = "magenta")    
   ax32H.plot(conc_list, np.asarray(HAG) / 1e3, "magenta", label = "Aggregation", marker = "x", mfc = "magenta", mec = "magenta")    
   ax32H.plot(conc_list, np.asarray(HEN) / 1e3, "magenta", label = "Entropy", marker = "*", mfc = "magenta", mec = "magenta")    
   ax32H.plot(conc_list, np.asarray(HCON) / 1e3, "magenta", label = "Constraint", marker = "v", mfc = "magenta", mec = "magenta")    
   #ax42H.plot(conc_list, np.asarray(HCPot), "r", label = "Mpotential")    
   #ax42H.plot(conc_list, np.asarray(HCtotalPot), "k", label = "Mpotential")    
   ax32H.plot(conc_list, [0] * len(conc_list), 'k', linestyle = "--")
   ax32H.set_xlabel("Conc $\mu M$")
   #ax32H.set_ylabel("$10^{3} * K_{B}T$")
   ax31H.spines[['right', 'top']].set_visible(False)
   ax32H.spines[['right', 'top']].set_visible(False)
   
   #ax31H.legend()
line_plot_energy()

phi_entire, k_agg1 = low_phi_absolute()
df = pd.read_csv("./" + str(phi_entire) + "_" + str(k_agg1) + "geom_param.csv")

#The following commented code is for plotting the shape variation with respect to phitot change
"""
shape_phitots = [ df.iloc[i]["phitot"] for i in range(0, len(list(df["phitot"])), 5) ]
shape_indices = [ i for i in range(0, len(list(df["phitot"])), 5) ]

for sptot in range(len(shape_phitots) - 1):
    ax31H.arrow(shape_phitots[sptot], -1, 0, 0.1, width = 12.5, head_length = 0.1, facecolor = "k", alpha = shape_phitots[sptot] / max(shape_phitots))
"""

def translate_center_shape(x):
  x = list(x)
  mid_value = 0.5 * (x[-1] - x[0])
  print(x[-1])
  print(x[0])
  print(mid_value)
  mid_point = np.abs(np.asarray(x) - mid_value).argmin()
  print(mid_point)
  x = np.asarray(x) - x[mid_point]
  return x, x[mid_point]


#Finding index in the geom files. The low of low phi and high are stored as -2 and -1 indices. Lets check this
x, y = dendShape.get_shape([0e-6], [df.iloc[-2]["LTheta"]], [1 / df.iloc[-2]["LRm"]], [df.iloc[-2]["LRp"]])
x, mid_point = translate_center_shape(x)
ax41H.plot(x,np.asarray(y) * 1e3, color = "b", linestyle = "--", label = "$E_{Shallow}$")

x, y = dendShape.get_shape([0e-6], [df.iloc[-1]["HTheta"]], [1 / df.iloc[-1]["HRm"]], [df.iloc[-1]["HRp"]])
x, mid_point = translate_center_shape(x)
ax41H.plot(x,np.asarray(y) * 1e3, color = "magenta", label = "$E_{Sharp}$")
ax41H.set_ylabel("Height nm")
ax41H.legend(frameon = False)
ax41H.spines[['right', 'top']].set_visible(False)
#The following commented code is for plotting the shape variation with respect to phitot change
"""
for i in range(len(shape_indices)):
  index = shape_indices[i]
  #rm = df.iloc[index]["LRm"] 
  #theta = df.iloc[index]["LTheta"] 
  #rp = df.iloc[index]["LRp"]
  #r0 = (rm + rp) * np.sin(theta)
  x, y = dendShape.get_shape([0e-6], [df.iloc[index]["LTheta"]], [1 / df.iloc[index]["LRm"]], [df.iloc[index]["LRp"]])
  x, mid_point = translate_center_shape(x)
  #ax41H.plot(x,np.asarray(y), color = "k", alpha = shape_phitots[i] / max(shape_phitots) )
  x, y = dendShape.get_shape([0e-6], [df.iloc[index]["HTheta"]], [1 / df.iloc[index]["HRm"]], [df.iloc[index]["HRp"]])
  x, mid_point = translate_center_shape(x)
  #ax51H.plot(x,np.asarray(y), color = shape_colors[i])
  ax51H.plot(x,np.asarray(y), color = "k", alpha = shape_phitots[i] / max(shape_phitots) )

#ax4.set_yticks([0])
ax51H.set_xlabel("x $\mu m$")
ax51H.set_ylabel("High $\phi$\nh $\mu m$")
"""
#ax51H.spines[['right', 'top']].set_visible(False)
#ax51H.spines[['right', 'top']].set_visible(False)

phi_entire, k_agg1 = high_phi_absolute()
df = pd.read_csv("./" + str(phi_entire) + "_" + str(k_agg1) + "geom_param.csv")

print(df.iloc[-1]["HRm"])
x, y = dendShape.get_shape([0e-6], [df.iloc[-1]["HTheta"]], [1 / df.iloc[-1]["HRm"]], [df.iloc[-1]["HRp"]])
x, mid_point = translate_center_shape(x)
ax42H.plot(x,np.asarray(y) * 1e3, color = "magenta", label = "$E_{Sharp}$")
ax42H.set_ylabel("Height nm")
ax42H.legend(frameon = False)
ax42H.spines[['right', 'top']].set_visible(False)


shape_phitots = [ df.iloc[i]["phitot"] for i in range(2, len(list(df["phitot"])), 5) ]
shape_indices = [ i for i in range(2, len(list(df["phitot"])), 5) ]

#The following commented code is for plotting the shape variation with respect to phitot change
"""
for sptot in range(len(shape_phitots)):
    ax32H.arrow(shape_phitots[sptot], -10, 0, 1, width = 50, head_length = 1, facecolor = "k", alpha = shape_phitots[sptot] / max(shape_phitots))


for i in range(len(shape_indices)):
  index = shape_indices[i]
  #rm = df.iloc[index]["LRm"] 
  #theta = df.iloc[index]["LTheta"] 
  #rp = df.iloc[index]["LRp"]
  #r0 = (rm + rp) * np.sin(theta)
  x, y = dendShape.get_shape([0e-6], [df.iloc[index]["LTheta"]], [1 / df.iloc[index]["LRm"]], [df.iloc[index]["LRp"]])
  x, mid_point = translate_center_shape(x)
  #ax42H.plot(x,np.asarray(y) * 1e3, color = shape_colors[i])
  #ax42H.plot(x,np.asarray(y), color = "k", alpha = shape_phitots[i] / max(shape_phitots) )
  x, y = dendShape.get_shape([0e-6], [df.iloc[index]["HTheta"]], [1 / df.iloc[index]["HRm"]], [df.iloc[index]["HRp"]])
  x, mid_point = translate_center_shape(x)
  #ax52H.plot(x,np.asarray(y))
  #ax52H.plot(x,np.asarray(y), color = shape_colors[i])
  ax52H.plot(x,np.asarray(y), color = "k", alpha = shape_phitots[i] / max(shape_phitots) )
"""
ax42H.spines[['right', 'top']].set_visible(False)
ax42H.spines[['right', 'top']].set_visible(False)
#ax52H.spines[['right', 'top']].set_visible(False)
#ax52H.spines[['right', 'top']].set_visible(False)

ax41H.set_xlabel("x $\mu m$")
ax42H.set_xlabel("x $\mu m$")

#circle00 = plt.Circle((0.0,-0.5), 0.5, color = 'grey')
#ax41H.add_patch(circle00)
#circle01 = plt.Circle((0.0,-0.5), 0.5, color = 'grey')
#ax42H.add_patch(circle01)

#circle1 = plt.Circle((0.0,-0.5), 0.5, color = 'grey')
#ax51H.add_patch(circle1)
#circle2 = plt.Circle((0.0,-0.5), 0.5, color = 'grey')
#ax52H.add_patch(circle2)
#ax52H.set_xlim([-0.5, 0.5])
#ax51H.set_xlim([-0.5, 0.5])
#ax52H.set_ylim([-0.05, 0.15])
#ax51H.set_ylim([-0.05, 0.15])
figH.subplots_adjust(
    hspace=0.8,
    wspace=0.5,
    bottom=0.05,
    top=0.95
)

panel_f_shrink = 0.75
pos = ax21H.get_position()
ax21H.set_position([pos.x0, pos.y0, pos.width * panel_f_shrink, pos.height])

heatmap_shrink = 0.85
for ax_hm in [ax12H, ax22H]:
    pos = ax_hm.get_position()
    ax_hm.set_position([pos.x0, pos.y0, pos.width * heatmap_shrink, pos.height])

con_ef = mpatches.ConnectionPatch(
    xyA=(7.5, 2.5), coordsA="data",          axesA=ax22H,
    xyB=(1.0, 0.5), coordsB="axes fraction", axesB=ax21H,
    arrowstyle="->", color="red", lw=1.5, zorder=5, clip_on=False
)
figH.add_artist(con_ef)

conn_colors  = ['limegreen', 'orange', 'cyan']
marker_xy    = [(0.5, 2.5), (3.5, 3.5), (4.5, 7.5)]
for inset, color, coord in zip(d_insets, conn_colors, marker_xy):
    con = mpatches.ConnectionPatch(
        xyA=coord,      coordsA="data",          axesA=ax12H,
        xyB=(1.0, 0.5), coordsB="axes fraction", axesB=inset,
        arrowstyle="->", color=color, lw=1.5, zorder=5, clip_on=False
    )
    figH.add_artist(con)

print(df)
figH.savefig("Fig1.png", dpi=200)  # saved copy of the figure
plt.show()
