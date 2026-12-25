from matplotlib import pyplot as plt 
import numpy as np 
from matplotlib.animation import FuncAnimation  
import pandas as pd
import matplotlib.patches as patches
import dendShape
import matplotlib
matplotlib.rcParams.update({'font.size': 14})
#import totalEnergy as TE
   
# initializing a figure in  
# which the graph will be plotted 
#directory = "../sample_plot_wave_speed"
phi_entire = 5000.0
Length = 20
dendDia = 1e-6
V_cyt = np.pi * ( 0.5 * dendDia )**2 * Length * 1e-6
conc = round(1e3 * phi_entire / (6.0223e23 * V_cyt), 2)
branch = "High"
k_agg = -100.0
mu0_exp = -4.5
select_khat = 120.0
saddle_start = 4e-6
#filename = str(phi_entire) + "_" + str(k_agg) + ".csv"
#df = pd.read_csv(directory + "/" + filename)
energy_file = pd.read_csv("change_k/mu-4.5_probability_" + str(k_agg) + "_" + str(phi_entire) + "_" + str(select_khat) +  ".csv")
fig = plt.figure()  
highEnergy_branch = energy_file["highEnergy"]
highEnergy_phitot = energy_file["phitot"]
lowEnergy_branch = energy_file["lowEnergy"]
lowEnergy_phitot = energy_file["phitot"]

min_low_phitot = lowEnergy_phitot.iloc[-1] 
"""
if branch == "Low":
    ylim_max = 0.05
else:
    ylim_max = 0.15
"""    
# marking the x-axis and y-axis
if branch == "Low":
    zoom_y = 0.0005
else:
    zoom_y = 0.2

fig = plt.figure(figsize = (12,8))
axis = plt.axes(xlim =(3, 6),  
                ylim =(-0.25, 0.25)) 
fig.subplots_adjust(left=0.25, bottom = 0.01)
axin = axis.inset_axes([0.5, 1.25, 0.5, 2.0])
axin.set_xlim([0, phi_entire])
axin.set_ylim([min(np.asarray(highEnergy_branch) / 1e3) - 1, 0])
axin_zoom = axis.inset_axes([0.0, 1.75, 0.2, 1.0])
axin_zoom.set_xlim([3, 6])
axin_zoom.set_ylim([0, zoom_y])
axis.set_ylabel("Height $\mu m$")
axis.set_xlabel("x $\mu m$")
axis.spines[['right', 'top', 'bottom', 'left']].set_visible(False)  
axin.spines[['right', 'top']].set_visible(False)  
axin_zoom.spines[['right', 'top']].set_visible(False)  
axin.set_xlabel("$\phi_{tot}$")
axin.set_ylabel("Energy \n $10^{3} K_{B}T$")
axin_zoom.set_xlabel("x $\mu m$")
axin_zoom.set_ylabel("Height $\mu m$")
axin_zoom.set_title("Zoomed in shape")
#axis.set_yticks([])
#axis.set_xticks([])
# initializing a line variable 
line, = axis.plot([], [], lw = 1.0, color = "r")  
line_saddle_1, = axis.plot([], [], lw = 1, color = 'g')  
line_saddle_2, = axis.plot([], [], lw = 1, color = 'g')  

line_zoom, = axin_zoom.plot([], [], lw = 1, color = 'r')  
line_saddle_1_zoom, = axin_zoom.plot([], [], lw = 1, color = 'g')  
line_saddle_2_zoom, = axin_zoom.plot([], [], lw = 1, color = 'g')  

line_ax, = axis.plot([], [], lw = 1, color = "k")  
line_ay, = axis.plot([], [], lw = 1, color = "k")  
line_cytosol, = axis.plot([], [], marker = "o", markerfacecolor = "y", markeredgecolor = "y", markersize = "1.0", ls = "")
line_membrane, = axis.plot([], [], marker = "o", markerfacecolor = "r", markeredgecolor = "r", markersize = "1.0", ls = "")
line_rect1, = axis.plot([], [], marker = "o", markerfacecolor = "r", markeredgecolor = "r", markersize = "1.0", ls = "")
line_rect2, = axis.plot([], [], marker = "o", markerfacecolor = "y", markeredgecolor = "y", markersize = "1.0", ls = "")
line_low_energy, = axin.plot([], [], lw = 1.0, linestyle = "--", color = "k")
line_low_energy_marker, = axin.plot([], [], marker = "o", markerfacecolor = "r", markeredgecolor = "k", markersize = "4.0", ls = "")
line_high_energy, = axin.plot([], [], lw = 1.0, color = "k")
line_high_energy_marker, = axin.plot([], [], marker = "o", markerfacecolor = "r", markeredgecolor = "k", markersize = "4.0", ls = "")
#scale_x = axis.text(3.5, 0.04, "200 $n m$", fontsize=8)   
#scale_y = axis.text(3.4, 0.042, "100 $n m$", fontsize=8, rotation = 90)   
annotAE = axin.annotate(branch + ' $\phi$ shape,\nConc: = ' + str(round(conc, 1)) + '$\mu M$', (0.6, 0.15), xycoords='figure fraction')
rect1_x_start = 3.0
rect1_y_start = -0.25
width1 = 3.0
width2 = 0.25
#rect1 = patches.Rectangle((rect1_x_start, rect1_y_start), width1, width2, linewidth=1, edgecolor='g', facecolor='g', alpha = 0.5)
"""
rect2_x_start = 5.5
rect2_y_start = 0.10
width2 = 0.2
rect2 = patches.Rectangle((rect2_x_start, rect2_y_start), width2, width2, linewidth=1, edgecolor='r', facecolor='none')
"""
rect1 = patches.Rectangle((rect1_x_start, rect1_y_start), width1, width2, linewidth=1, edgecolor='y', facecolor='y')
axis.add_patch(rect1)
def init():  
    line.set_data([], []) 
    line_saddle_1.set_data([], []) 
    line_saddle_2.set_data([], []) 
    line_zoom.set_data([], []) 
    line_saddle_1_zoom.set_data([], []) 
    line_saddle_2_zoom.set_data([], []) 
    line_ax.set_data([], []) 
    line_ay.set_data([], []) 
    line_cytosol.set_data([], [])
    line_membrane.set_data([], [])
    #line_rect1.set_data([], [])
    #line_rect2.set_data([], [])
    line_low_energy.set_data([], [])
    line_low_energy_marker.set_data([], [])
    line_high_energy.set_data([], [])
    line_high_energy_marker.set_data([], [])
    print("lines init")
    return line, 
   
def animate(i): 
    plt.subplots_adjust(left=0.2)
    axis.set_aspect(1.0)
    x = X_list[i]
    y = Y_list[i]
    x_saddle_1 = X_saddle_start[i]
    y_saddle_1 = Y_saddle_start[i]
    x_saddle_2 = X_saddle_end[i]
    y_saddle_2 = Y_saddle_end[i]
    x_ah = [3.5, 3.7]
    y_ah = [0.04, 0.04] 
    x_av = [3.5, 3.5]
    y_av = [0.04, 0.14] 
    line.set_data(x, y) 
    line_saddle_1.set_data(x_saddle_1, y_saddle_1)
    line_saddle_2.set_data(x_saddle_2, y_saddle_2)
    line_zoom.set_data(x, y) 
    line_saddle_1_zoom.set_data(x_saddle_1, y_saddle_1)
    line_saddle_2_zoom.set_data(x_saddle_2, y_saddle_2)
    line_low_energy.set_data(lowEnergy_phitot, np.asarray(lowEnergy_branch) / 1e3)
    line_high_energy.set_data(highEnergy_phitot, np.asarray(highEnergy_branch) / 1e3)
    if branch == "Low":
        line_low_energy_marker.set_data([lowEnergy_phitot[E_idx[i]]], [lowEnergy_branch[E_idx[i]] / 1e3])
    if branch == "High":
        line_high_energy_marker.set_data([highEnergy_phitot[E_idx[i]]], [highEnergy_branch[E_idx[i]] / 1e3])
    color_scale = (phi_entire - Phitot_list[i]) / phi_entire
    rect1.set_alpha(color_scale)
    
    return line, line_saddle_1, line_low_energy

def last_phitot(df):
    for i in range(len(df)):
        max_phitot = df.iloc[i]["phitot"]
        if np.isnan(df.iloc[i]["lowEnergy"]):
            break
    return max_phitot

X_list = []
Y_list = []
X_saddle_start = []
Y_saddle_start = []
X_saddle_end = []
Y_saddle_end = []
phitot_extract = []
Phitot_list = []
E_idx = []
directory = "./"
df = pd.read_csv(directory + "/" + str(phi_entire) + "_" + str(k_agg) + "geom_param.csv")
df_all = pd.read_csv("change_k/mu-4.5_probability_" + str(k_agg) + "_" + str(phi_entire) + "_" + str(select_khat) +  ".csv")
low_phitot = last_phitot(df_all)
print("highest possible phitot: ", low_phitot)
# Animate up to 20% beyond the phitot at the energy minimum of the selected branch
energy_col = "highEnergy" if branch == "High" else "lowEnergy"
phitot_Emin = df_all.loc[df_all[energy_col].idxmin(), "phitot"]
print("phitot at energy minimum: ", phitot_Emin)
phitot_end = 1.2 * phitot_Emin
df = df.drop_duplicates(subset = "phitot").sort_values("phitot").reset_index(drop = True)
nearest_end = df.iloc[[(df["phitot"] - phitot_end).abs().idxmin()]]
df = pd.concat([df[df["phitot"] < phitot_end], nearest_end]).drop_duplicates(subset = "phitot").reset_index(drop = True)
for i in range(0, len(df)):
    #df = pd.read_csv(directory + "/" + str(branch) + "Conc_" + str(conc) + "_" + str(phitot) + ".csv")
    if branch == "Low":
       if df.iloc[i]["phitot"] > (low_phitot - 10):
          print("The highest phitot reached: ", df.iloc[i]["phitot"], df.iloc[i - 1]["phitot"])
          break
    if branch == "Low":
       theta = df.iloc[i]["LTheta"]
       rm = df.iloc[i]["LRm"]
       rp = df.iloc[i]["LRp"]
    if branch == "High":
       theta = df.iloc[i]["HTheta"] 
       rm = df.iloc[i]["HRm"]
       rp = df.iloc[i]["HRp"]
    print(rm, theta, rp)   
    x, y = dendShape.get_shape([saddle_start], [theta], [1 / rm], [rp])
    end_coord = (saddle_start + 2 * (rm + rp) * np.sin(theta)) * 1e6
    dome_start = (saddle_start + rp * np.sin(theta)) * 1e6
    dome_end = (saddle_start + 2 * (rm + rp) * np.sin(theta) - rp * np.sin(theta)) * 1e6
    x_array = np.asarray(x)
    y_array = np.asarray(y)
    dome_indices = np.where( (x_array > dome_start) & (x_array < dome_end) )
    saddle_indices_start = np.where( (x_array < dome_start) & (x_array > saddle_start *  1e6) )
    saddle_indices_end = np.where( (x_array < end_coord) & (x_array > dome_end) )
    X_saddle_start.append(x_array[saddle_indices_start])
    Y_saddle_start.append(y_array[saddle_indices_start])
    X_saddle_end.append(x_array[saddle_indices_end])
    Y_saddle_end.append(y_array[saddle_indices_end])
    X_list.append(x_array[dome_indices])
    Y_list.append(y_array[dome_indices])
    Phitot_list.append(df.iloc[i]["phitot"])
    E_idx.append((energy_file["phitot"] - df.iloc[i]["phitot"]).abs().idxmin())

# Extend y limits so the tallest shape is visible
y_max = 1.1 * max(np.max(np.concatenate([yd, ys1, ys2])) for yd, ys1, ys2 in zip(Y_list, Y_saddle_start, Y_saddle_end))
axis.set_ylim([-0.25, max(0.25, y_max)])
axin_zoom.set_ylim([0, max(zoom_y, y_max)])

print("list populated")
anim = FuncAnimation(fig, animate, init_func = init, frames = len(X_list), interval = 10, cache_frame_data=False, blit = True) 
  
   
anim.save(str(branch) + "_" + str(phi_entire) + '_shape.mp4', writer = 'ffmpeg', fps = 10) 


