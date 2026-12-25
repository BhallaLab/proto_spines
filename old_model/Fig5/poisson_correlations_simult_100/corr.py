import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from numpy.polynomial.polynomial import polyfit
from scipy.optimize import curve_fit
from scipy.stats import norm
sns.set_context("poster")

def violin_split(list1, list2, var1, var2, group_name, parameter):
    arranged_list = []
    arranged_var = []
    arranged_group = []
    df = pd.DataFrame()
    for l1 in range(len(list1)):
        arranged_list.append(list1[l1])
        arranged_var.append(var1)
        arranged_group.append(group_name)
    for l2 in range(len(list2)):
        arranged_list.append(list2[l2])
        arranged_var.append(var2)
        arranged_group.append(group_name)
    df[parameter] = arranged_list
    df["Region"] = arranged_var
    df["Group"] = arranged_group
    return df

def make_violin_plot(distances_stim, distances_bg, speed_dt_stim, speed_dt_bg, axis):
    df_violin_distance = violin_split(distances_stim, distances_bg, "C", "NC", "Distances", "value")
    df_violin_speed = violin_split(speed_dt_stim, speed_dt_bg, "C", "NC", "Speeds", "value")
    print(df_violin_distance)
    df_all = pd.DataFrame()
    df_all = pd.concat([df_violin_distance, df_violin_speed], ignore_index = True)
    axis.set_yticks([])
    axis.set_yticks([])
    axis_out = sns.violinplot(x = "Group", y = "value", hue = "Region", data = df_all, split = True, ax = axis)
    axis_out.set_ylabel("Distance in $\mu m$, \n Speed in $\mu m/s$")
    axis_out.legend(frameon = False)

def gaussian_fit(x, mu, sigma, A):
    return A * np.exp(- (x - mu)**2 / (2 * sigma**2))

def fit_plot(data, bin_size):
       counts, bin_edges = np.histogram(data, bins=bin_size)
       bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
       initial_mean = np.mean(data)
       initial_sigma = np.std(data)
       initial_amplitude = np.max(counts) # Max height of the histogram
       popt, pcov = curve_fit(
       gaussian_fit,
       bin_centers,
       counts,
       p0=[initial_mean, initial_sigma, initial_amplitude]
       )
       x_fit = np.linspace(bin_edges[0], bin_edges[-1], 100)

       y_fit = gaussian_fit(x_fit, *popt)
       return x_fit, y_fit

def make_histogram(data1, data2, axis, color1="b", color2="orange"):
    axis.hist(data1, color = color1, label = "C")
    x_fit, y_fit = fit_plot(data1, 10)
    axis.plot(x_fit, y_fit, color = color1)
    axis.hist(data2, alpha = 0.5, color = color2, label = "NC")
    x_fit, y_fit = fit_plot(data2, 10)
    axis.plot(x_fit, y_fit, color = color2)

def make_histogram_with_fit(data1, data2, axis, bins=30):
    counts1, edges1, _ = axis.hist(data1, bins=bins, color="b", label="C", alpha=0.7)
    counts2, edges2, _ = axis.hist(data2, bins=bins, color="orange", label="NC", alpha=0.5)
    bw1 = edges1[1] - edges1[0]
    bw2 = edges2[1] - edges2[0]
    x1 = np.linspace(min(data1), max(data1), 300)
    mu1, std1 = norm.fit(data1)
    axis.plot(x1, norm.pdf(x1, mu1, std1) * len(data1) * bw1, color="b", lw=2)
    x2 = np.linspace(min(data2), max(data2), 300)
    mu2, std2 = norm.fit(data2)
    axis.plot(x2, norm.pdf(x2, mu2, std2) * len(data2) * bw2, color="orange", lw=2)

def get_trial(trial_num, kcat, bfreq):
    tag_string = "NstimL_10.0_kcat_enz_tiam_" + str(kcat) + "_spine_spacing_30.0_spacing_1.0_bfreq_" + str(bfreq) + "_coactive_1.0_mixed_True_trial_" + str(trial_num)
    stim_db = pd.read_csv(tag_string + "stim.csv") 
    bg_db = pd.read_csv(tag_string + "bg.csv") 
    velocities_stim = []
    velocities_bg = []
    speed_dt_stim = []
    speed_dt_bg = []
    distances_stim = []
    distances_bg = []
    count = 0
    threshold_dt = 0.1
    for i in range(len(stim_db) - 1):
        delta_t_stim = stim_db.iloc[i + 1]["timeC"] - stim_db.iloc[i]["timeC"]
        delta_t_bg = bg_db.iloc[i + 1]["timeIC"] - bg_db.iloc[i]["timeIC"]
        delta_x_stim = 1e6 * (stim_db.iloc[i + 1]["locC"] - stim_db.iloc[i]["locC"])
        delta_x_bg = 1e6 * (bg_db.iloc[i + 1]["locIC"] - bg_db.iloc[i]["locIC"])
        if delta_t_stim < 2.0 and delta_t_stim >= threshold_dt and delta_t_bg >= threshold_dt:
          bg_speed = delta_x_bg**2 / delta_t_bg
          velocities_bg.append( bg_speed )
          stim_speed = delta_x_stim**2 / delta_t_stim
          velocities_stim.append( stim_speed )
        if delta_t_stim < 2.0 and delta_t_stim >= threshold_dt and delta_t_bg >= threshold_dt:
          speed_dt_stim.append( delta_x_stim / delta_t_stim )
          speed_dt_bg.append( delta_x_bg / delta_t_bg )
          distances_stim.append(delta_x_stim)
          distances_bg.append(delta_x_bg)
    #ax1.scatter(speed_dt_stim, np.linspace(0, len(speed_dt_stim), len(speed_dt_stim)), color = "b")
    #ax1.scatter(speed_dt_bg, np.linspace(0, len(speed_dt_bg), len(speed_dt_bg)), color = "orange")
    #ax2.scatter(distances_stim, np.linspace(0, len(distances_stim), len(distances_stim)), color = "b")
    #ax2.scatter(distances_bg, np.linspace(0, len(distances_bg), len(distances_bg)), color = "orange")
    #make_violin_plot(distances_stim, distances_bg, speed_dt_stim, speed_dt_bg, ax3)
    #make_histogram(distances_stim, distances_bg, ax1)
    #make_histogram(speed_dt_stim, speed_dt_bg, ax2)
    #ax1.set_xlabel("Distance in $\Delta t$ $(\mu m)$")
    #ax2.set_xlabel("Speed $(\mu m/s)$")
    #print("Average stim speed: ", len(velocities_stim), np.mean(velocities_stim))
    #print("Average bg speed: ", len(velocities_bg), np.mean(velocities_bg))
    return distances_stim, distances_bg, speed_dt_stim, speed_dt_bg

def collate_data(freq, kcat, axes):
   collated_x_stim = []
   collated_x_bg = []
   collated_v_stim = []
   collated_v_bg = []
   for i in range(20):
      x_stim, x_bg, v_stim, v_bg = get_trial(i, kcat, freq)
      collated_x_stim = collated_x_stim + x_stim
      collated_x_bg = collated_x_bg + x_bg
      collated_v_stim = collated_v_stim + v_stim
      collated_v_bg = collated_v_bg + v_bg
   #axes[0].set_title("F = " + str(freq) + "Hz")
   #axes[0].set_xlabel("Distance corr. $\mu m$")
   #axes[1].set_xlabel("Speed corr. $\mu m / s$")
   #make_histogram(collated_x_stim, collated_x_bg, axes[0])
   #make_histogram(collated_v_stim, collated_v_bg, axes[1])
   df_x = pd.DataFrame()
   df_x["x_stim"] = collated_x_stim
   df_x["x_bg"] = collated_x_bg
   df_x.to_csv("./histX_" + str(kcat) + "_" + str(freq) + ".csv")
   df_v = pd.DataFrame()
   df_v["v_stim"] = collated_v_stim
   df_v["v_bg"] = collated_v_bg
   df_v.to_csv("./histV_" + str(kcat) + "_" + str(freq) + ".csv")
   #axes[0].spines[['top', 'right']].set_visible(False)
   #axes[1].spines[['top', 'right']].set_visible(False)
   #axes[0].legend(frameon = False)
   #axes[1].legend(frameon = False)
   return collated_x_stim, collated_x_bg, collated_v_stim, collated_v_bg

#fig, ax = plt.subplots(1,1)
#x_stim, x_bg, v_stim, v_bg = collate_data(1.0, 50.0,ax)
#make_histogram(x_stim, x_bg, ax)
#plt.show()
