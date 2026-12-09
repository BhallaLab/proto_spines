import pandas as pd
import matplotlib.colors as mcolors
import dendShape
import math
import numpy as np
import matplotlib.pyplot as plt
import readXML as RX
import xml.etree.ElementTree as ET
import seaborn as sns
import energy_process as EP
from mpl_toolkits.mplot3d import Axes3D
import readXML as RX
import NVsConc_energy as NCE
import matplotlib.ticker as mticker
from matplotlib.patches import Rectangle 
from matplotlib.colors import LogNorm, Normalize
from matplotlib.colors import LinearSegmentedColormap
sns.set_context("poster", font_scale = 1.1)

# ---------------------------------------------------------------------------
# Cache for the panels that read raw MOOSE XML output (panels D-H).
# The raw *membrane.xml / *cytosol.xml files are ~700 MB and are NOT in the
# repository. The first time extract_conc_profile / extract_line_conc run on
# the raw data, their return values are stored in ./xml_cache/*.pkl.gz. Later
# runs (and the repository copy) use only the cache, so the raw XML is
# needed only if you delete xml_cache/ or change the simulation data.
# ---------------------------------------------------------------------------
import os, re, gzip, pickle, functools
CACHE_DIR = "xml_cache"
def cached(func):
    @functools.wraps(func)
    def wrapper(*args):
        key = func.__name__ + "__" + "_".join(str(a) for a in args)
        key = re.sub(r"[^A-Za-z0-9.\-]+", "_", key)
        path = os.path.join(CACHE_DIR, key + ".pkl.gz")
        if os.path.exists(path):
            with gzip.open(path, "rb") as f:
                return pickle.load(f)
        result = func(*args)
        os.makedirs(CACHE_DIR, exist_ok = True)
        with gzip.open(path, "wb") as f:
            pickle.dump(result, f, protocol = 4)
        return result
    return wrapper
#import pylustrator
#pylustrator.start()



KBT = EP.KBT
Na = EP.Na
RT = EP.RT
RT_kcal_mol = EP.RT_kcal_mol #kcal/mol
k = EP.k
khat = EP.khat
kentropy = KBT
Cp = EP.Cp
typeStim = "b"
yratio = 1.0
ypos_list = [0.25]
nb_perturb = 4.0
num_spine_list = [2, 3]
cyt_conc_list = np.asarray([0.6e-3, 0.8e-3, 1.0e-3, 1.2e-3]) * 1e3
spine_spacing_list = [0.2, 0.3, 0.4, 0.5, 0.75, 1.0, 1.25, 1.5]
spine_create_delay_list = [2.0, 5.0, 10.0, 15.0]
time_of_plot = 60
trial_plots = True
phisat = EP.phisat
Length = 20e-6
diffL = 20e-9
v_voxel = np.pi * (EP.Rc)**2 * diffL
v_cyt = np.pi * (EP.Rc)**2 * Length
plot_save_dt = 0.05
shape_dt = 0.2
threshold_val = 0.0002
membrane_detect = 1e-1
k_agg = -100.0

def scatter_hist(x, y, ax, ax_histx, ax_histy):
    # no labels
    ax_histx.tick_params(axis="x", labelbottom=False)
    ax_histy.tick_params(axis="y", labelleft=False)

    # the scatter plot:
    ax.scatter(x, y, s = 0.5)

    # now determine nice limits by hand:
    binwidth = 0.05
    xymax = max(np.max(np.abs(x)), np.max(np.abs(y)))
    lim = (int(xymax/binwidth) + 1) * binwidth

    bins = np.arange(-lim, lim + binwidth, binwidth)
    ax_histx.hist(x, bins=bins)
    ax_histy.hist(y, bins=bins, orientation='horizontal')

def get_parameters(conc, spacing, spine_index, delay):
   df = pd.read_csv("./CytConc_" + str(conc) + "_ns_2_spine_create_delay_" + str(delay) + "_spine_spacing_" + str(spacing) + "hmean.csv")
   print("./CytConc_" + str(conc) + "_ns_2_spine_create_delay_" + str(delay) + "_spine_spacing_" + str(spacing) + "hmean.csv")
   print(df)
   for i in range(len(df)):
      if np.isnan(df.iloc[i]["1"]) == False:
         init_loc = i
         break
   df = pd.read_csv("./CytConc_" + str(conc) + "_ns_2_spine_create_delay_" + str(delay) + "_spine_spacing_" + str(spacing) + "shapeTimes.csv")
   print("Time: ", df.iloc[init_loc]["0"])
   time_2_init = df.iloc[init_loc]["0"]
   params = ["hmean", "theta", "sstart", "rp"]
   for p in params:
      df = pd.read_csv("./CytConc_" + str(conc) + "_ns_2_spine_create_delay_" + str(delay) + "_spine_spacing_" + str(spacing) + p + ".csv")
      globals()[p] = df.iloc[init_loc][str(spine_index)]
      print(globals()[p])
   x, y = dendShape.get_shape([globals()["sstart"]], [globals()["theta"]], [globals()["hmean"]], [globals()["rp"]])
   return x, y, time_2_init

def get_parameters_merge(conc, spacing, spine_index, delay):
   print("Getting merge conditions")
   df = pd.read_csv("./CytConc_" + str(conc) + "_ns_2_spine_create_delay_" + str(delay) + "_spine_spacing_" + str(spacing) + "hmean.csv")
   print(df)
   df.to_csv("./mergeDf" + str(conc) + str(spacing) + ".csv")
   for i in range(len(df)):
      if np.isnan(df.iloc[i]["1"]) == False:
         init_loc = i
         break
   for i in range(init_loc, len(df)):
      if np.isnan(df.iloc[i]["1"]) == True:
         merge_loc = i - 1
         break
   df = pd.read_csv("./CytConc_" + str(conc) + "_ns_2_spine_create_delay_" + str(delay) + "_spine_spacing_" + str(spacing) + "shapeTimes.csv")
   print("Time: ", df.iloc[merge_loc]["0"])
   time_2_merge = df.iloc[merge_loc]["0"]
   params = ["hmean", "theta", "sstart", "rp"]
   for p in params:
      df = pd.read_csv("./CytConc_" + str(conc) + "_ns_2_spine_create_delay_" + str(delay) + "_spine_spacing_" + str(spacing) + p + ".csv")
      globals()[p] = df.iloc[merge_loc][str(spine_index)]
      print(globals()[p])
   x, y = dendShape.get_shape([globals()["sstart"]], [globals()["theta"]], [globals()["hmean"]], [globals()["rp"]])
   return x, y, time_2_merge


def get_parameters_select_time(conc, spacing, time, spine_index, delay):
   df = pd.read_csv("./CytConc_" + str(conc) + "_ns_2_spine_create_delay_" + str(delay) + "_spine_spacing_" + str(spacing) + "hmean.csv")
   print("./CytConc_" + str(conc) + "_ns_2_spine_create_delay_" + str(delay) + "_spine_spacing_" + str(spacing) + "hmean.csv")
   df = pd.read_csv("./CytConc_" + str(conc) + "_ns_2_spine_create_delay_" + str(delay) + "_spine_spacing_" + str(spacing) + "shapeTimes.csv")
   loc_index = int(time / 0.2)
   print("Loc index: ", loc_index)
   print(df.iloc[loc_index])
   time_2_init = df.iloc[loc_index]["0"]
   params = ["hmean", "theta", "sstart", "rp"]
   for p in params:
      df = pd.read_csv("./CytConc_" + str(conc) + "_ns_2_spine_create_delay_" + str(delay) + "_spine_spacing_" + str(spacing) + p + ".csv")
      globals()[p] = df.iloc[loc_index][str(spine_index)]
      print(globals()[p])
   x, y = dendShape.get_shape([globals()["sstart"]], [globals()["theta"]], [globals()["hmean"]], [globals()["rp"]])
   return x, y


def remove_nan(lst):
    lst_nan = []
    for i in lst:
        if np.isnan(i) == False:
            lst_nan.append(i)
    return lst_nan        

def min_space(axis):
    N = 2
    conc_list = []
    delay_list = []
    spacing_list = []
    N_list = []
    df = pd.DataFrame()
    cyt_conc_list = np.asarray([0.2e-3, 0.4e-3, 0.6e-3, 0.8e-3])
    spine_create_delay_list = [0.2, 5.0, 10.0, 15.0, 25.0]
    for conc in cyt_conc_list:
       for spine_create_delay in spine_create_delay_list:
           minimum_spacing = spine_spacing_list[-1]
           for spine_spacing in spine_spacing_list:
               tag_string = "CytConc_" + str(conc) + "_ns_" + str(N) + "_spine_create_delay_" + str(spine_create_delay) + "_spine_spacing_" + str(spine_spacing)
               phi = pd.read_csv("./" + tag_string + "phi.csv")
               finalN = len(remove_nan(phi.iloc[-1][1:]))
               if finalN > 1:
                  if spine_spacing < minimum_spacing:
                     minimum_spacing = spine_spacing
                     maxN = finalN
           N_list.append(maxN)           
           spacing_list.append(minimum_spacing)
           conc_list.append(conc * 1e3)
           delay_list.append(spine_create_delay)
    df["Total Conc"] = conc_list
    df["delay"] = delay_list
    df["spacing"] = spacing_list
    df["FinalN"] = N_list
    res = df.pivot(index = "Total Conc", columns = "delay", values = "spacing")
    axis = sns.heatmap(res, cmap = 'cividis', ax = axis, cbar_kws = {"label" : "Minimum spacing $\mu m$"})
    axis.set_yticklabels(axis.get_yticklabels(), rotation = 0)
    axis.invert_yaxis()
    axis.set_xlabel("Time delay (s)")
    axis.set_ylabel("Total Conc ($\mu M$)")
    return df


@cached
def extract_line_conc(cytConc, N, spine_create_delay, spine_spacing, filename, time_plot):
       tag_string = "CytConc_" + str(round(cytConc * 1e-3, 5)) + "_ns_" + str(N) + "_spine_create_delay_" + str(spine_create_delay) + "_spine_spacing_" + str(spine_spacing)
       chemTimes = pd.read_csv(tag_string + "chemTimes.csv")
       time_index = np.where(chemTimes["time"] > time_plot)[0][0]
       print("Spatial conc for H plotted at: ", time_index, time_plot)
       filename = tag_string + filename + ".xml"
       tree1 = ET.parse(filename)
       tree = [tree1]
       sum_an,max_an_y,an_y = RX.plotXML(filename,tree)
       x_axis = np.arange(0, Length * 1e6, diffL * 1e6)
       num_voxels = int(Length / diffL)
       return np.asarray(x_axis) - 0.5 * Length * 1e6, 1e3 * np.asarray(an_y[time_index]) / (v_cyt * Na / num_voxels)

def extract_shapes_panelH(cytConc, N, spine_create_delay, spine_spacing, time_plot):
       tag_string = "CytConc_" + str(round(cytConc * 1e-3, 5)) + "_ns_" + str(N) + "_spine_create_delay_" + str(spine_create_delay) + "_spine_spacing_" + str(spine_spacing)
       sstart = pd.read_csv("./" + tag_string + "sstart.csv")
       shapeTimes = pd.read_csv(tag_string + "shapeTimes.csv")
       time_index = np.where(shapeTimes["0"] > time_plot)[0][0]
       saddle_coord = sstart.iloc[time_index]["0"]
       hmean = pd.read_csv(tag_string + "hmean.csv")
       theta = pd.read_csv(tag_string + "theta.csv")
       rp = pd.read_csv(tag_string + "rp.csv")
       rm_v = 1 / hmean.iloc[time_index]["0"]
       theta_v = theta.iloc[time_index]["0"]
       rp_v = rp.iloc[time_index]["0"]
       half_size = (rm_v + rp_v) * np.sin(theta_v) * 1e6
       return half_size
    

@cached
def extract_conc_profile(cytConc, N, spine_create_delay, spine_spacing, filename, center, width, zoom_time):
       tag_string = "CytConc_" + str(round(cytConc * 1e-3, 5)) + "_ns_" + str(N) + "_spine_create_delay_" + str(spine_create_delay) + "_spine_spacing_" + str(spine_spacing)
       print("TAG: ", tag_string)
       filename = tag_string + filename + ".xml"
       cytosol = tag_string + "cytosol.xml"
       chemTimes = pd.read_csv(tag_string + "chemTimes.csv")["time"]
       tree1 = ET.parse(filename)
       tree = [tree1]
       tree2 = ET.parse(cytosol)
       tree_c = [tree2]
       time_heat = []
       x_heat = []
       value_heat = []
       x_axis = np.arange(0, Length * 1e6, diffL * 1e6)
       center_voxel = (center) / (diffL * 1e6)
       width_voxel = (width) / (diffL * 1e6)
       sum_an,max_an_y,an_y = RX.plotXML(filename,tree)
       sum_Can,max_Can_y,Can_y = RX.plotXML(cytosol,tree_c)
       df = pd.DataFrame()
       lowerTime = chemTimes[chemTimes > zoom_time[0]]
       UpperTime = chemTimes[chemTimes < zoom_time[1]]
       lowerTime_index = list(lowerTime.index)[0]
       upperTime_index = list(UpperTime.index)[-1]
       print("INDICES: ", lowerTime_index)
       print("INDICES: ", upperTime_index)
       conc1 = []
       conc2 = []
       cytConc1 = []
       cytConc2 = []
       last_time = 0
       shape_count = 0
       recorded_chemTimes = chemTimes[lowerTime_index: upperTime_index]
       for t in range(lowerTime_index, upperTime_index):
           spine1_voxels = []
           spine2_voxels = []
           sum_mem1 = 0
           sum_mem2 = 0
           sum_cyt1 = 0
           sum_cyt2 = 0
           for voxels in range(int(center_voxel - width_voxel), int(center_voxel)):
               if an_y[t][voxels] > membrane_detect:
                 sum_mem1 = sum_mem1 + an_y[t][voxels]
                 sum_cyt1 = sum_cyt1 + Can_y[t][voxels]
                 spine1_voxels.append(voxels)
           if len(spine1_voxels) > 0:
                temp_conc = (sum_cyt1 + sum_mem1) / (Na * v_voxel * len(spine1_voxels))
                temp_cytConc = (sum_cyt1) / (Na * v_voxel * len(spine1_voxels))
                cytConc1.append(temp_cytConc)
                if temp_conc > threshold_val:
                    conc1.append(temp_conc)      
                else:
                    conc1.append(np.nan)
           else:
                conc1.append(np.nan)
                cytConc1.append(np.nan)
           for voxels in range(int(center_voxel), int(center_voxel + width_voxel)):
               if an_y[t][voxels] > membrane_detect:
                  sum_mem2 = sum_mem2 + an_y[t][voxels]
                  sum_cyt2 = sum_cyt2 + Can_y[t][voxels]
                  spine2_voxels.append(voxels)
           if len(spine2_voxels) > 0:      
                temp_conc = (sum_cyt2 + sum_mem2) / (Na * v_voxel * len(spine2_voxels))
                temp_cytConc = (sum_cyt2) / (Na * v_voxel * len(spine2_voxels))
                cytConc2.append(temp_cytConc)
                if temp_conc > threshold_val:
                   conc2.append(temp_conc)      
                else:   
                   conc2.append(np.nan) 
           else:
                conc2.append(np.nan)
                cytConc2.append(np.nan)
           for x in range(int(center_voxel - width_voxel), int(center_voxel + width_voxel)):
               time_heat.append(round(chemTimes[t], 2))
               x_heat.append(round(x_axis[x], 2))
               if an_y[t][x] > membrane_detect:
                   #value_heat.append(1e3 * an_y[t][x] / (v_voxel * Na))
                   if x < center_voxel:
                       if sum_mem1 > 0:
                           value_heat.append(sum_mem1 / len(spine1_voxels))
                   else:
                       if sum_mem2 > 0:
                           value_heat.append(sum_mem2 / len(spine2_voxels))
               else:
                   value_heat.append(np.nan)
                   
       df["x"] = x_heat
       df["time"] = time_heat
       df["value"] = value_heat
       print(df)
       print(center_voxel)
       print(width_voxel)
       return df, recorded_chemTimes, conc1, conc2, cytConc1, cytConc2


def extract_shapes(cytConc, N, spine_create_delay, spine_spacing):
        tag_string = "CytConc_" + str(cytConc * 1e-3) + "_ns_" + str(N) + "_spine_create_delay_" + str(spine_create_delay) + "_spine_spacing_" + str(spine_spacing)
        phi = pd.read_csv("./" + tag_string + "phi.csv")
        hmean = pd.read_csv("./" + tag_string + "hmean.csv")
        theta = pd.read_csv("./" + tag_string + "theta.csv")
        saddle_start = pd.read_csv(tag_string + "sstart.csv")
        cConc = pd.read_csv(tag_string + "cConc.csv")
        rp = pd.read_csv(tag_string + "rp.csv")
        shapeTimes = pd.read_csv(tag_string + "shapeTimes.csv")
        x_save = []
        y_save = []
        times = []
        for i in range(len(phi)):
           saddle_start_list = remove_nan(saddle_start.iloc[i][1:])
           theta_list = remove_nan(theta.iloc[i][1:]) 
           Hmean_list = remove_nan(hmean.iloc[i][1:])
           Rp_list = remove_nan(rp.iloc[i][1:])
           x, y = dendShape.get_shape(saddle_start_list, theta_list, Hmean_list, Rp_list)
           non_zero = np.where(y > 1e-2)
           x_save.append(x[non_zero])
           y_save.append(y[non_zero])
           times.append(shapeTimes.iloc[i]["0"])
        return x_save, y_save, times


def heatmap(list1, list2, list1vr, list2vr, constvr, constvr_names, directory):
    df = pd.DataFrame()
    output_list = []
    vr1 = []
    vr2 = []
    num_list = []
    phitot_list = []
    energy_list = []
    ag_energy_list = []
    mismatch_energy_list = []
    entropy_energy_list = []
    for cvr in range(len(constvr_names)):
        globals()[constvr_names[cvr]] = constvr[cvr]
    for cvr in range(len(constvr_names)):
        print(constvr_names[cvr], globals()[constvr_names[cvr]])
    for l1 in range(len(list1)):    
        for l2 in range(len(list2)):    
             globals()[list1vr] = list1[l1]
             globals()[list2vr] = list2[l2]
             print(list1vr)
             print(list2vr)
             print(globals()[list1vr])
             print(globals()[list2vr])
             tag_string = "CytConc_" + str(round(Conc * 1e-3, 5)) + "_ns_" + str(N) + "_spine_create_delay_" + str(spine_create_delay) + "_spine_spacing_" + str(spine_spacing)

             vr1.append(globals()[list1vr])
             vr2.append(globals()[list2vr])
             print(tag_string) 
             df_shapeTime = pd.read_csv("./" + directory + tag_string + "shapeTimes.csv")
             try:
                 #plot_index = df_shapeTime[abs(df_shapeTime["0"] - time_of_plot) < 1].index[0]
                 #plot_index = -1
                 duration = df_shapeTime.iloc[-1][1]
                 
                 if duration < 180.0: #This is for simulations that ran 3 minutes
                    plot_index = -1  #For failed spines use the last known time
                 else:
                    plot_index = -int(60/0.2) #Else use 2 minute time
                 
             except:
                 print("Spine didn't form")
             phi = pd.read_csv("./" + directory + tag_string + "phi.csv")
             hmean = pd.read_csv("./" + directory + tag_string + "hmean.csv")
             theta = pd.read_csv("./" + directory + tag_string + "theta.csv")
             saddle_start = pd.read_csv("./" + directory + tag_string + "sstart.csv")
             cConc = pd.read_csv("./" + directory + tag_string + "cConc.csv")
             try:
               rp = pd.read_csv("./" + directory + tag_string + "rp.csv")
               last_phi = remove_nan(phi.iloc[plot_index][1:])
               last_hmean = remove_nan(hmean.iloc[plot_index][1:])
               last_rd = 1 / np.asarray(last_hmean)
               last_rp = remove_nan(rp.iloc[plot_index][1:])
               last_theta = remove_nan(theta.iloc[plot_index][1:])
               last_saddle_start = remove_nan(saddle_start.iloc[plot_index][1:])
               last_conc = remove_nan(cConc.iloc[plot_index][1:])
               spine_number = len(last_phi)
               num_list.append(spine_number)
               area = 2 * np.pi * last_rd**2 * (1 - np.cos(last_theta))
               print(area)
               phitot = np.asarray(last_phi) * phisat * np.asarray(area)
               phitot_list.append(sum(phitot))
               sum_N_energy = 0
               sum_ag_energy = 0
               sum_mismatch_energy = 0
               sum_entropy_energy = 0
               print("Num spines: ", spine_number)
               for n in range(spine_number):
                   sum_N_energy = sum_N_energy + EP.total_energy([ last_rd[n] * 1e6 * last_theta[n], last_theta[n], last_rp[n] * 1e6 ], phitot[n], last_conc[n], k_agg, -4.5)
                   sum_ag_energy = sum_ag_energy + EP.aggregation_energy(last_phi[n], phitot[n], area[n], k_agg) / EP.KBT
                   sum_mismatch_energy = sum_mismatch_energy + EP.mismatch(last_rd[n], last_phi[n], phitot[n], area[n]) / EP.KBT 
                   sum_entropy_energy = sum_entropy_energy + EP.entropy(last_phi[n], phitot[n], area[n], EP.khat) / EP.KBT

               energy_list.append(sum_N_energy)    
               ag_energy_list.append(sum_ag_energy)    
               mismatch_energy_list.append(sum_mismatch_energy)
               entropy_energy_list.append(sum_entropy_energy)
               
             except:  
               raise  
               print("No spines")
               energy_list.append(np.nan)
               print(plot_index)
               num_list.append(0)
               phitot_list.append(np.nan)
    df[list1vr] = vr1     
    df[list2vr] = vr2
    df["spines"] = num_list
    df["phitot"] = phitot_list
    df["Energy"] = energy_list
    df["Agg. Energy"] = ag_energy_list
    df["Entropy"] = entropy_energy_list
    df["Mismatch Energy"] = mismatch_energy_list
    df.to_csv("./data.csv")
    return df

figH = plt.figure(figsize = (18, 24))
ax1H = plt.subplot2grid((3, 3), (0, 0), colspan = 1) 
ax11H = plt.subplot2grid((3, 3), (0, 1), colspan = 1) 
ax12H = plt.subplot2grid((3, 3), (0, 2), colspan = 1) 
ax21H = plt.subplot2grid((3, 3), (1, 0), rowspan = 1) 
ax22H = plt.subplot2grid((3, 3), (1, 1), rowspan = 1) 
ax23H = plt.subplot2grid((3, 3), (1, 2), rowspan = 1) 
ax31H = plt.subplot2grid((3, 3), (2, 0), rowspan = 1) 
ax32H = plt.subplot2grid((3, 3), (2, 1), rowspan = 1) 
ax33H = plt.subplot2grid((3, 3), (2, 2), rowspan = 1) 
#ax41H = plt.subplot2grid((4, 3), (3, 0), rowspan = 2) 
#ax42H = plt.subplot2grid((4, 3), (3, 1), rowspan = 1) 
#ax43H = plt.subplot2grid((4, 3), (3, 2), rowspan = 1) 

ax1H.text(-0.2, 1.1, 'A', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax1H.transAxes)

ax11H.text(-0.2, 1.1, 'B', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax11H.transAxes)

ax12H.text(-0.2, 1.1, 'C', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax12H.transAxes)

ax21H.text(-0.2, 1.1, 'D', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax21H.transAxes)

ax22H.text(-0.2, 1.1, 'E', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax22H.transAxes)

ax23H.text(-0.25, 1.1, 'F', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax23H.transAxes)

ax31H.text(-0.2, 1.1, 'G', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax31H.transAxes)

ax32H.text(-0.2, 1.1, 'H', weight = "bold",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax32H.transAxes)

ax33H.text(-0.2, 1.1, 'I',
        horizontalalignment='left', weight = "bold",
        verticalalignment='bottom',
        transform=ax33H.transAxes)


ax11H.set_xticks(cyt_conc_list)  
#def extract_conc_profile(cytConc, N, spine_create_delay, spine_spacing, filename):
def plot_conc_heatmap(conc, N, spine_create_delay, spine_spacing, molecule, axis, center, width, zoom_time, ticklabels, bar_vis, to_plot, cbar_flag):
    print("Plotting heatmap at: spacing " + str(spine_spacing) + " and conc: " + str(conc))
    df_conc, chemTimes, conc1, conc2, cytConc1, cytConc2 = extract_conc_profile(conc, N, spine_create_delay, spine_spacing, molecule, center, width, zoom_time)       
    print("Lengths")
    print(len(df_conc["time"]))
    print(len(df_conc["x"]))
    print(len(df_conc["value"]))
    print(df_conc["x"])
    res = df_conc.pivot(index = "time", columns = "x", values = "value")
    print(res)
    if to_plot:
       #if cbar_flag == False:
       print("CBAR FLAG: ", cbar_flag)
       axis = sns.heatmap(res, ax = axis, cmap = 'cividis', cbar = cbar_flag, vmin = 0, vmax = 100, cbar_kws = {"label" : "#Membrane molecules"})
       #axis = sns.heatmap(res, ax = axis, cmap = 'cividis', cbar = bar_vis)
       if ticklabels:
          axis.set_xticks([0.5 * width * 1e-6 / diffL, int((width) * 1e-6 / diffL), (2 * width - 0.5 * width) * 1e-6 / diffL])
          axis.set_yticks([0, 0.5 * len(chemTimes), len(chemTimes)])
          axis.set_yticklabels([0, math.ceil(0.5 * max(df_conc["time"])), math.ceil(max(df_conc["time"]))])
          axis.set_xticklabels([center - 0.5 * width, center, center + 0.5 * width])
          axis.invert_yaxis()
          #axis.set_title(str(molecule) + " conc.)")
          axis.set_ylabel("t $(s)$")
          axis.set_xlabel("x ($\mu m$)")
       else:  
          axis.set_xticks([])  
          axis.set_yticks([])
          axis.set_ylabel("")
          axis.set_xlabel("")
    return chemTimes, conc1, conc2, cytConc1, cytConc2, df_conc   

def plot_shapes(conc, N, spine_create_delay, spine_spacing, axis):
   x_save, y_save, time = extract_shapes(conc, N, spine_create_delay, spine_spacing)
   maxH = max(y_save[-1])
   for i in range(len(x_save)):
      if len(y_save[i]) > 0:
         alpha = max(y_save[i]) / (maxH + 0.5)
         axis.plot(x_save[i], y_save[i], alpha = alpha, color = 'r')
   axis.set_xlabel("x")
   axis.set_ylabel("Height $\mu m$") 





def energy_compare_N():
   energy_compare_conc_list = [0.1, 0.15, 0.2, 0.3, 0.4]
   #def extract_data(mu0, k_agg1, scale_length, conc):
   N4eccl_energy_list = []
   N2eccl_energy_list = []
   N1eccl_energy_list = []
   select_eccl_shape = 0.2
   ax11H.set_ylim([0, 7])
   ax11H.set_xlim([4, 7])
   ax11H.set_xticks([])
   ax11H.set_yticks([])
   dend_plot_height = 0.6
   shape_lists_x = []
   shape_lists_y = []
   for eccl in energy_compare_conc_list:
       N4E, HRM, HTHETA, HRP, LRM, LTHETA, LRP = NCE.extract_data(-4.5, k_agg, 4, eccl)
       if eccl == select_eccl_shape:
         x, y, dms, dme = dendShape.dendShape( 0, HTHETA, HRM, HRP )
         axin11H_1 = ax11H.inset_axes([4, 4.7, 3.0, 4.0], transform = ax11H.transData) 
         axin11H_1.spines[['right', 'top', 'bottom', 'left']].set_visible(False)
         #axin11H_1.add_patch( Rectangle( (0, 0), 10, dend_plot_height, fc = 'none', ec = 'grey') )
         plot_offset = 4.0
         shape_lists_x.append(x)
         shape_lists_y.append(y)
         for nplot in range(4):
            axin11H_1.plot(plot_offset + np.asarray(x) * 1e6, np.asarray(y) * 1e6 + dend_plot_height, "b", label = str(4), color = "b")
            plot_offset = plot_offset + 0.4
         #x, y, dms, dme = dendShape.dendShape( 0, LTHETA, LRM, LRP )
         axin11H_1.set_ylim([0, dend_plot_height + 0.25])
         axin11H_1.set_xlim([4, 5.5])
         axin11H_1.set_xticks([])
         axin11H_1.set_yticks([])
         axin11H_1.set_aspect(1)
         #axin11H_1.plot([0, 10], [0] * 2, 'k', linestyle = "-.", linewidth = 6) 
         #ax22H.plot(np.asarray(x) * 1e6, np.asarray(y) * 1e6, "k")
       N4eccl_energy_list.append( N4E )
       print("Energy of 4 spines: ", N4eccl_energy_list)
       N2E, HRM, HTHETA, HRP, LRM, LTHETA, LRP = NCE.extract_data(-4.5, k_agg, 2, eccl)
       if eccl == select_eccl_shape:
         x, y, dms, dme = dendShape.dendShape( 0, HTHETA, HRM, HRP )
         axin11H_2 = ax11H.inset_axes([4, 2.1, 3.0, 4.0], transform = ax11H.transData) 
         axin11H_2.spines[['right', 'top', 'bottom', 'left']].set_visible(False)
         #axin11H_2.add_patch( Rectangle( (0, 0), 10, dend_plot_height, fc = 'none', ec = 'grey') )
         plot_offset = 4
         shape_lists_x.append(x)
         shape_lists_y.append(y)
         for nplot in range(2):
            axin11H_2.plot(plot_offset + np.asarray(x) * 1e6, np.asarray(y) * 1e6 + dend_plot_height, "b", label = str(4), color = "orange")
            plot_offset = plot_offset + 0.6
         #x, y, dms, dme = dendShape.dendShape( 0, LTHETA, LRM, LRP )
         axin11H_2.set_ylim([0, dend_plot_height + 0.25])
         axin11H_2.set_xlim([4, 5.2])
         axin11H_2.set_xticks([])
         axin11H_2.set_yticks([])
         axin11H_2.set_aspect(1)
         #axin11H_2.plot([0, 10], [0] * 2, 'k', linestyle = "-.", linewidth = 6) 
         #ax22H.plot(np.asarray(x) * 1e6, np.asarray(y) * 1e6, "b")
       N2eccl_energy_list.append( N2E )
       print("Energy of 2 spines: ", N2eccl_energy_list)
       N1E, HRM, HTHETA, HRP, LRM, LTHETA, LRP = NCE.extract_data(-4.5, k_agg, 1, eccl)
       if eccl == select_eccl_shape:
         x, y, dms, dme = dendShape.dendShape( 0, HTHETA, HRM, HRP )
         axin11H_3 = ax11H.inset_axes([4, 0.0, 3.0, 4.0], transform = ax11H.transData) 
         axin11H_3.spines[['right', 'top', 'bottom', 'left']].set_visible(False)
         #axin11H_3.add_patch( Rectangle( (0, 0), 2, dend_plot_height, fc = 'none', ec = 'grey') )
         axin11H_3.plot([4, 4], [0, 0.5])
         plot_offset = 4
         shape_lists_x.append(x)
         shape_lists_y.append(y)
         for nplot in range(1):
            axin11H_3.plot(plot_offset + np.asarray(x) * 1e6, np.asarray(y) * 1e6 + dend_plot_height, "b", label = str(4), color = "g")
            plot_offset = plot_offset + 0.7
         #ax21H.plot(np.asarray(x) * 1e6, np.asarray(y) * 1e6, "r", label = str(1))

         axin11H_3.set_ylim([0, dend_plot_height + 0.25])
         axin11H_3.set_xlim([4, 5.0])
         axin11H_3.set_xticks([])
         axin11H_3.set_yticks([])
         x_array = np.asarray([0, 0.2e-6]) * 1e6 + 4.8
         #print("Xarray: ", x_array)
         #print("max y:", max(y)*1e6)
         #axin11H_3.plot(x_array, [y[0] * 1e6 + 0.6] * 2, 'k')  
         axin11H_3.plot(x_array, [0] * 2, 'k')  
         axin11H_3.plot([x_array[0]] * 2, [0.0, 0.2], 'k')  
         axin11H_3.text(x_array[-1], 0, "0.2 $\mu m$")
         axin11H_3.text(x_array[0], 0.2, "0.2 $\mu m$")
         axin11H_3.set_aspect(1)
         #axin11H_3.plot([0, 10], [0] * 2, 'k', linestyle = "-.", linewidth = 6) 
         #x, y, dms, dme = dendShape.dendShape( 0, LTHETA, LRM, LRP )
         #ax22H.plot(np.asarray(x) * 1e6, np.asarray(y) * 1e6, "r")
       N1eccl_energy_list.append( N1E )
       print("Energy of 2 spines: ", N1eccl_energy_list)
   num_clusters = [4, 2, 1]    
   for sl in range(len(shape_lists_x)):
       shape_y = np.asarray(shape_lists_y[sl])
       index_max_shape = np.where(shape_y == max(shape_y))[0][0]
       #rescaling x to center
       shape_x = np.asarray(shape_lists_x[sl])
       shape_x = shape_x - shape_x[index_max_shape]
       #ax12H.plot(np.asarray(shape_lists_x[sl]) * 1e6, np.asarray(shape_lists_y[sl]) * 1e6, label = "N: " + str(num_clusters[0]))
       ax12H.plot(shape_x * 1e6, shape_y * 1e6, label = "N: " + str(num_clusters[0]))
       num_clusters.pop(0)
   ax12H.spines[['right', 'top']].set_visible(False)
   ax12H.set_ylabel("height $\mu m$")
   ax12H.set_xlabel("x $\mu m$")
   ax12H.legend(frameon = False, loc = "upper right")
       
   #ax21H.set_ylim([0, 0.1])
   #ax22H.set_ylim([0, 0.1])
   #ax21H.set_xlabel("$\mu m$")
   #ax21H.set_ylabel("$\mu m$")
   ax11H.spines[['right', 'top', 'bottom', 'left']].set_visible(False)
   #ax22H.spines[['right', 'top', 'bottom', 'left']].set_visible(False)
   #ax22H.set_xlabel("$\mu m$")
   #ax12H.set_title("Sim. Energy deviation %")
   #ax12H.set_xlabel("Conc $\mu M$")
   #ax12H.spines[['right', 'top']].set_visible(False)
   
   ax12H.legend(frameon = False)
   

df = heatmap([0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0], [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7], "spine_spacing", "Conc", [4, 2.0], ["N", "spine_create_delay"], "../3_minutes/")
#df = heatmap([0.2, 0.3, 0.4, 0.5, 0.75, 0.8, 0.9, 1.0, 1.1], [0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8], "spine_spacing", "Conc", [4, 0.2], ["N", "spine_create_delay"], "../1_minute/")
#df = heatmap([0.2, 0.3, 0.4, 0.5, 0.75, 1.0, 1.25], [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7], "spine_spacing", "Conc", [4, 2.0], ["N", "spine_create_delay"], "./")
res = df.pivot(index = "spine_spacing", columns = "Conc", values = "spines")
print("N4: ", res)
myColors = ["#000000", "#E69F00", "#56B4E9", "#009E73", "#CC79A7"]
#myColors = ["#808000", "#00FF00","#0000ff", "#FFFF00"]
#myColors = ["#808000", "#00FF00","#0000ff"]
#cmap = LinearSegmentedColormap.from_list('Custom', myColors, len(myColors))
cmap = mcolors.ListedColormap(myColors)
#ax1H = sns.heatmap(res, ax = ax1H, cmap = cmap, cbar_kws={'ticks': [0, 1, 2, 4]})
bounds = [0, 1, 2, 3, 4, 5]  # 5 colors → 6 boundaries
norm = mcolors.BoundaryNorm(bounds, cmap.N)

ax1H = sns.heatmap(res, annot = False, ax = ax1H, cmap = cmap, norm = norm)
colorbar = ax1H.collections[0].colorbar
colorbar.set_ticks([0.5, 1.5, 2.5, 3.5, 4.5])
colorbar.set_ticklabels(["0", "1", "2", "3", "4"]) 
ax1H.set_yticklabels(ax1H.get_yticklabels(), rotation = 0)
ax1H.invert_yaxis()
ax1H.set_title("Final N spines")
ax1H.set_xlabel("IRSp53 ($\mu M$)")
ax1H.set_ylabel("spine spacing $\mu m$")

energy_compare_N()

def axis_mod(axis):
   #axis.spines[['right', 'top', 'left', 'bottom']].set_visible(False)
   axis.spines[['right', 'left', 'top', 'bottom']].set_visible(False)
   axis.set_yticks([])
   axis.set_xticks([])

def non_zero_shape(x, y):
   x_nz = []
   y_nz = []
   for i in range(len(y)):
      if y[i] > 0:
        y_nz.append(y[i])
        x_nz.append(x[i])
   return x_nz, y_nz

def inset_shapes(axis, x0, y0, x1, y1, ref_x, ref_y, color):
   heatmap_inset = axis.inset_axes([ref_x, ref_y, 0.25, 0.25])
   heatmap_inset_twin = heatmap_inset.twinx()
   x0_nz, y0_nz = non_zero_shape(x0, y0)
   heatmap_inset.plot(x0_nz, 10 + np.asarray(y0_nz) * 1e3, color) 
   maxy0 = max(y0) * 1e3
   heatmap_inset.set_yticks([0, np.floor(maxy0)]) 
   heatmap_inset.set_xlim(8.5, 11.5)
   """
   if len(x1) > 0:
      heatmap_inset_twin.plot(x1, np.asarray(y1) * 1e3, color) 
      maxy1 = max(y1) * 1e3
      heatmap_inset_twin.set_yticks([0, maxy1])
   """
   x1_nz, y1_nz = non_zero_shape(x1, y1)
   heatmap_inset.plot(x1_nz, 10 + np.asarray(y1_nz) * 1e3, color) 
   axis_mod(heatmap_inset)
   axis_mod(heatmap_inset_twin)
   return heatmap_inset
   


def ref_line(time_ref, color, x):
      mark_line_offset = 8.6
      heatmap_axis.plot([ (x - mark_line_offset) / (diffL * 1e6), (x + 2.25 - mark_line_offset) / (diffL * 1e6)], [time_ref / 0.05 , time_ref/ 0.05 ], color = color, linestyle = "--")


def contiguous_chunk(df):
    x_1 = []
    x_2 = []
    first_half = df[df["x"] < 10.0]
    second_half = df[df["x"] > 10.0]
    print("FIRST HALF", first_half)
    print("SECOND HALF", second_half)
    for i in range(len(first_half)):
        if np.isnan(first_half.iloc[i]["value"]) == False:
           x_1.append(first_half.iloc[i]["x"])
    for i in range(len(second_half)):
        if np.isnan(second_half.iloc[i]["value"]) == False:
           x_2.append(second_half.iloc[i]["x"])
    return x_1, x_2

def mem_plot(df, time, axis):
      df = df[ df["time"] >= time ]
      time_available = round(df.iloc[0]["time"], 2)
      df = df[df["time"] == time_available]
      xm1, xm2 = contiguous_chunk(df)
      axis.plot([xm1[0], xm1[-1]], [0, 0], "y", linewidth = 10)
      axis.plot([xm2[0], xm2[-1]], [0, 0], "y", linewidth = 10)


spacing_competition = [0.3, 0.4, 0.5, 0.75, 1.0]
conc_list = [0.4, 0.6, 0.8]
conc_competition = 0.4
delay = 25.0
ticklabels = True
select_spacings = [0.3, 0.5, 1.0]
select_axes = [ax21H, ax22H, ax23H]
heatmap_axis = ax21H
colorbar_count = 0
for cc in conc_list:
  comp_sp_list = []
  cyt_init_2 = []
  for sp in spacing_competition:
    plot_heatmap = False
    print("COLORBAR: ", colorbar_count)
    if colorbar_count == 0:
       cbar_flag = True
    else:
       cbar_flag = False
    print("Current conc and sp: ", cc, sp)
    if sp in select_spacings and cc == conc_competition:
       plot_heatmap = True
       heatmap_axis = select_axes[0]
       select_axes.pop(0)
       select_spacings.pop(0)
       heatmap_axis.text(0.1, 0.99, str(cc) + ": $\mu M$," + str(sp) + ": $\mu m$", weight = "normal",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=heatmap_axis.transAxes)
     
       #heatmap_axis.set_title(str(cc) + ": $\mu M$," + str(sp) + ": $\mu m$")
       heatmap_axis.set_ylabel("t $(s)$")
       heatmap_axis.set_xlabel("x $(\mu m)$")
       print("Select axis: ", heatmap_axis)
       colorbar_count = colorbar_count + 1
    comp_sp_list.append(sp)
    if cc == conc_competition and sp == 1.0:
      print("Plotting heatmap for membrane")
      
      x0, y0, time_2_init = get_parameters(cc * 1e-3, sp, 0, delay)
      x1, y1, time_2_init = get_parameters(cc * 1e-3, sp, 1, delay)
      heatmap_inset1 = inset_shapes(heatmap_axis, x0, y0, x1, y1, 1.0, 0.45, "b")
      ref_line(time_2_init, "b", 10.5)
      

      x0, y0 = get_parameters_select_time(cc * 1e-3, sp, time_2_init + 25, 0, delay)
      x1, y1 = get_parameters_select_time(cc * 1e-3, sp, time_2_init + 25, 1, delay)
      heatmap_inset2 = inset_shapes(heatmap_axis, x0, y0, x1, y1, 1.0, 0.85, "m")
      ref_line(time_2_init + 25, "m", 11.0)
      

      chemTimes, conc1, conc2, cytConc1, cytConc2, df_conc = plot_conc_heatmap(cc, 2, delay, sp, "membrane", heatmap_axis, 10, 1.5, [0, 60], ticklabels, True, plot_heatmap, cbar_flag)
      
      mem_plot(df_conc, time_2_init, heatmap_inset1)
      mem_plot(df_conc, time_2_init + 25, heatmap_inset2)

      axis_mod(heatmap_inset1)
      
    elif plot_heatmap:
      # Only heatmaps that are drawn (0.4 uM; spacing 0.3, 0.5) are computed. The other
      # (conc, spacing) combinations were computed but never plotted in the original script.
      chemTimes, conc1, conc2, cytConc1, cytConc2, df_conc = plot_conc_heatmap(cc, 2, delay, sp, "membrane", heatmap_axis, 10, 1.5, [0, 60], ticklabels, True, plot_heatmap, cbar_flag)
    print(cc, sp)
  """
    cyt_init_2.append(conc2[nonZ[0]] * 1e3)
  
  if ax32H_plot_count == 0:
     ax32H.plot(comp_sp_list, np.asarray(cyt_init_2), label = "Total Conc. \n" + str(cc) + "$\mu M$")
  else:
     ax32H.plot(comp_sp_list, np.asarray(cyt_init_2), label = str(cc) + "$\mu M$")
  """

ax32H_conc_list = [0.4, 0.6, 0.8]
ax32H_plot_count = 0
time_plot = 50.0
color_list = ["b", "r", "k"]
half_sizes = []
color_count = 0
for c in ax32H_conc_list:  
   x_panelH, cyt_profile_panelH = extract_line_conc(c, 1, 0.0, 0.5, "cytosol", time_plot)
   if ax32H_plot_count == 0:
      ax32H.plot(x_panelH, cyt_profile_panelH, color = color_list[color_count], label = "Total Conc. \n" + str(c) + " $\mu M$")
   else:
      ax32H.plot(x_panelH, cyt_profile_panelH, color = color_list[color_count], label = str(c) + " $\mu M$")
   ax32H_plot_count += 1
   half_size = extract_shapes_panelH(c, 1, 0.0, 0.5, time_plot)
   half_sizes.append(half_size)
   color_count += 1
   print("Half size: ", half_size)
Rectangle1 = Rectangle((0, 0.2),half_sizes[0], 0.025, fc = color_list[0], ec = None,lw = 0.0, hatch = '///')
Rectangle2 = Rectangle((0, 0.25),half_sizes[1], 0.025, fc = color_list[1], ec = None,lw = 0.0, hatch = '///')
Rectangle3 = Rectangle((0, 0.3),half_sizes[2], 0.025, fc = color_list[2], ec = None,lw = 0.0, hatch = '///')
#Rectangle4 = Rectangle((0, 0.8),half_sizes[3], 0.4, fc = None, ec = color_list[3],lw = 0.1, hatch = '///')
#ax32H.add_patch(Rectangle1)
#ax32H.add_patch(Rectangle2)
#ax32H.add_patch(Rectangle3)
ax32H.set_ylabel("IRSp53 conc \n $\mu M$")
ax32H.set_xlabel("Distance ($\mu m$) \n from the spine")
ax32H.set_xlim(0, 10)
ax32H.set_ylim(0, 0.5)
ax32H.set_yticks([0, 0.2, 0.4])
ax22H.set_ylabel("")
ax22H.set_yticks([])
ax23H.set_ylabel("")
ax23H.set_yticks([])
ax32H.legend(frameon = False)
#ax32H.legend(loc = "upper right")
ax32H.spines[['right', 'top']].set_visible(False)
cc = 0.8
sp = 0.5
delay = 5.0
heatmap_axis = ax31H
plot_heatmap = True


x0, y0, time_2_merge = get_parameters_merge(cc * 1e-3, sp, 0, delay)
x1, y1, time_2_merge = get_parameters_merge(cc * 1e-3, sp, 1, delay)
heatmap_inset1 = inset_shapes(heatmap_axis, x0, y0, x1, y1, 1.0, 0.8, "b")
ref_line(time_2_merge, "b", 10.5)

x0, y0 = get_parameters_select_time(cc * 1e-3, sp, time_2_merge + 5, 0, delay)
#x1, y1 = get_parameters_select_time(cc * 1e-3, sp, time_2_merge + 10, 1)
heatmap_inset2 = inset_shapes(heatmap_axis, x0, y0, [], [], 0.8, 0.9, "m")
ref_line(time_2_merge + 5.0, "m", 10.6)


chemTimes, conc1, conc2, cytConc1, cytConc2, df_conc = plot_conc_heatmap(cc, 2, delay, sp, "membrane", heatmap_axis, 10, 1.5, [0, 60], ticklabels, False, plot_heatmap, cbar_flag)

mem_plot(df_conc, time_2_merge, heatmap_inset1)
mem_plot(df_conc, time_2_merge + 5, heatmap_inset2)

ax31H.text(0.0, 0.99, str(cc) + ": $\mu M$," + str(sp) + ": $\mu m$, \n delay = " + str(delay) + " s", weight = "normal",
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax31H.transAxes)
"""
#heatmap_axis.set_title(str(cc) + ": $\mu M$," + str(sp) + ": $\mu m$")
heatmap_axis.set_ylabel("t $(s)$")
heatmap_axis.set_xlabel("x $(\mu m)$")
print("CytInit: ", cyt_init_2)
"""

def plot_exp_data():
   exp_data = pd.read_csv("./dist_data_LTP.csv")
   ax_histx = ax32H.inset_axes([0, 1.05, 1, 0.25], sharex=ax32H)
   ax_histy = ax32H.inset_axes([1.05, 0, 0.25, 1], sharey=ax32H)
   scatter_hist(exp_data["ISD"], exp_data["SD"], ax32H, ax_histx, ax_histy)
   ax32H.set_ylim([0, 2])
   ax32H.set_xlim([0, 2])
   ax32H.set_xlabel("ISD")
   ax32H.set_ylabel("SD")
   ax32H.set_xticks([0, 0.5, 1.0, 1.5])
   ax32H.set_yticks([0, 0.5, 1.0, 1.5])


def plot_axis(x_length, y_length):
    axis = ax2.inset_axes([-0.15, 0, 0.15, 0.15])
    axis.plot([0, x_length], [0, 0 * 1e-3], 'k')
    axis.plot([0, 0], [0, y_length], 'k')
    axis.spines[['right', 'top', 'bottom', 'left']].set_visible(False)
    axis.set_xticks([])
    axis.set_yticks([])
    axis.set_xlim([0, 20])
    axis.set_ylim([0, 55])
    #axis.set_xlabel(str(x_length) + "$\mu m$")
    axis.set_ylabel(str(y_length) + "nm")

def list_not_list(list1, list2): 
    print(list1)
    print(list2)
    for l1 in list1:
        if l1 not in list2:
           deleted_one = l1
           print("Deleted: ", deleted_one)
           break
    return deleted_one   

def deletion_times(tag_string):
    phi = pd.read_csv("./" + tag_string + "phi.csv")
    shapeTimes = pd.read_csv("./" + tag_string + "shapeTimes.csv")
    locations = pd.read_csv("./" + tag_string + "locations.csv")
    ordered_locations = np.asarray(locations.iloc[0][1:]) * 1e6
    ordered_location_indices = list(np.arange(0, num_spines, 1))
    max_spines = num_spines
    spines_present = []
    deletion_data = []
    for n in range(len(phi)):
        len_phi = len(remove_nan(phi.iloc[n][1:]))
        if len_phi < max_spines:
            new_locations = np.asarray(locations.iloc[n][1:]) * 1e6
            new_locations_indices = []
            for nl in new_locations:
                ordered_count = 0
                for ol in ordered_locations:
                    if nl == ol:
                        new_locations_indices.append(ordered_count)
                    ordered_count = ordered_count + 1    
            max_spines = len_phi
            try:
                deleted_one = list_not_list(temp, new_locations_indices)
                print("Deleted: ", deleted_one)
                deletion_data.append([deleted_one, shapeTimes.iloc[n]["0"]])
            except:
                print("Nothing")
            temp = new_locations_indices
            spines_present.append(new_locations_indices)
    return deletion_data
ax21H.spines[['left', 'bottom']].set_visible(True)
ax22H.spines[['left', 'bottom']].set_visible(True)
ax23H.spines[['left', 'bottom']].set_visible(True)
ax31H.spines[['left', 'bottom']].set_visible(True)
plt.subplots_adjust(hspace = 0.5, wspace = 0.5)



df_spacing = min_space(ax33H)

#% start: automatic generated code from pylustrator
#% end: automatic generated code from pylustrator
plt.subplots_adjust(left=0.1, bottom=None, right=0.95, top=None, wspace=0.8, hspace=0.8)
#% start: automatic generated code from pylustrator
plt.figure(1).ax_dict = {ax.get_label(): ax for ax in plt.figure(1).axes}
import matplotlib as mpl
getattr(plt.figure(1), '_pylustrator_init', lambda: ...)()
plt.figure(1).axes[2].legend(loc=(0.5186, 0.9401), frameon=False)
plt.figure(1).axes[6].texts[1].set(position=(-0., 1.1))
plt.figure(1).axes[7].legend(loc=(0.4133, -0.009383), frameon=False)
#% end: automatic generated code from pylustrator
plt.figure(1).savefig("Fig3.png", dpi = 100)  # saved copy of the figure
plt.show()
