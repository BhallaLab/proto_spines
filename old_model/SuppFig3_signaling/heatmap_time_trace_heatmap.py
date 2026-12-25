import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import readXML as RX
import xml.etree.ElementTree as ET
import seaborn as sns
import energy_process as EP
from mpl_toolkits.mplot3d import Axes3D
from matplotlib.ticker import FormatStrFormatter
import os, gzip, pickle, hashlib

# ---------------------------------------------------------------------------
# Cache for the raw MOOSE XML output (~1.0 GB for the 79 files this figure
# reads; not in the repository). load_xml() returns the same sum_an / an_y as
# readXML.plotXML, but an_y only holds the time rows the plot uses (the other
# entries are None), and for calcium only the voxel columns it uses (others NaN).
# The first run on the raw data stores this in ./xml_cache/*.pkl.gz; later runs
# (and the repository copy) read only the cache. Delete xml_cache/ to rebuild it
# after regenerating the simulations.
# ---------------------------------------------------------------------------
CACHE_DIR = "xml_cache"
def load_xml(directory, filename, rows = None, cols = None):
    key = filename
    if rows is not None:
        key += "_" + hashlib.md5(repr((list(rows), cols)).encode()).hexdigest()[:10]
    path = os.path.join(CACHE_DIR, key + ".pkl.gz")
    if os.path.exists(path):
        with gzip.open(path, "rb") as f:
            sum_an, stored = pickle.load(f)
    else:
        sum_an, max_an_y, an_y = RX.plotXML(filename, [ET.parse(directory + filename)])
        stored = {}
        for r in (rows or []):
            row = np.asarray(an_y[r])
            if cols is not None:
                masked = np.full(len(row), np.nan)
                masked[cols] = row[cols]
                row = masked
            stored[r] = row
        os.makedirs(CACHE_DIR, exist_ok = True)
        with gzip.open(path, "wb") as f:
            pickle.dump((sum_an, stored), f, protocol = 4)
    an_y = [None] * len(sum_an)
    for r, row in stored.items():
        an_y[r] = row
    return sum_an, None, an_y
sns.set_context("poster")
#import pylustrator
#pylustrator.start()

def get_yticks(res, targets):
    yticks = []
    for target in targets:
       pos = res.index.get_indexer([target], method = "nearest")[0]
       yticks.append(pos)
    return yticks, list(targets)


KBT = EP.KBT
Na = EP.Na
RT = EP.RT
RT_kcal_mol = EP.RT_kcal_mol #kcal/mol
k = EP.k
khat = EP.khat
kentropy = KBT
Cp = EP.Cp
phisat = EP.phisat
phi_entire_list = []
k_agg_list = []
global state_list, energy_list, dE_list, phi_list, diff_phitot_list, phitot_list
state_list = []
sum_list = []
energy_list = []
dE_list = []
phi_list = []
diff_phitot_list = []
phitot_list = []
Ca_list = []
actCaMKII_list = []
Tiam_list = []
Rac_list = []
cytosol_list = []
mu0_exp = -4.5
scalF = 1.0
Kb = 40.0
dt = 0.24
cyt_diffConst = 0.5e-12
Length = 10e-6
diffL = 20e-9
Rc = 0.5e-6
Na = 6.023e23
V_cyt = np.pi * Rc**2 * Length 
V_voxel = np.pi * 0.5 * (1e-6)**2 * diffL   
shape_dt = 0.2
CaTau = 0.08
stimTypes = ["s", "b"]
num_bursts = {"s":60, "b":6}
#freq_list = [0.5, 1.0, 2.0]
freq_list = [1.0]
ypos_list = [0.1e-6, 0.25e-6, 0.5e-6, 0.75e-6, 1.5e-6, 2.0e-6, 3.0e-6, 4.0e-6, 5.0e-6, 6.0e-6, 7.0e-6]
source = 8000.0
num_spines = 1
y_pos = 0.25e-6
spacing = 0.75e-6

figH = plt.figure(figsize = (18, 12))
ax11H = plt.subplot2grid((8, 3), (0, 0), colspan = 1)
ax12H = plt.subplot2grid((8, 3), (0, 1), colspan = 1)
ax13H = plt.subplot2grid((8, 3), (0, 2), colspan = 1)
ax21H = plt.subplot2grid((8, 3), (1, 0), rowspan = 1)
ax22H = plt.subplot2grid((8, 3), (1, 1), rowspan = 1)
ax23H = plt.subplot2grid((8, 3), (1, 2), rowspan = 1)
ax31H = plt.subplot2grid((8, 3), (2, 0), rowspan = 1)
ax32H = plt.subplot2grid((8, 3), (2, 1), rowspan = 1)
ax33H = plt.subplot2grid((8, 3), (2, 2), rowspan = 1)
ax41H = plt.subplot2grid((8, 3), (3, 0), rowspan = 1)
ax42H = plt.subplot2grid((8, 3), (3, 1), rowspan = 1)
ax43H = plt.subplot2grid((8, 3), (3, 2), rowspan = 1)
ax51H = plt.subplot2grid((8, 3), (4, 0), rowspan = 1)
ax52H = plt.subplot2grid((8, 3), (4, 1), rowspan = 1)
ax53H = plt.subplot2grid((8, 3), (4, 2), rowspan = 1)
ax61H = plt.subplot2grid((8, 3), (5, 0), rowspan = 1)
ax62H = plt.subplot2grid((8, 3), (5, 1), rowspan = 1)
ax63H = plt.subplot2grid((8, 3), (5, 2), rowspan = 1)
ax71H = plt.subplot2grid((8, 3), (6, 0), rowspan = 1)
ax72H = plt.subplot2grid((8, 3), (6, 1), rowspan = 1)
ax73H = plt.subplot2grid((8, 3), (6, 2), rowspan = 1)

ax11H.text(-0.2, 1.1, 'A',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax11H.transAxes)

ax12H.text(-0.2, 1.1, 'B',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax12H.transAxes)

ax13H.text(-0.2, 1.1, 'C',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax13H.transAxes)

ax61H.text(-0.2, 1.1, 'D',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax61H.transAxes)
ax62H.text(-0.2, 1.1, 'E',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax62H.transAxes)
ax63H.text(-0.2, 1.1, 'F',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax63H.transAxes)
ax71H.text(-0.2, 1.1, 'G',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax71H.transAxes)
ax72H.text(-0.2, 1.1, 'H',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax72H.transAxes)
ax73H.text(-0.2, 1.1, 'I',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax73H.transAxes)
settling_time = 15.0
for freq in range(len(freq_list)):
  burst_plot_axes = [ax12H, ax22H, ax32H, ax42H, ax52H]
  single_plot_axes = [ax11H, ax21H, ax31H, ax41H, ax51H]
  for stimT in stimTypes:
       tag_string = "Source_" + str(source) + "_nb_" + str(num_bursts[stimT]) + "_ns_" + str(num_spines) + "_ypos_" + str(y_pos) + "_spacing_" + str(spacing) + "_freq_" + str(freq_list[freq]) + "_CaTau_" + str(CaTau) + "_typeStim_" + str(stimT)
       chemTimes = pd.read_csv(tag_string + "chemTimes.csv")
       settling_index = np.where(chemTimes["time"] >= 15.0)[0][0] - 1
       print(settling_index)
       chemTimes = chemTimes["time"]
       chemTimes_settle = chemTimes
       CalciumXML = tag_string + "Ca.xml"
       actCaMKIIXML = tag_string + "thr286.xml" 
       TiamXML = tag_string + "Tiam.xml"
       RacXML = tag_string + "Rac.xml"
       cytosolXML = tag_string + "cytosol.xml"

       check_files = [CalciumXML, actCaMKIIXML, TiamXML, RacXML, cytosolXML]
       mol_names = ["Calcium", "$CaMKII_{act}$", "Tiam", "Rac", "$IRSp53_{act}$"] 
       mol_count = 0
       for c in check_files:
          filename = c
          if filename == CalciumXML:
            plot3_color = "m"
          if filename == cytosolXML:
            plot3_color = "g"
          else:
            plot3_color = "b"
          print(filename)
          time_axis = list(np.asarray(chemTimes.iloc[settling_index:-1]) - settling_time)
          time_axis = [t for t in time_axis if t <= 180]
          step = 1 if (stimT == "b" and filename == CalciumXML) else 10
          sum_an,max_an_y,an_y=load_xml("./", filename, [settling_index + ta for ta in range(0, len(time_axis), step)], [0, 1] if filename == CalciumXML else None)
          plot_times = []
          plot_indices = []
          sum_conc_indices = []
          conc_mols = 1e3 * np.asarray(sum_an) / (V_cyt * Na)
          conc_mols = conc_mols[settling_index:-1]
          spatial_mols = an_y[settling_index:-1]
          x_axis = np.linspace(0, Length * 1e6, len(spatial_mols[0]))
          #Finding max value in all an_y
          max_number = max(sum_an)
          max_conc = 1e3 * max_number / (V_cyt * Na)
          if stimT == "s": 
             plot3_interval = 10
             for ta in range(0, len(time_axis), plot3_interval):
                 plot_times.append(time_axis[ta])
                 plot_indices.append(ta)
                 sum_conc_indices.append(1e3 * sum_an[ta + settling_index] / (V_cyt * Na))
             df_3d = pd.DataFrame()
             x_axis_heat = []
             time_axis_heat = []
             spatial_conc_heat = []
             for x_ax in range(len(x_axis)):
               for p3t in range(len(plot_times)):
                  spatial_conc_array = 1e3 * np.asarray(spatial_mols[plot_indices[p3t]]) / (V_voxel * Na)
                  x_axis_heat.append( x_axis[x_ax] )
                  spatial_conc_heat.append( spatial_conc_array[x_ax] )
                  time_axis_heat.append( round(plot_times[p3t],3) )
             if mol_names[mol_count] == "Calcium":
                stim_end_index = np.where(np.asarray(time_axis_heat) > 60)[0][0] + 10
                print("STIM END: ", stim_end_index)
                df_3d["time"] = time_axis_heat[1:stim_end_index]
                df_3d["x"] = x_axis_heat[1:stim_end_index]
                df_3d["conc"] = spatial_conc_heat[1:stim_end_index]
                print(df_3d["time"])
             else:
                df_3d["time"] = time_axis_heat
                df_3d["x"] = x_axis_heat
                df_3d["conc"] = spatial_conc_heat
                print(df_3d["time"])
                df_3d.to_csv("./delete_" + str(plot_times[p3t]) + ".csv")
             res = df_3d.pivot(index = "time", columns = "x", values = "conc")
             if mol_names[mol_count] == "Calcium":
                 yticks, ytick_labels = get_yticks(res, [0, 25, 50])
             else:
                 yticks, ytick_labels = get_yticks(res, [0, 50, 100, 150])
             single_plot_axes[0] = sns.heatmap(res, ax = single_plot_axes[0], cmap = 'cividis')
             single_plot_axes[0].collections[0].colorbar.set_label("Conc. $\mu$M", fontsize=12)
             single_plot_axes[0].set_yticks(yticks)
             single_plot_axes[0].invert_yaxis()
             single_plot_axes[0].set_yticklabels(ytick_labels)
             single_plot_axes[0].set_ylabel("")
             single_plot_axes[0].set_title(mol_names[mol_count] + "\nsingle pulses (60 at 1 Hz)", fontsize=14)

             if mol_names[mol_count] != "$IRSp53_{act}$":
                single_plot_axes[0].set_xlabel("")
                single_plot_axes[0].set_xticklabels([])
                single_plot_axes[0].tick_params(left = True, bottom = False)
             else:
                max_x = res.columns.max()
                index_max = res.columns.get_loc(max_x)
                xtick_labels = [0.0, res.columns[int(index_max / 2.0)], 10.0]
                xticks = []
                for label in xtick_labels:
                   print(label)
                   idx_pos = res.columns.get_loc(label)
                   print(idx_pos)
                   xticks.append(idx_pos)
                xtick_labels = np.ceil(xtick_labels)
                single_plot_axes[0].set_xticks(xticks)
                single_plot_axes[0].set_xticklabels(xtick_labels, rotation = 0)
                
             try:
                single_plot_axes.pop(0)
             except:
                print("Plotting of " + str(stimT) + " ended")
          if stimT == "b":
             if filename == CalciumXML:
                 plot3_interval = 1
             else:
                 plot3_interval = 10
             for ta in range(0, len(time_axis), plot3_interval):
                 plot_times.append(time_axis[ta])
                 plot_indices.append(ta)
                 sum_conc_indices.append(1e3 * sum_an[ta + settling_index] / (V_cyt * Na))
             df_3dB = pd.DataFrame()
             x_axis_heat = []
             time_axis_heat = []
             spatial_conc_heat = []
             for x_ax in range(len(x_axis)):
               for p3t in range(len(plot_times)):
                  spatial_conc_array = 1e3 * np.asarray(spatial_mols[plot_indices[p3t]]) / (V_voxel * Na)
                  x_axis_heat.append( x_axis[x_ax] )
                  spatial_conc_heat.append( spatial_conc_array[x_ax] )
                  time_axis_heat.append( round(plot_times[p3t], 2) )
             if mol_names[mol_count] == "Calcium":
                stim_end_index = np.where(np.asarray(time_axis_heat) > 12)[0][0] + 10
                print(time_axis_heat[stim_end_index])
                print("STIM END: ", stim_end_index)
                df_3dB["time"] = time_axis_heat[1:stim_end_index]
                df_3dB["x"] = x_axis_heat[1:stim_end_index]
                df_3dB["conc"] = spatial_conc_heat[1:stim_end_index]
                print(df_3dB["time"])
                
             else:
                df_3dB["time"] = time_axis_heat
                df_3dB["x"] = x_axis_heat
                df_3dB["conc"] = spatial_conc_heat
                df_3dB.to_csv("./deleteB_" + str(plot_times[p3t]) + ".csv")
                print(df_3dB["time"])
             res = df_3dB.pivot(index = "time", columns = "x", values = "conc")
             if mol_names[mol_count] == "Calcium":
                 yticks, ytick_labels = get_yticks(res, [0, 5])
             else:
                 yticks, ytick_labels = get_yticks(res, [0, 50, 100, 150])
             min_value = round(min(df_3dB["conc"]), 2)
             max_value = round(max(df_3dB["conc"]), 2)
             burst_plot_axes[0] = sns.heatmap(res, ax = burst_plot_axes[0], cmap = 'cividis')
             burst_plot_axes[0].collections[0].colorbar.set_label("Conc. $\mu$M", fontsize=12)
             burst_plot_axes[0].set_yticks(yticks)
             burst_plot_axes[0].invert_yaxis()
             burst_plot_axes[0].set_yticklabels(ytick_labels)
             burst_plot_axes[0].set_ylabel("")
             burst_plot_axes[0].set_title(mol_names[mol_count] + "\n6 bursts (10 pulses each) 40Hz", fontsize=14)
             #burst_plot_axes[0].tick_params(left = True, bottom = False)
             if mol_names[mol_count] != "$IRSp53_{act}$":
                burst_plot_axes[0].set_xlabel("")
                burst_plot_axes[0].set_xticklabels([])
                burst_plot_axes[0].tick_params(left = True, bottom = False)
             else:
                burst_plot_axes[0].tick_params(left = True, bottom = False)
                max_x = res.columns.max()
                index_max = res.columns.get_loc(max_x)
                xtick_labels = [0.0, res.columns[int(index_max / 2.0)], 10.0]
                xticks = []
                for label in xtick_labels:
                   print(label)
                   idx_pos = res.columns.get_loc(label)
                   print(idx_pos)
                   xticks.append(idx_pos)
                xtick_labels = np.ceil(xtick_labels)
                burst_plot_axes[0].set_xticks(xticks)
                burst_plot_axes[0].set_xticklabels(xtick_labels, rotation = 0)
             
             try:
                burst_plot_axes.pop(0)
             except:
                print("Plotting of " + str(stimT) + " ended")
          mol_count = mol_count + 1

  # Third column: burst data (100 Hz burst train) from the burst_100Hz directory
  third_plot_axes = [ax13H, ax23H, ax33H, ax43H, ax53H]
  nb_100Hz = 15
  freq_100Hz = 5.0
  tag_dir_100Hz = "burst_100Hz/"
  tag_string = "Source_" + str(source) + "_nb_" + str(nb_100Hz) + "_ns_" + str(num_spines) + "_ypos_" + str(y_pos) + "_spacing_" + str(spacing) + "_freq_" + str(freq_100Hz) + "_CaTau_" + str(CaTau) + "_typeStim_b"
  chemTimes = pd.read_csv(tag_dir_100Hz + tag_string + "chemTimes.csv")
  settling_index = np.where(chemTimes["time"] >= 15.0)[0][0] - 1
  chemTimes = chemTimes["time"]

  CalciumXML = tag_string + "Ca.xml"
  actCaMKIIXML = tag_string + "thr286.xml"
  TiamXML = tag_string + "Tiam.xml"
  RacXML = tag_string + "Rac.xml"
  cytosolXML = tag_string + "cytosol.xml"
  check_files = [CalciumXML, actCaMKIIXML, TiamXML, RacXML, cytosolXML]
  mol_count = 0
  for c in check_files:
     filename = c
     time_axis = list(np.asarray(chemTimes.iloc[settling_index:-1]) - settling_time)
     time_axis = [t for t in time_axis if t <= 180]
     step = 1 if filename == CalciumXML else 10
     sum_an,max_an_y,an_y=load_xml(tag_dir_100Hz, filename, [settling_index + ta for ta in range(0, len(time_axis), step)], [0, 1] if filename == CalciumXML else None)
     plot_times = []
     plot_indices = []
     spatial_mols = an_y[settling_index:-1]
     x_axis = np.linspace(0, Length * 1e6, len(spatial_mols[0]))

     if filename == CalciumXML:
        plot3_interval = 1
     else:
        plot3_interval = 10
     for ta in range(0, len(time_axis), plot3_interval):
         plot_times.append(time_axis[ta])
         plot_indices.append(ta)
     df_3dC = pd.DataFrame()
     x_axis_heat = []
     time_axis_heat = []
     spatial_conc_heat = []
     for x_ax in range(len(x_axis)):
       for p3t in range(len(plot_times)):
          spatial_conc_array = 1e3 * np.asarray(spatial_mols[plot_indices[p3t]]) / (V_voxel * Na)
          x_axis_heat.append( x_axis[x_ax] )
          spatial_conc_heat.append( spatial_conc_array[x_ax] )
          time_axis_heat.append( round(plot_times[p3t], 2) )
     if mol_names[mol_count] == "Calcium":
        stim_end_index = np.where(np.asarray(time_axis_heat) > 12)[0][0] + 10
        df_3dC["time"] = time_axis_heat[1:stim_end_index]
        df_3dC["x"] = x_axis_heat[1:stim_end_index]
        df_3dC["conc"] = spatial_conc_heat[1:stim_end_index]
     else:
        df_3dC["time"] = time_axis_heat
        df_3dC["x"] = x_axis_heat
        df_3dC["conc"] = spatial_conc_heat
     res = df_3dC.pivot(index = "time", columns = "x", values = "conc")
     if mol_names[mol_count] == "Calcium":
         yticks, ytick_labels = get_yticks(res, [0, 5])
     else:
         yticks, ytick_labels = get_yticks(res, [0, 50, 100, 150])
     third_plot_axes[0] = sns.heatmap(res, ax = third_plot_axes[0], cmap = 'cividis')
     third_plot_axes[0].collections[0].colorbar.set_label("Conc. $\mu$M", fontsize=12)
     third_plot_axes[0].set_yticks(yticks)
     third_plot_axes[0].invert_yaxis()
     third_plot_axes[0].set_yticklabels(ytick_labels)
     third_plot_axes[0].set_ylabel("")
     third_plot_axes[0].set_title(mol_names[mol_count] + "\n15 bursts (4 pulses each) 100Hz", fontsize=14)
     if mol_names[mol_count] != "$IRSp53_{act}$":
        third_plot_axes[0].set_xlabel("")
        third_plot_axes[0].set_xticklabels([])
        third_plot_axes[0].tick_params(left = True, bottom = False)
     else:
        third_plot_axes[0].tick_params(left = True, bottom = False)
        max_x = res.columns.max()
        index_max = res.columns.get_loc(max_x)
        xtick_labels = [0.0, res.columns[int(index_max / 2.0)], 10.0]
        xticks = []
        for label in xtick_labels:
           idx_pos = res.columns.get_loc(label)
           xticks.append(idx_pos)
        xtick_labels = np.ceil(xtick_labels)
        third_plot_axes[0].set_xticks(xticks)
        third_plot_axes[0].set_xticklabels(xtick_labels, rotation = 0)
     try:
        third_plot_axes.pop(0)
     except:
        print("Plotting of b 100Hz ended")
     mol_count = mol_count + 1

ypos_df = []
csmax_df = []
cbmax_df = []
rsmax_df = []
rbmax_df = []
cb100max_df = []
rb100max_df = []
for ypos in ypos_list:
  print(ypos)

  tag_string_100 = "Source_" + str(source) + "_nb_" + str(nb_100Hz) + "_ns_" + str(num_spines) + "_ypos_" + str(ypos) + "_spacing_" + str(spacing) + "_freq_" + str(freq_100Hz) + "_CaTau_" + str(CaTau) + "_typeStim_b"
  for filename in [tag_string_100 + "Ca.xml", tag_string_100 + "cytosol.xml"]:
     sum_an,max_an_y,an_y=load_xml(tag_dir_100Hz, filename)
     if filename == tag_string_100 + "Ca.xml":
        cb100max_df.append(1e3 * max(sum_an) / (V_cyt * Na))
     else:
        rb100max_df.append(1e3 * max(sum_an) / (V_cyt * Na))

  burst_plot_axes = [ax62H, ax72H]
  single_plot_axes = [ax61H, ax71H]
  for stimT in stimTypes:
       # Profiles use the same runs as the heatmaps: --freq 1.0 (60 pulses / 6 bursts, 1 per s).
       # (Until 2026-12-07 this read the --freq 0.5 runs while the titles said 1 Hz.)
       tag_string = "Source_" + str(source) + "_nb_" + str(num_bursts[stimT]) + "_ns_" + str(num_spines) + "_ypos_" + str(ypos) + "_spacing_" + str(spacing) + "_freq_" + str(freq_list[0]) + "_CaTau_" + str(CaTau) + "_typeStim_" + str(stimT)
       chemTimes = pd.read_csv(tag_string + "chemTimes.csv")
       settling_index = np.where(chemTimes["time"] > 15.0)[0][0] - 1
       print(settling_index)
       chemTimes = chemTimes["time"]
       chemTimes_settle = chemTimes
       CalciumXML = tag_string + "Ca.xml"
       actCaMKIIXML = tag_string + "thr286.xml" 
       TiamXML = tag_string + "Tiam.xml"
       RacXML = tag_string + "Rac.xml"
       cytosolXML = tag_string + "cytosol.xml"
       filenames = [CalciumXML, cytosolXML]
       for filename in filenames:
         sum_an,max_an_y,an_y=load_xml("./", filename)
         conc_mols = 1e3 * np.asarray(sum_an) / (V_cyt * Na)
         conc_mols = conc_mols[settling_index:-1]
         time_axis = list(np.asarray(chemTimes.iloc[settling_index:-1]) - settling_time)
         if stimT == "s":
            if filename == CalciumXML:
               print(filename)
               ypos_df.append(ypos * 1e6)
               csmax_df.append(1e3 * max(sum_an) / (V_cyt * Na))
               print(csmax_df)
            if filename == cytosolXML:
               rsmax_df.append(1e3 * max(sum_an) / (V_cyt * Na))
         if stimT == "b":
            if filename == CalciumXML:
               cbmax_df.append(1e3 * max(sum_an) / (V_cyt * Na))
            if filename == cytosolXML:
               rbmax_df.append(1e3 * max(sum_an) / (V_cyt * Na))

ax61H.plot(ypos_df, csmax_df, "m", marker = "*")
ax71H.plot(ypos_df, rsmax_df, "g", marker = "*")
#ax61H.set_ylabel("Calcium $\mu M$")
ax61H.set_title("Calcium $\mu M$\nsingle pulses (60 at 1 Hz)", fontsize=14)
ax71H.set_xlabel("y $\mu m$")
ax71H.set_title("IRSp53 $\mu M$\nsingle pulses (60 at 1 Hz)", fontsize=14)
ax62H.set_title("Calcium $\mu M$\n6 bursts (10 pulses each) 40Hz", fontsize=14)
ax62H.plot(ypos_df, cbmax_df, "m", marker = "*")
ax72H.set_title("IRSp53 $\mu M$\n6 bursts (10 pulses each) 40Hz", fontsize=14)
ax72H.plot(ypos_df, rbmax_df, "g", marker = "*")
ax72H.set_xlabel("y $\mu m$")
ax63H.set_title("Calcium $\mu M$\n15 bursts (4 pulses each) 100Hz", fontsize=14)
ax63H.plot(ypos_df, cb100max_df, "m", marker = "*")
ax73H.set_title("IRSp53 $\mu M$\n15 bursts (4 pulses each) 100Hz", fontsize=14)
ax73H.plot(ypos_df, rb100max_df, "g", marker = "*")
ax73H.set_xlabel("y $\mu m$")
ax61H.set_xticks([])
ax62H.set_xticks([])
ax63H.set_xticks([])
ax61H.set_ylim(0, max(csmax_df))
ax62H.set_ylim(0, max(cbmax_df))
ax63H.set_ylim(0, max(cb100max_df))
ax71H.set_ylim(0, max(rsmax_df))
ax72H.set_ylim(0, max(rbmax_df))
ax73H.set_ylim(0, max(rb100max_df))
ax61H.set_ylabel("Conc. $\mu$M")
ax62H.set_ylabel("Conc. $\mu$M")
ax63H.set_ylabel("Conc. $\mu$M")
ax71H.set_ylabel("Conc. $\mu$M")
ax72H.set_ylabel("Conc. $\mu$M")
ax73H.set_ylabel("Conc. $\mu$M")
figH.subplots_adjust(
    top=0.95,
    bottom=0.0,
    left=0.08,
    right=0.96,
    hspace=1.1,
    wspace=0.9
)

#% start: automatic generated code from pylustrator
plt.figure(1).ax_dict = {ax.get_label(): ax for ax in plt.figure(1).axes}
import matplotlib as mpl
getattr(plt.figure(1), '_pylustrator_init', lambda: ...)()
ax61H.set(position=[0.08, 0.2004, 0.2733, 0.0717])
ax62H.set(position=[0.3833, 0.2004, 0.2733, 0.0717])
ax63H.set(position=[0.6867, 0.2004, 0.2733, 0.0717])
ax71H.set(position=[0.08, 0.07937, 0.2733, 0.0717])
ax72H.set(position=[0.3833, 0.07937, 0.2733, 0.0717])
ax73H.set(position=[0.6867, 0.07937, 0.2733, 0.0717])
#% end: automatic generated code from pylustrator
plt.savefig("SuppFig3_signaling.png")
plt.show()

