
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
import readXML as RX
import xml.etree.ElementTree as ET
import seaborn as sns
sns.set_context("poster")

dendDia = 1e-6
diffL = 20e-9
Length = 50
Na = 6.0223e23
V_cyt = np.pi * (0.5 * dendDia)**2 * Length * 1e-6

def add_states(df_axis):
  states = []
  for i in range(len(df_axis["spineID"])):
      if df_axis.iloc[i]["spineID"] == "L":
         states.append(-1)
      if df_axis.iloc[i]["spineID"] == "R":
         states.append(1)
      if df_axis.iloc[i]["spineID"] == "B":
         states.append(2)
      if df_axis.iloc[i]["spineID"] == "M":
         states.append(3)
      if df_axis.iloc[i]["spineID"] == "N":
         states.append(0)
  df_axis["states"] = states
  return df_axis

def find_max_spine(df):
    max_spines = 0
    for i in range(len(df)):
        if len(remove_nan(list(df.iloc[i][1:]))) > max_spines:
            max_spines = len(remove_nan(list(df.iloc[i][1:])))
    return max_spines     
   
def remove_nan(lst):
    lst_nan = []
    for i in lst:
        if np.isnan(i) == False:
            lst_nan.append(i)
    return lst_nan   

def makeTag(NstimL, nb, spine_spacing, spacing, freq, ypos, coactive, trial, trial_num):
             if coactive == 0.0:
                 spine_spacing = spacing
             tag_string = "NstimL_" + str(NstimL + 1) + "_nb_" + str(nb) + "_spine_spacing_" + str(spine_spacing) + "_spacing_" + str(spacing) + "_freq_" + str(freq) + "_ypos_" + str(ypos)+ "_coactive_" + str(coactive)
             try:
               if trial == True:
                  tag_string = "NstimL_" + str(NstimL + 1) + "_nb_" + str(nb) + "_spine_spacing_" + str(spine_spacing) + "_spacing_" + str(spacing) + "_freq_" + str(freq) + "_ypos_" + str(ypos)+ "_coactive_" + str(coactive) + "_trial_" + str(trial_num)
             except:
               print("trials are not run")
             return tag_string

def df_conc_N(nb):
   heat_spacing = []
   heat_freq = []
   heat_conc = []
   heat_num = []
   spine_id = []
   for spacing in spacing_list:
     for freq in freq_list:
        heat_spacing.append(spacing)
        heat_freq.append(freq)
        tag_string = "NstimL_2.0_nb_" + str(nb) + "_spine_spacing_8.0_spacing_8.0_freq_1.0_ypos_0.25_coactive_0.0"
        tag_string = tag_string.replace("spine_spacing_8.0", "spine_spacing_" + str(spacing))
        tag_string = tag_string.replace(str(spacing) + "_spacing_8.0", str(spacing) + "_spacing_" + str(spacing))
        tag_string = tag_string.replace("_freq_1.0", "_freq_" + str(freq))
        phi = pd.read_csv(tag_string + "phi.csv")
        sstart = pd.read_csv(tag_string + "sstart.csv")
        final_sstart = sstart.iloc[-1][1:]
        final_sstart = remove_nan(final_sstart)
        finalPhi = phi.iloc[-1][1:]
        finalPhi = remove_nan(finalPhi)
        heat_num.append(len(finalPhi))
        if len(finalPhi) == 2:
            spine_id.append("B")
        if len(finalPhi) < 2:
            max_spines = find_max_spine(phi)
            if len(finalPhi) > 0 and max_spines < 2:
              if final_sstart[0] > 25.0e-6:
                spine_id.append("R")
              else:
                spine_id.append("L")
            if len(finalPhi) == 0:
                spine_id.append("N")
            if len(finalPhi) < 2 and max_spines == 2.0:
                if len(finalPhi) > 0:
                   spine_id.append("M")
                
        print(spacing, freq)
        print(tag_string)
        memXML = tag_string + "membrane.xml"
        cytosolXML = tag_string + "cytosol.xml"
        check_files = [memXML, cytosolXML]
        names = ["Mem", "cytosol"]
        chemTimes = pd.read_csv(tag_string + "chemTimes.csv")["time"]
        print(chemTimes)
        mol_name = 0
        mem_save = []
        cyt_save = []
        for c in check_files:
           filename = c
           tree1 = ET.parse(filename)
           tree = [tree1]
           sum_an,max_an_y,an_y=RX.plotXML(filename,tree)
           print("Filename: ", filename)
           if names[mol_name] == "Mem":
             mem_save.append( 1e3 * np.asarray(sum_an) / (V_cyt * Na) )
           if names[mol_name] == "cytosol":
             cyt_save.append( 1e3 * np.asarray(sum_an) / (V_cyt * Na) )
           mol_name = mol_name + 1
        try:
          heat_conc.append( max(mem_save[0]) + max(cyt_save[0]) )
        except:
          heat_conc.append(np.nan)
   df = pd.DataFrame()
   df["spineID"] = spine_id
   df["conc"] = heat_conc
   df["spacing"] = heat_spacing
   df["freq"] = heat_freq
   df["N"] = heat_num
   print(df)
   df.to_csv("spacingVsIBI_" + str(nb) + "_supp.csv")
   return df

def panelA(axis, nb, data_dir="./", suffix=""):
  axisHnb = nb
  axis_directory = data_dir
  axis_file = "spacingVsIBI_" + str(axisHnb) + suffix + ".csv"
  df_axis = pd.read_csv(axis_directory + axis_file)
  axis_xticks = list(set(list(df_axis["spacing"])))
  axis_xticks = sorted(axis_xticks)
  axis_yticks = list(set(list(df_axis["freq"])))
  axis_yticks = sorted(axis_yticks)
  print("FIRS PLOT DATA:", df_axis)
  print(axis_xticks)
  print(axis_yticks)
  df_axis = add_states(df_axis)    
  #myColors = ["#0000ff", "#ffff00","#00ff00"]
  #myColors = ["#004949","#ffb6db",
  myColors = ["#004949","#808080",
 "#490092","#006ddb", "#b66dff" ]
  cmap = LinearSegmentedColormap.from_list('Custom', myColors, len(myColors))

  axis_yticks = np.round(1 / np.asarray(axis_yticks), 1)
  #res = df_axis.pivot(index = "freq", columns = "spacing", values = "N")
  res = df_axis.pivot(index = "freq", columns = "spacing", values = "states")
  annot_labels = list(df_axis["spineID"])
  print("SHAPE: ", res.shape)
  print(res)
  annot_labels = np.array(np.reshape(annot_labels, res.shape)).T
  print("ANNOT SHAPE: ", annot_labels, annot_labels.shape)
  #axis = sns.heatmap(res, ax = axis, cmap = cmap, annot = False, cbar_kws={'ticks': [0, 1, 2]}, xticklabels = axis_xticks, yticklabels = axis_yticks)
  axis = sns.heatmap(res, ax = axis, cmap = cmap, vmin = -1, vmax = 3, annot = False, fmt = '', xticklabels = axis_xticks, yticklabels = axis_yticks, cbar = False)
  axis.set_xticklabels(axis.get_xticklabels(), rotation = 90)
  axis.set_yticklabels(axis.get_yticklabels(), rotation = 0)
  #axis.invert_yaxis()
  axis.set_title(str(axisHnb) + " bursts")
  axis.set_xlabel("Spine Spacing $\mu m$")
  axis.set_ylabel("Inter burst \n interval (s)")


if __name__ == '__main__':
    import os
    #spacing_list = [0.25, 0.3, 0.4, 0.5, 1.0, 2.0, 4.0, 8.0, 12.0, 16.0, 20.0]
    #spacing_list = [0.25, 0.3, 0.4, 0.5, 1.0, 2.0, 4.0, 8.0]
    #spacing_list = [0.25, 0.5, 0.75, 1.0, 2.0, 4.0, 8.0, 10.0, 12.0, 14.0, 16.0]
    #spacing_list = [0.5, 0.75, 1.0, 2.0, 4.0, 8.0]
    all_spacing_list = [0.25, 0.3, 0.4, 0.5, 0.75, 1.0, 2.0, 4.0, 8.0]
    #freq_list = [0.25, 0.5, 1.0, 2.0, 3.0, 5.0]
    freq_list = [0.5, 1.0, 2.0, 3.0, 5.0]
    nb_list = [3, 4, 5, 6, 7, 8]
    fig, axes = plt.subplots(2, 3, figsize = (36, 16))
    for nb, ax in zip(nb_list, axes.flat):
        # each nb was simulated on a different spacing grid; keep spacings with data for every freq
        spacing_list = []
        for spacing in all_spacing_list:
            tags = ["NstimL_2.0_nb_" + str(nb) + "_spine_spacing_" + str(spacing) + "_spacing_" + str(spacing) + "_freq_" + str(freq) + "_ypos_0.25_coactive_0.0" for freq in freq_list]
            if all(os.path.exists(t + "phi.csv") for t in tags):
                spacing_list.append(spacing)
        print("nb: ", nb, "spacings: ", spacing_list)
        # NOTE: results go to spacingVsIBI_<nb>_supp.csv. They used to overwrite
        # spacingVsIBI_<nb>.csv, which Fig 5 panel A (panelA.py) reads with spacings up to 16 um.
        if len(spacing_list) > 0:
            # raw simulation output present: recompute from it
            df = df_conc_N(nb)
        else:
            # raw simulation output absent (e.g. repository copy): plot the saved table
            print("No raw simulation data for nb =", nb, "- using saved spacingVsIBI_" + str(nb) + "_supp.csv")
        panelA(ax, nb, suffix = "_supp")
    plt.tight_layout()
    plt.savefig("Supp_heatmap_nb_3to8_spacing_upto8.png", dpi = 200)
    plt.savefig("Supp_heatmap_nb_3to8_spacing_upto8.svg")
    plt.show()
