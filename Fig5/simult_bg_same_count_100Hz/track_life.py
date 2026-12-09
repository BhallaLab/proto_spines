import numpy as np
import matplotlib.pyplot as plt
import statistics
import pandas as pd

figH = plt.figure(figsize = (10, 8))
ax1H = plt.subplot2grid((2, 3), (0, 0), colspan = 1) 
ax11H = plt.subplot2grid((2, 3), (0, 1), colspan = 1) 
ax12H = plt.subplot2grid((2, 3), (0, 2), colspan = 1) 
ax21H = plt.subplot2grid((2, 3), (1, 0), colspan = 1) 
ax23H = plt.subplot2grid((2, 3), (1, 2), colspan = 1) 
ax11Ht = ax11H.twinx()
ax12Ht = ax12H.twinx()
ax21Ht = ax21H.twinx()
trials = list(np.arange(0, 15, 1))
start_spine = 11e-6
end_spine = 39e-6
start_sync_range = 25e-6
NstimL = 10.0
spacing = 1.0
shape_dt = 0.2
bfreq = 30.0
end_sync_range = start_sync_range + NstimL * spacing * 1e-6 + 1e-6
kcat = 50.0
bfreq = 1.0


def remove_nan(lst):
    lst_nan = []
    for i in lst:
        if np.isnan(i) == False:
            lst_nan.append(i)
    return lst_nan        

def spot_boundary_spine(coordinate):
    proximity = False
    if abs(coordinate - start_spine) < 1e-6:
       proximity = True
    if abs(coordinate - end_spine) < 1e-6:
       proximity = True
    return proximity

def get_sync_spines(coords):
    ss = coords[np.where(coords > start_sync_range)]
    ss1 = ss[np.where(ss < end_sync_range)]
    return ss1

def get_out_sync_spines(coords):
    iss = list(coords[np.where(coords < start_sync_range)])
    for c in iss:
        proximal = spot_boundary_spine(c)
        if proximal:
           iss.remove(c)
    iss1 = list(coords[np.where(coords > end_sync_range)])
    for c in iss1:
        proximal = spot_boundary_spine(c)
        if proximal:
           iss1.remove(c)
    return iss, iss1

def isd_calc(saddle_coordinates):
    if len(saddle_coordinates) > 1:
       isd = (saddle_coordinates[-1] - saddle_coordinates[0]) / (len(saddle_coordinates) - 1)
    else:
       isd = 0.0
    return isd

def spine_density(saddle_coordinates, region):
    if len(saddle_coordinates) > 0:
       if region == "Rs":
          spine_density = len(saddle_coordinates) / 10
       if region == "Rns":
          spine_density = len(saddle_coordinates) / 20
    else:
       spine_density = 0
    return spine_density

def order_list(lst):
    for i in range(len(lst)):
       for j in range(len(lst)):
          if lst[i][0] < lst[j][0]:
             temp = lst[i]
             lst[i] = lst[j]
             lst[j] = temp
    return lst

def get_bins(coords, coord_bins, time):
    for cd in coords:
       if len(coord_bins) > 0:
          bin_add_flag = True
          for cbins in coord_bins:
              if cd >= cbins[0] and cd <= cbins[1]:
                 cd_index = coord_bins.index(cbins)
                 bin_add_flag = False
          if bin_add_flag:
             coord_bins.append([cd - 0.5e-6, cd + 0.5e-6])
       else:         
          coord_bins.append([cd - 0.5e-6, cd + 0.5e-6])
    return order_list(coord_bins)

def avg_lifetime(dict_spines):
    spines_index = []
    life_index = []
    for sp in range(len(dict_spines)):
       if dict_spines[sp] > 0:
         spines_index.append(sp)
         life_index.append(dict_spines[sp])
    return statistics.mean(life_index)

def get_life(yratio):
  stim_patterns = ["stim"]
  #parString = "NstimL_10.0_yratio_" + str(yratio) + "_spine_spacing_30.0_spacing_1.0_bfreq_" + str(bfreq) + "_coactive_1.0_mixed_True_trial_0"
  parString = "NstimL_10.0_kcat_enz_tiam_" + str(kcat) + "_spine_spacing_30.0_spacing_1.0_bfreq_" + str(bfreq) + "_coactive_1.0_mixed_True_trial_0"
  sync_isd_list = []  #Mean along time
  out_sync_isd_list = []
  sync_life_time = []
  out_sync_life_time = []
  sync_sp_density_list = []
  out_sync_sp_density_list = []
  for tnum in range(len(trials)):
    life_dict = {}
    life_dict_sync = {}
    life_dict_out_sync = {}
    print(parString)
    print(tnum)
    phi = pd.read_csv("./" + parString + "phi.csv")
    sstart = pd.read_csv("./" + parString + "sstart.csv")
    shapeTimes = pd.read_csv("./" + parString + "shapeTimes.csv")
    coord_bins = []
    df = pd.DataFrame()
    ISD_sync_spines = []
    ISD_out_sync_spines = []
    sp_density_sync_spines = []
    sp_density_out_sync_spines = []
    # shapeTimes does not start at t=0 (start offset differs per trial), so
    # find the first row at/after t = 100 s rather than assuming row = t/0.2
    start_shapeTime = int(np.argmax(shapeTimes["0"].values >= 125.0 - 1e-9))
    for it in range(start_shapeTime, len(shapeTimes)):
       coords = remove_nan(sstart.iloc[it][1:])
       coord_bins = get_bins(coords, coord_bins, it)
       #print(coords, coord_bins) 
       sync_coords = get_sync_spines(np.asarray(coords))
       temp_sync_isd = isd_calc(sync_coords)
       ISD_sync_spines.append(temp_sync_isd)
       out_sync_coords_left, out_sync_coords_right = get_out_sync_spines(np.asarray(coords))    
       ISD_out_sync_spines.append(isd_calc(out_sync_coords_left) + isd_calc(out_sync_coords_right))
       sp_density_sync_spines.append(spine_density(sync_coords, "Rs"))
       sp_density_out_sync_spines.append(spine_density(out_sync_coords_left + out_sync_coords_right, "Rns"))
       
    #final_cords = np.asarray(remove_nan( list(sstart.iloc[-1][1:]) ))
    #sync_spine_cords = get_sync_spines(final_cords)
    #out_sync_spines = get_out_sync_spines(final_cords)
    sync_isd_list.append( statistics.mean(ISD_sync_spines) )
    out_sync_isd_list.append( statistics.mean(ISD_out_sync_spines) )
    sync_sp_density_list.append( statistics.mean(sp_density_sync_spines) )
    out_sync_sp_density_list.append( statistics.mean(sp_density_out_sync_spines) )
    for msp in range(30):
        life_dict[msp] = 0
        life_dict_sync[msp] = 0
        life_dict_out_sync[msp] = 0
    for it in range(start_shapeTime, len(shapeTimes)):
       coords = remove_nan(sstart.iloc[it][1:])
       for cd in coords:
           for cbins in coord_bins:
              if cd >= cbins[0] and cd <= cbins[1]:
                 bin_index = coord_bins.index(cbins)
                 life_dict[bin_index] = life_dict[bin_index] + (shapeTimes["0"][it] - shapeTimes["0"][it - 1])
                 if cd >= start_sync_range and cd <= end_sync_range:
                     life_dict_sync[bin_index] = life_dict_sync[bin_index] + (shapeTimes["0"][it] - shapeTimes["0"][it - 1])
                 if cd <= start_sync_range or cd >= end_sync_range:
                    if cd > 10.5e-6 and cd < 39.5e-6:
                 #if cd <= start_sync_range:
                       life_dict_out_sync[bin_index] = life_dict_out_sync[bin_index] + (shapeTimes["0"][it] - shapeTimes["0"][it - 1])
    if tnum < len(trials) - 1:
      parString = parString.replace("trial_" + str(trials[tnum]), "trial_" + str(trials[tnum + 1]))
    sync_life_time.append(avg_lifetime(life_dict_sync))
    out_sync_life_time.append(avg_lifetime(life_dict_out_sync))
  return sync_life_time, out_sync_life_time, sync_isd_list, out_sync_isd_list, sync_sp_density_list, out_sync_sp_density_list

yratio_list = [1.0]
for yratio in yratio_list:
    sync_life_time, out_sync_life_time, sync_isd_list, out_sync_isd_list, sync_sp_density_list, out_sync_sp_density_list = get_life(yratio) 
    df = pd.DataFrame()
    df["sync_life"] = sync_life_time
    df["out_sync_life"] = out_sync_life_time
    df["sync_isd"] = sync_isd_list
    df["out_sync_isd"] = out_sync_isd_list
    df["sync_sp_density"] = sync_sp_density_list
    df["out_sync_sp_density"] = out_sync_sp_density_list
    df.to_csv("./onlyBG.csv")
