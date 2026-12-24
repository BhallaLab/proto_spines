import numpy as np
import pandas as pd
import h5py
import matplotlib.pyplot as plt
import seaborn as sns
sns.set_context("poster")


C_region = [25e-6, 35e-6]
len_c_region = 10
len_nc_region = 20

def not_in_region(e, c1, c2):
    if e > c1 and e < c2:
        return False
    else:
        return True

def remove_nans_and_count(list_):
    updated_list = []
    C_region_spines = []
    NC_region_spines = []
    for l in list_:
        if np.isnan(l) == False:
           updated_list.append(l)
           if not_in_region(l, C_region[0], C_region[1]):
               NC_region_spines.append(l)
           else:
               C_region_spines.append(l)
    return updated_list, C_region_spines, NC_region_spines    


def xt_average_density(trial, bfreq, kcat): 
    C_region_count = 0
    NC_region_count = 0
    tag_string = "NstimL_10.0_kcat_enz_tiam_"  +str(kcat) + "_spine_spacing_30.0_spacing_1.0_bfreq_" + str(bfreq) + "_coactive_1.0_mixed_True_trial_" + str(trial)
    coords = pd.read_csv(tag_string + "sstart.csv")
    C_x_average = 0
    NC_x_average = 0
    for i in range(len(coords)):
        non_nans, C_spines, NC_spines = remove_nans_and_count(list(coords.iloc[i][1:]))
        c_region_average = len(C_spines) / len_c_region
        nc_region_average = (len(NC_spines) - 2) / len_nc_region
        C_x_average += c_region_average
        NC_x_average += nc_region_average
    return C_x_average / len(coords), NC_x_average / len(coords)    


def final_count_density(trial, bfreq, kcat):
    tag_string = "NstimL_10.0_kcat_enz_tiam_"  +str(kcat) + "_spine_spacing_30.0_spacing_1.0_bfreq_" + str(bfreq) + "_coactive_1.0_mixed_True_trial_" + str(trial)
    coords = pd.read_csv(tag_string + "sstart.csv")
    non_nans, C_spines, NC_spines = remove_nans_and_count(list(coords.iloc[-1][1:]))
    return len(C_spines) / len_c_region, (len(NC_spines) - 2) / len_nc_region

df = pd.DataFrame()

trials = np.arange(0, 15, 1)
bfreq_list = [1.0]
kcat_list = [20.0, 50.0, 200.0]


for kcat in kcat_list:
    for bfreq in bfreq_list:
        trials_C_values = []
        trials_NC_values = []
        for tr in trials:
           C_density, NC_density = xt_average_density(tr, bfreq, kcat)
           trials_C_values.append(C_density)
           trials_NC_values.append(NC_density)
        with h5py.File("density_data.hdf5", 'a') as f:
           f.create_dataset("Freq_" + str(bfreq) + "_Kcat_" + str(kcat) + "C", data = trials_C_values) 
           f.create_dataset("Freq_" + str(bfreq) + "_Kcat_" + str(kcat) + "NC", data = trials_NC_values) 

           


