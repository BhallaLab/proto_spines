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

def remove_nans(coords, hmean_list, theta_list):
    C_region_hmean = []
    NC_region_hmean = []
    C_region_theta = []
    NC_region_theta = []
    for l in range(len(coords)):
        if np.isnan(coords[l]) == False:
           if not_in_region(coords[l], C_region[0], C_region[1]):
               NC_region_hmean.append(hmean_list[l])
               NC_region_theta.append(theta_list[l])
           else:
               C_region_hmean.append(hmean_list[l])
               C_region_theta.append(theta_list[l])
    return C_region_hmean, NC_region_hmean, C_region_theta, NC_region_theta


def xt_area_average(tr, bfreq, kcat): 
    tag_string = "NstimL_10.0_kcat_enz_tiam_"  +str(kcat) + "_spine_spacing_30.0_spacing_1.0_bfreq_" + str(bfreq) + "_coactive_1.0_mixed_True_trial_" + str(tr)
    hmean = pd.read_csv(tag_string + "hmean.csv")
    theta = pd.read_csv(tag_string + "theta.csv")
    coords = pd.read_csv(tag_string + "sstart.csv")
    x_average_C = 0
    x_average_NC = 0
    for h in range(len(hmean)):
        C_region_hmean, NC_region_hmean, C_region_theta, NC_region_theta = remove_nans(list(coords.iloc[h][1:]), list(hmean.iloc[h][1:]), list(theta.iloc[h][1:]))
        C_region_rm = 1/np.asarray(C_region_hmean)
        NC_region_rm = 1/np.asarray(NC_region_hmean)
        C_region_theta = np.asarray(C_region_theta)
        NC_region_theta = np.asarray(NC_region_theta)
        C_region_area = 2 * np.pi * C_region_rm**2 * (1 - np.cos(C_region_theta))
        NC_region_area = 2 * np.pi * NC_region_rm**2 * (1 - np.cos(NC_region_theta))
        if len(C_region_area) > 0:
            x_average_C += np.sum(C_region_area) / len(C_region_area)
        if len(NC_region_area) > 0:    
            x_average_NC += np.sum(NC_region_area) / len(NC_region_area)
    mean_v_C = x_average_C / len(hmean)
    mean_v_NC = x_average_NC / len(hmean)
    return mean_v_C, mean_v_NC  

df = pd.DataFrame()

trials = np.arange(0, 20, 1)
bfreq_list = [1.0]
kcat_list = [20.0, 50.0, 200.0]


for kcat in kcat_list:
    for bfreq in bfreq_list:
        trials_C_values = []
        trials_NC_values = []
        for tr in trials:
           C_av_area, NC_av_area = xt_area_average(tr, bfreq, kcat)
           trials_C_values.append(C_av_area * 1e12)
           trials_NC_values.append(NC_av_area * 1e12)
        with h5py.File("area_data.hdf5", 'a') as f:
           f.create_dataset("Freq_" + str(bfreq) + "_Kcat_" + str(kcat) + "C", data = trials_C_values) 
           f.create_dataset("Freq_" + str(bfreq) + "_Kcat_" + str(kcat) + "NC", data = trials_NC_values) 

           


