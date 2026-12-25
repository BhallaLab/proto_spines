import numpy as np
import os
import pandas as pd
import xml.etree.ElementTree as ET
import readXML
import matplotlib.pyplot as plt

Length = 50e-6
phisat =  1/50e-18
Rc = 0.5e-6
V_cyt = np.pi * Rc**2 * Length
Na = 6.0223e23
conc_fact = 1e3 * 1/(V_cyt * Na)

def remove_nans(coords, hmean_list, theta_list, rp_list):
    C_region_hmean = []
    NC_region_hmean = []
    C_region_theta = []
    NC_region_theta = []
    C_region_rp = []
    NC_region_rp = []
    for l in range(len(coords)):
        if np.isnan(coords[l]) == False:
           if not_in_region(coords[l], C_region[0], C_region[1]):
               NC_region_hmean.append(hmean_list[l])
               NC_region_theta.append(theta_list[l])
               NC_region_rp.append(rp_list[l])
           else:
               C_region_hmean.append(hmean_list[l])
               C_region_theta.append(theta_list[l])
               C_region_rp.append(rp_list[l])
    return C_region_hmean, NC_region_hmean, C_region_theta, NC_region_theta, C_region_rp, NC_region_rp


def remove_nans(hmean_list, theta_list, rp_list, phi_list):
    hmeans = []
    theta = []
    rp = []
    phi = []
    for l in range(len(hmean_list)):
        if np.isnan(hmean_list[l]) == False:
           hmeans.append(hmean_list[l])
           theta.append(theta_list[l])
           rp.append(rp_list[l])
           phi.append(phi_list[l])
    return hmeans, theta, rp, phi

def get_conc(tr, bfreq, kcat, last=False): 
    tag_string = "NstimL_10.0_kcat_enz_tiam_"  +str(kcat) + "_spine_spacing_30.0_spacing_1.0_bfreq_" + str(bfreq) + "_coactive_1.0_mixed_True_trial_" + str(tr)
    cytosol_conc = tag_string+"cytosol.xml"
    directory = "./"
    for root, dirs, files in os.walk(directory):
          for file in files:  
              if file == cytosol_conc:
                 tree1 = ET.parse(directory + "/" + cytosol_conc)
                 tree = [tree1]
                 sum_anX,max_an_yX,an_yX=readXML.plotXML(cytosol_conc,tree)
    # sum_anX is total cytosolic molecules at each timepoint; average over time, or take the final value
    if last:
        return sum_anX[-1] * conc_fact
    return np.mean(np.array(sum_anX) * conc_fact)

def get_phitot(tr, bfreq, kcat, last=False):
    tag_string = "NstimL_10.0_kcat_enz_tiam_"  +str(kcat) + "_spine_spacing_30.0_spacing_1.0_bfreq_" + str(bfreq) + "_coactive_1.0_mixed_True_trial_" + str(tr)
    # rows are timepoints, columns are spines (NaN where a spine does not exist)
    hmean = pd.read_csv(tag_string + "hmean.csv", index_col=0).values
    theta = pd.read_csv(tag_string + "theta.csv", index_col=0).values
    rp = pd.read_csv(tag_string + "rp.csv", index_col=0).values
    phi = pd.read_csv(tag_string + "phi.csv", index_col=0).values
    mean_phitot_t = []
    sum_phitot = []
    for h in range(len(hmean)):
       hmean_nn, theta_nn, rp_nn, phi_nn = remove_nans(hmean[h], theta[h], rp[h], phi[h])
       if len(hmean_nn) == 0:
           continue
       rm_nn = 1/np.asarray(hmean_nn)
       areas = np.pi * np.asarray(rm_nn)**2 * np.sin(np.asarray(theta_nn))
       phitots = np.asarray(phi_nn) * areas * phisat
       mean_phitot_t.append(sum(phitots) / len(phitots))
       sum_phitot.append(sum(phitots))
    # mean over spines at each timepoint, then averaged over time, or taken at the final timepoint
    if last:
        return mean_phitot_t[-1], sum_phitot[-1]
    return np.mean(mean_phitot_t), np.mean(sum_phitot)

avg_conc_50 = []
avg_conc_20 = []
avg_conc_200 = []
avg_phitot_50 = []
avg_phitot_20 = []
avg_phitot_200 = []
sum_phitot_50 = []
sum_phitot_20 = []
sum_phitot_200 = []
for kcat in [20.0, 50.0, 200.0]:
   for trials in range(0, 20):
       if kcat == 20.0:
           avg_conc_20.append(get_conc(trials, 1.0, kcat))
           mean_pt, sum_pt = get_phitot(trials, 1.0, kcat)
           avg_phitot_20.append(mean_pt)
           sum_phitot_20.append(sum_pt)
       if kcat == 50.0:
           avg_conc_50.append(get_conc(trials, 1.0, kcat))
           mean_pt, sum_pt = get_phitot(trials, 1.0, kcat)
           avg_phitot_50.append(mean_pt)
           sum_phitot_50.append(sum_pt)
       if kcat == 200.0:
           avg_conc_200.append(get_conc(trials, 1.0, kcat))
           mean_pt, sum_pt = get_phitot(trials, 1.0, kcat)
           avg_phitot_200.append(mean_pt)
           sum_phitot_200.append(sum_pt)

kcat_labels = ["20", "50", "200"]


def plot_violin(ax, all_data, ylabel):
    ax.violinplot(all_data, positions=range(len(all_data)), showmeans=True)
    for i, d in enumerate(all_data):
        ax.scatter(np.full(len(d), i) + np.random.uniform(-0.05, 0.05, len(d)), d, s=10, color='k', alpha=0.6)
    ax.set_xticks(range(len(all_data)))
    ax.set_xticklabels(kcat_labels)
    ax.set_xlabel("Kcat")
    ax.set_ylabel(ylabel)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)


fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(6, 13))
plot_violin(ax1, [avg_conc_20, avg_conc_50, avg_conc_200], "Average cytosol conc ($\mu M$)")
plot_violin(ax2, [avg_phitot_20, avg_phitot_50, avg_phitot_200], "Average $\phi_{tot}$ per spine \n (# molecules)")
plot_violin(ax3, [sum_phitot_20, sum_phitot_50, sum_phitot_200], "Total $\phi_{tot}$ over spines \n (# molecules)")
plt.tight_layout()
plt.savefig("conc_violin.png", dpi=150)
plt.show()

last_conc = {20.0: [], 50.0: [], 200.0: []}
last_avg_phitot = {20.0: [], 50.0: [], 200.0: []}
last_sum_phitot = {20.0: [], 50.0: [], 200.0: []}
for kcat in [20.0, 50.0, 200.0]:
   for trials in range(0, 20):
       last_conc[kcat].append(get_conc(trials, 1.0, kcat, last=True))
       mean_pt, sum_pt = get_phitot(trials, 1.0, kcat, last=True)
       last_avg_phitot[kcat].append(mean_pt)
       last_sum_phitot[kcat].append(sum_pt)

fig2, (bx1, bx2, bx3) = plt.subplots(3, 1, figsize=(6, 13))
plot_violin(bx1, list(last_conc.values()), r"Final cytosol conc ($\mu M$)")
plot_violin(bx2, list(last_avg_phitot.values()), "Final average $\\phi_{tot}$ per spine \n (# molecules)")
plot_violin(bx3, list(last_sum_phitot.values()), "Final total $\\phi_{tot}$ over spines \n (# molecules)")
plt.tight_layout()
plt.savefig("conc_violin_last.png", dpi=150)
plt.show()
