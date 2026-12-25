import extract_Emin
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.patches as patches
from scipy.signal import savgol_filter
sns.set_context("poster")

phi_entire_list = [500.0, 1000.0, 1500.0, 2000.0]
khat_list = [40.0, 50.0, 60.0, 70.0, 80.0, 100.0, 110.0, 120.0]
kagg_list = [-40.0, -50.0, -60.0, -70.0, -80.0, -100.0, -110.0, -120.0]


def isLow(data, field):
    non_nans = [x for x in data[field] if not np.isnan(x)]
    if non_nans[0] > np.nanmin(data[field]) + 0.5 and non_nans[-1] > np.nanmin(data[field]) + 0.5:
        flag, val = True, np.nanmin(data[field])
    else:
        flag, val = False, np.nanmin(data[field])
    return flag, val


def find_diff(data):
    flagLow, valLow = isLow(data, "lowEnergy")
    flagHigh, valHigh = isLow(data, "highEnergy")
    diff = valHigh - valLow
    return flagLow, flagHigh, diff, data["lowEnergy"], data["highEnergy"]


def smoothen(x, y, window):
    x_new = []
    y_new = []
    for i in range(len(y)):
        if np.isnan(y[i]) == False:
            x_new.append(x[i])
            y_new.append(y[i])
    valHigh = np.convolve(y, np.ones(window) / window, mode='valid')
    return valHigh


def add_point(coord, color, axis):
    circle = patches.Circle(
        (coord[0], coord[1]),
        radius=0.2,
        fill=True,
        edgecolor=color,
        linewidth=2.5,
        transform=axis.transData  # critical — binds to inset's data coords
    )
    axis.add_patch(circle)


def plot_heat(axis_heat, axis_plot, select_pe, khat_select, kagg_select, line_plots):
    diff_list = []
    khat_save = []
    kagg_save = []
    lowFlag_save = []
    highFlag_save = []
    samplesL = []
    samplesH = []
    samplesM = []
    samplesL_phitot = []
    samplesM_phitot = []
    samplesH_phitot = []

    for khat in khat_list:
        for kagg in kagg_list:
            file = "./change_k/mu-4.5_probability_" + str(kagg) + "_" + str(select_pe) + "_" + str(khat) + ".csv"
            df = pd.read_csv(file)
            flagLow, flagHigh, diff, valLow, valHigh = find_diff(df)

            lowFlag_save.append(1 if flagLow else 0)
            highFlag_save.append(1 if flagHigh else 0)

            if kagg == kagg_select[0] and khat == khat_select[0]:
                x = df["phitot"]
                valHigh = savgol_filter(valHigh, window_length = 3, polyorder = 2)
                samplesL.append(valHigh)
                samplesL_phitot.append(x)
                valLow = savgol_filter(valLow, window_length = 3, polyorder = 2)
                samplesL.append(valLow)
            if kagg == kagg_select[1] and khat == khat_select[1]:
                x = df["phitot"]
                valHigh = savgol_filter(valHigh, window_length = 3, polyorder = 2)
                samplesM.append(valHigh)
                samplesM_phitot.append(x)
                valLow = savgol_filter(valLow, window_length = 3, polyorder = 2)
                samplesM.append(valLow)
            if kagg == kagg_select[2] and khat == khat_select[2]:
                x = df["phitot"]
                valHigh = savgol_filter(valHigh, window_length = 3, polyorder = 2)
                samplesH.append(valHigh)
                samplesH_phitot.append(x)
                valLow = savgol_filter(valLow, window_length = 3, polyorder = 2)
                samplesH.append(valLow)

            diff_list.append(diff)
            khat_save.append(khat)
            kagg_save.append(kagg)

    df = pd.DataFrame()
    df["kagg"] = kagg_save
    df["khat"] = khat_save
    df["diff"] = diff_list
    df["lowFlag"] = lowFlag_save
    df["highFlag"] = highFlag_save
    df["phase"] = np.asarray(lowFlag_save) - np.asarray(highFlag_save)
    
    if line_plots  == True:
       axis_plot.spines[['top', 'bottom', 'left', 'right']].set_visible(False)
       axis_plot.set_xticks([])
       axis_plot.set_yticks([])
       axis_plot.yaxis.set_label_position('left')
       axis_plot.set_ylabel("$10^{3} * K_{B}T$")
       axis_plot.yaxis.set_label_coords(-0.15, 0.5)
       axis_plot.set_xlabel("$\phi_{tot}$")
       axin1 = axis_plot.inset_axes([0.0, 0.96, 0.75, 0.30], transform=axis_plot.transData)
       axin2 = axis_plot.inset_axes([0.0, 0.48, 0.75, 0.30], transform=axis_plot.transData)
       axin3 = axis_plot.inset_axes([0.0, 0.00, 0.75, 0.30], transform=axis_plot.transData)

       axin1.plot(samplesL_phitot[0], np.asarray(samplesL[0])/1e3, "magenta", label = "(" + str(khat_select[0]) + ", " + str(kagg_select[0]) + ")")
       axin1.plot(samplesL_phitot[0], np.asarray(samplesL[1])/1e3, "b", linestyle="-.")
       axin1.set_ylim(np.nanmin(samplesL[0])/1e3 - 2, 2)

       axin2.plot(samplesM_phitot[0], np.asarray(samplesM[0])/1e3, "magenta", label = "(" + str(khat_select[1]) + ", " + str(kagg_select[1]) + ")")
       axin2.plot(samplesM_phitot[0], np.asarray(samplesM[1])/1e3, "b", linestyle="-.")
       axin2.set_ylim(np.nanmin(samplesM[0])/1e3, 1)

       axin3.plot(samplesH_phitot[0], np.asarray(samplesH[0])/1e3, "magenta", label = "(" + str(khat_select[2]) + ", " + str(kagg_select[2]) + ")")
       axin3.plot(samplesH_phitot[0], np.asarray(samplesH[1])/1e3, "b", linestyle="-.")
       axin3.set_ylim(np.nanmin(samplesH[1])/1e3 - 0.5, 0.5)
       for axin in [axin1, axin2, axin3]:
          axin.spines[['top', 'right']].set_visible(False)
          axin.spines['left'].set_visible(True)
          axin.yaxis.tick_left()
          axin.yaxis.set_label_position('left')
          if axin != axin3:
            axin.set_xticks([])

    res = df.pivot(index="kagg", columns="khat", values="phase")
    sns.heatmap(res, ax=axis_heat, annot = False, xticklabels=True, yticklabels=True, cmap="cividis", cbar=False)
    axis_heat.set_ylabel("$K_{agg}$")
    axis_heat.set_xlabel("$\hat{k}$")
    #add_point([7.5, 2.5], "red", axis_heat)
    """
    point00 = (abs(khat_select[0]) - 40.0)/10 + 0.5
    point01 = (120.0 - abs(kagg_select[0]))/10 - 0.5
    add_point([point00, point01], "green", axis_heat)
    point10 = (abs(khat_select[1]) - 40.0)/10 + 0.5
    point11 = (120.0 - abs(kagg_select[1]))/10 - 0.5
    print(khat_select[1], kagg_select[1])
    print("Adding point: ", point10, point11)
    add_point([point10, point11], "k", axis_heat)
    point20 = (abs(khat_select[2]) - 40.0)/10 + 0.5
    point21 = (120.0 - abs(kagg_select[2]))/10 - 0.5
    add_point([point20, point21], "r", axis_heat)
    """
    df.to_csv("./data.csv")


