import pandas as pd
import xml.etree.ElementTree as ET
import os
import readXML
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
import matplotlib.patches as patches
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
sns.set_context("poster")
Length = 50e-6
diffL = 20e-9

# ---------------------------------------------------------------------------
# Cache for panels D-F. The raw *membrane.xml files (~15 MB each) are NOT in
# the repository. The first time extract_heat_data runs on raw data, the
# result is stored in ./xml_cache/*.pkl.gz; later runs read only the cache.
# Delete xml_cache/ to recompute from the raw simulation output.
# ---------------------------------------------------------------------------
import gzip, pickle, functools
CACHE_DIR = "xml_cache"
def cached(func):
    @functools.wraps(func)
    def wrapper(*args):
        key = func.__name__ + "_" + "_".join(str(a) for a in args)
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

@cached
def extract_heat_data(bfreq, trial, kcat):
  directory = "./"
  tag_string = "NstimL_10.0_kcat_enz_tiam_" + str(kcat) + "_spine_spacing_30.0_spacing_1.0_bfreq_" + str(bfreq) + "_coactive_1.0_mixed_True_trial_" + str(trial)
  filename = tag_string + "membrane.xml"
  chemTimes = pd.read_csv(directory + "/" + tag_string + "chemTimes.csv")
  df = pd.DataFrame()
  chemTimes = chemTimes["time"]
  print(chemTimes)
  for root, dirs, files in os.walk(directory):
        tree = ET.parse(directory + "/" + filename)
        sum_anX,max_an_yX,an_yX=readXML.plotXML(filename,[tree])
  time = []
  x = []
  value = []
  x_low = int(10e-6/diffL)
  x_high = int(40e-6/diffL)
  x_axis = np.arange(0, Length * 1e6, diffL * 1e6)
  for t_in in range(len(chemTimes)):
      for x_in in range(x_low, x_high):
          time.append(round(chemTimes.iloc[t_in],1))
          x.append(round(x_axis[x_in],2))
          if an_yX[t_in][x_in] > 1e-2:
              value.append(an_yX[t_in][x_in])
          else:    
              value.append(np.nan)
  df["Time (s)"] = time
  df["x"] = x
  df["value"] = value
  print(df)
  return df


def plot_data(ax, bfreq, trial, kcat):
  data = extract_heat_data(bfreq, trial, kcat)
  res = data.pivot(index = "Time (s)", columns = "x", values = "value")
  yticks_time = [0, 50, 100, 150]
  yticks = np.asarray(yticks_time) / 0.2
  xticks_x = np.asarray([10, 25, 40])
  xticks = (xticks_x * 1e-6 - 10e-6) / (diffL)
  cax = inset_axes(ax, width="3%", height="100%", loc='center left',
                    bbox_to_anchor=(1.02, 0., 1, 1), bbox_transform=ax.transAxes, borderpad=0)
  sns.heatmap(res, ax = ax, cmap = 'cividis', cbar = True, cbar_ax = cax, yticklabels = yticks_time, xticklabels = xticks_x, vmin = 0, vmax = 125)
  ax.set_xticks(xticks)
  ax.set_yticks(yticks)
  ax.set_yticklabels(yticks_time)
  ax.set_xticklabels(xticks_x, rotation=0, ha='center')
  NCx_start = int(0e-6/diffL)
  NCx_end = int(30e-6 / diffL)
  Cx_start = int(15e-6/diffL)
  Cx_end = int(10e-6 / diffL)
  ax.plot([0, int(30e-6/diffL)], [0, 0])
  rect1 = patches.Rectangle((NCx_start, 0), NCx_end, 40, linewidth=1, edgecolor='r', facecolor='orange')
  rect2 = patches.Rectangle((Cx_start, 0), Cx_end, 40, linewidth=1, edgecolor='r', facecolor='blue')
  ax.add_patch(rect1)
  ax.add_patch(rect2)
  ax.invert_yaxis()
"""
bfreq_list = [1.0]
kcat_list = [20.0, 50.0]
trial_list = [0]
fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2,2)
axes = [ax1, ax2]
for kcat in range(len(kcat_list)):
   plot_data(axes[kcat], bfreq_list[0], trial_list[0], kcat_list[kcat])
bfreq_list = [2.0]
axes = [ax3, ax4]
for kcat in range(len(kcat_list)):
   plot_data(axes[kcat], bfreq_list[0], trial_list[0], kcat_list[kcat])
plt.show()
"""
        
