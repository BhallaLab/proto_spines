import pandas as pd
import shape
import os
import numpy as np
import matplotlib.pyplot as plt
import xml.etree.ElementTree as ET
import readXML
import seaborn as sns
sns.set_context("poster")

Length = 50e-6
Rad = 0.5e-6
volume_dend = np.pi * Rad**2 * Length
Na = 6.023e23
time_plot = 120.0

def make_tag(enz_kcat, tiam_conc, rac_conc, dimer_conc):
     tag_string = "NstimL_" + str(1.0) + "_nb_" + str(6) + "_kcat_" + str(enz_kcat) + "_tiam_" + str(tiam_conc) + "_freq_" + str(0.5) + "_rac_" + str(rac_conc)+ "_dimer_" + str(dimer_conc)
     return tag_string


tiam_conc_list = [0.0005, 0.001, 0.002, 0.004]
rac_conc_list = [0.0005, 0.001, 0.002, 0.004]
dimer_conc_list = [0.0005, 0.001, 0.002, 0.004]
enz_kcat_list = [50.0]

tiam_save = []
rac_save = []
dimer_save = []
size_save = []
height_save = []
Rac_conc_save = []
Tiam_conc_save = []
area_save = []

def extract_conc(field):
                xmlfilename = tag_string + field + ".xml"
                tree1 = ET.parse("./" + xmlfilename)
                tree = [tree1]
                sum_anX,max_an_yX,an_yX=readXML.plotXML(xmlfilename,tree)
                max_ = max(sum_anX)
                max_conc = 1e3 * max_ / (Na * volume_dend)
                return max_conc

# If the raw simulation output is present, recompute everything from it and write
# data.csv. Otherwise (e.g. the repository copy, which has no raw output) plot the
# saved data.csv.
RAW = os.path.isfile(make_tag(enz_kcat_list[0], tiam_conc_list[0], rac_conc_list[0], dimer_conc_list[0]) + "hmean.csv")
if not RAW:
    print("Raw simulation output not found: plotting the saved data.csv")

for enz_kcat in (enz_kcat_list if RAW else []):
    for tiam_conc in tiam_conc_list:
        for rac_conc in rac_conc_list:
            for dimer_conc in dimer_conc_list:
                tag_string = make_tag(enz_kcat, tiam_conc, rac_conc, dimer_conc)
                print(tag_string)
                ##if os.path.isfile(tag_string + "phi.csv"):
                ##    print("The file exists.")
                hmean = pd.read_csv(tag_string + "hmean.csv")
                theta = pd.read_csv(tag_string + "theta.csv")
                rp = pd.read_csv(tag_string + "rp.csv")
                print(len(rp))
                index_plot = int(time_plot / 0.6)
                print(index_plot)
                tiam_save.append(tiam_conc * 1e3)
                rac_save.append(rac_conc * 1e3)
                dimer_save.append(dimer_conc * 1e3)
                Rac_conc = extract_conc("Rac") 
                Tiam_conc = extract_conc("Tiam") 
                Rac_conc_save.append(Rac_conc)
                Tiam_conc_save.append(Tiam_conc)
                if len(rp) > index_plot:
                   hmean_plot = list(hmean.iloc[index_plot][1:])[0]
                   theta_plot = list(theta.iloc[index_plot][1:])[0]
                   rp_plot = list(rp.iloc[index_plot][1:])[0]
                   print(1/hmean_plot, theta_plot, rp_plot)
                   size = 2 * (1/hmean_plot + rp_plot) * np.sin(theta_plot)
                   size_save.append(size * 1e6)
                   area = np.pi * (1/hmean_plot)**2 * np.sin(theta_plot)
                   area_save.append(area * 1e12)
                   x, y = shape.get_shape([0], [theta_plot], [hmean_plot], [rp_plot])
                   print("Max height: ", max(y))
                   height_save.append(max(y))
                else:
                   size_save.append(np.nan) 
                   height_save.append(np.nan)
                   area_save.append(np.nan)
                                  
# Journal-style font sizes (figure is sized for a double-column width).
# readXML pulls in a "poster" seaborn context; reset it so ticks/lines are normal.
sns.set_context("paper")
plt.rcParams.update({
    "font.size": 12,
    "axes.titlesize": 12,
    "axes.labelsize": 12,
    "xtick.labelsize": 11,
    "ytick.labelsize": 11,
    "legend.fontsize": 11,
})

def make_heat(df, value, axis, vmin=None, vmax=None, cbar=True, cbar_label=None, cbar_ax=None):
    res = df.pivot(index="rac", columns="tiam", values=value)
    sns.heatmap(
        res,
        ax=axis,
        cmap="viridis",
        annot=True,
        fmt=".2f",
        annot_kws={"size": 9},
        linewidths=0.5,
        linecolor="white",
        vmin=vmin,
        vmax=vmax,
        cbar=cbar,
        cbar_ax=cbar_ax,
        cbar_kws={"label": cbar_label or value} if cbar else None,
    )
    axis.set_xlabel("Tiam (\u00b5M)")
    axis.set_ylabel("Rac (\u00b5M)")


if RAW:
    df = pd.DataFrame()
    df["tiam"] = tiam_save
    df["rac"] = rac_save
    df["dimer"] = dimer_save
    df["size"] = size_save
    df["area"] = area_save
    df["height"] = height_save
    df["Max_Rac_act"] = Rac_conc_save 
    df["Max_Tiam_act"] = Tiam_conc_save 
    df.to_csv("data.csv")
else:
    df = pd.read_csv("data.csv", index_col = 0)

# Heatmap of size / height (rac vs tiam), one column per IRSp53 (dimer) level.
# IRSp53 = 0.5 uM is excluded (no bump forms, so all values are NaN).
row_configs = [
    ("size", "Diameter", "Diameter (\u00b5m)"),
    ("height", "Height", "Height (\u00b5m)"),
    ("area", "Area", "Area (\u00b5m\u00b2)"),
]

dimer_vals = sorted(dv for dv in df["dimer"].unique() if dv != 0.5)
n_cols = len(dimer_vals)

# Extra narrow column holds the colorbars so all heatmaps have equal width.
fig, all_axes = plt.subplots(
    len(row_configs), n_cols + 1,
    figsize=(7.5, 2.4 * len(row_configs)),
    gridspec_kw={"width_ratios": [1] * n_cols + [0.06]},
    squeeze=False,
)
axes = all_axes[:, :n_cols]
cbar_axes = all_axes[:, n_cols]

for row, (value, row_label, cbar_label) in enumerate(row_configs):
    plot_df = df[df["dimer"].isin(dimer_vals)]
    vmin, vmax = plot_df[value].min(), plot_df[value].max()
    for col, dv in enumerate(dimer_vals):
        ax = axes[row, col]
        sub = plot_df[plot_df["dimer"] == dv]
        make_heat(sub, value, ax, vmin=vmin, vmax=vmax,
                  cbar=(col == n_cols - 1), cbar_label=cbar_label,
                  cbar_ax=cbar_axes[row] if col == n_cols - 1 else None)
        if row == 0:
            ax.set_title(f"IRSp53 = {dv:g} \u00b5M")
            # Panel letter (A, B, C, ...) for each column.
            ax.text(-0.12, 1.08, chr(ord("A") + col), transform=ax.transAxes,
                    fontsize=16, fontweight="bold", ha="right", va="bottom")
        if row < len(row_configs) - 1:
            ax.set_xlabel("")
        if col > 0:
            ax.set_ylabel("")
            ax.set_yticks([])
    axes[row, 0].annotate(
        row_label, xy=(-0.5, 0.5), xycoords="axes fraction",
        rotation=90, ha="center", va="center",
        fontsize=14, fontweight="bold", annotation_clip=False,
    )

plt.tight_layout()
plt.savefig("size_heatmap_by_dimer.png", dpi=300, bbox_inches="tight")
plt.show()
