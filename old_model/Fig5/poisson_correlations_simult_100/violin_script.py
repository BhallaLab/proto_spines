import numpy as np
import h5py
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import pandas as pd
import seaborn as sns
from scipy import stats
from decimal import Decimal
sns.set_context("poster")

# darker orange for NC significance ladders so the text reads clearly
NC_LADDER_COLOR = "#b35400"

def format_e(n):
    s =  "{:.2E}".format(Decimal(str(n)))
    return repr(s)


def pValue_cat(p_value, significance_level = 0.05):
    if p_value > significance_level:
         text = 'n.s'
    if p_value < 0.05 and p_value > 0.01:
         text = '*'
    if p_value < 0.01 and p_value > 0.001:
         text = '* *'
    if p_value < 0.001:
         text = '* * *'
    return text, p_value


def draw_significance_bracket(axis, x1, x2, y_pos, text, color, fontsize=14, below=False):
    if below:
        # y_pos is in axes fraction (e.g. -0.20 = 20% below axis bottom).
        # x stays in data coords so the bracket aligns with the violins.
        from matplotlib.transforms import blended_transform_factory
        trans = blended_transform_factory(axis.transData, axis.transAxes)
        tick_frac = 0.03
        axis.plot([x1, x1, x2, x2],
                  [y_pos + tick_frac, y_pos, y_pos, y_pos + tick_frac],
                  color=color, lw=1.5, transform=trans, clip_on=False)
        axis.text(0.5 * (x1 + x2), y_pos - tick_frac * 1.1, text,
                  color=color, fontsize=fontsize, ha='center', va='top',
                  transform=trans, clip_on=False)
    else:
        y_range = axis.get_ylim()[1] - axis.get_ylim()[0]
        tick_h = 0.03 * y_range
        axis.plot([x1, x1, x2, x2], [y_pos, y_pos + tick_h, y_pos + tick_h, y_pos],
                  color=color, lw=1.5)
        axis.text(0.5 * (x1 + x2), y_pos + tick_h * 1.1, text,
                  color=color, fontsize=fontsize, ha='center', va='bottom')


def feature_compare_single_kcat(feature1, feature2, axis, x1, x2, y_pos, color, below=False):
       diff = np.asarray(feature1, dtype=float) - np.asarray(feature2, dtype=float)
       diff = diff[~np.isnan(diff)]
       if np.allclose(diff, 0.0):
           # Wilcoxon is undefined when all paired differences are zero
           # (identical distributions): no difference -> p = 1 (n.s.)
           p = 1.0
       else:
           p = stats.wilcoxon(feature1, feature2).pvalue
       print(p)
       pValue, value = pValue_cat(p, significance_level = 0.05)
       label = "[" + pValue + "] \n (" + str(format_e(value)) + ")"
       draw_significance_bracket(axis, x1, x2, y_pos, label, color, below=below)
       

def violin_split(list1, list2, var1, var2, group_name, parameter):
    arranged_list = []
    arranged_var = []
    arranged_group = []
    df = pd.DataFrame()
    for l1 in range(len(list1)):
        if list1[l1] > 0.01:
           arranged_list.append(list1[l1])
        else:
           arranged_list.append(np.nan)
        arranged_var.append(var1)
        arranged_group.append(group_name)
    for l2 in range(len(list2)):
        if list2[l2] > 0.01:
           arranged_list.append(list2[l2])
        else:
           arranged_list.append(np.nan)
        arranged_var.append(var2)
        arranged_group.append(group_name)
    df[parameter] = arranged_list
    df["Region"] = arranged_var
    df["kcat"] = arranged_group
    return df



def extract_data_life(data, kcat, bfreq, trials):
    with h5py.File(data, "r") as f:
        life_list_C = []
        life_list_NC = []
        for trial in trials:
            c_life = f["Freq_" + str(bfreq) + "_Kcat_" + str(kcat) + "_trial_" + str(trial) + "_C"][()]
            nc_life = f["Freq_" + str(bfreq) + "_Kcat_" + str(kcat) + "_trial_" + str(trial) + "_NC"][()]
            life_list_C.append(c_life)
            life_list_NC.append(nc_life)
    return life_list_C, life_list_NC      

def extract_data_life_BG(data, kcat, bfreq, trials):
    data = "../simult_bg_only/" + data
    with h5py.File(data, "r") as f:
        life_list_C = []
        life_list_NC = []
        for trial in trials:
            c_life = f["BGFreq_" + str(bfreq) + "_Kcat_" + str(kcat) + "_trial_" + str(trial) + "_C"][()]
            nc_life = f["BGFreq_" + str(bfreq) + "_Kcat_" + str(kcat) + "_trial_" + str(trial) + "_NC"][()]
            life_list_C.append(c_life)
            life_list_NC.append(nc_life)
    print("BG data: C", life_list_C)
    print("BG data: NC", life_list_NC)
    return life_list_C, life_list_NC      

def extract_data(data, kcat, bfreq):
    with h5py.File(data, "r") as f:
        life_list_C = []
        life_list_NC = []
        
        data_c = f["Freq_" + str(bfreq) + "_Kcat_" + str(kcat) + "C"][()]
        data_nc = f["Freq_" + str(bfreq) + "_Kcat_" + str(kcat) + "NC"][()]
    return data_c, data_nc 

def cross_kcat_sig(feature1_list, feature2_list, kcat_list, axis, y_pos_c, y_pos_nc):
    for i in range(len(feature1_list) - 1):
         x_pos1 = kcat_list.index(kcat_list[i])
         x_pos2 = kcat_list.index(kcat_list[i + 1])
         # C occupies the left half of each split violin (-0.2 offset)
         feature_compare_single_kcat(feature1_list[i], feature1_list[i + 1], axis, x_pos1 - 0.2, x_pos2 - 0.2, y_pos_c, "b")
         # NC occupies the right half (+0.2 offset)
         feature_compare_single_kcat(feature2_list[i], feature2_list[i + 1], axis, x_pos1 + 0.2, x_pos2 + 0.2, y_pos_nc, NC_LADDER_COLOR)


def draw_cross_kcat_ladder(axis, feature_list, kcat_list, x_line, y_positions, color='b', fontsize=14,
                            tick_half_width=0.25, side='left'):
    """Vertical significance ladder: one vertical line at x=x_line spanning
    y_positions[0] (bottom) to y_positions[-1] (top), with a horizontal tick at
    each y in y_positions labeled with its kcat value. The Wilcoxon result for
    feature_list[i] vs feature_list[i+1] is written between consecutive ticks
    (bottom-middle, middle-top, ...).
    side='left' sits to the left of the violins: ticks point rightwards (into
    the plot) and kcat labels sit outboard, to the left of the spine.
    side='right' mirrors this on the other side of the violins.
    """
    axis.plot([x_line, x_line], [y_positions[0], y_positions[-1]], color=color, lw=1.5, clip_on=False)
    tick_sign = 1 if side == 'left' else -1
    if side == 'left':
        label_x, label_ha = x_line - 0.05, 'right'
        text_x, text_ha = x_line + 0.05, 'left'
    else:
        label_x, label_ha = x_line + 0.05, 'left'
        text_x, text_ha = x_line - 0.05, 'right'

    for y, kcat in zip(y_positions, kcat_list):
        # tick only extends toward the plot, not outboard, to save space
        axis.plot([x_line, x_line + tick_sign * tick_half_width], [y, y], color=color, lw=1.5, clip_on=False)
        axis.text(label_x, y, str(kcat), color=color, fontsize=fontsize * 0.8,
                   ha=label_ha, va='center', clip_on=False)

    for i in range(len(y_positions) - 1):
        sig = stats.wilcoxon(feature_list[i], feature_list[i + 1])
        pValue, value = pValue_cat(sig.pvalue)
        label = "[" + pValue + "] (" + str(format_e(value)) + ")"
        y_mid = 0.5 * (y_positions[i] + y_positions[i + 1])
        axis.text(text_x, y_mid, label, color=color, fontsize=fontsize,
                   ha=text_ha, va='center', clip_on=False)




def make_life_violin(axis, data, kcat_list, bfreq, trials, property_name, ylim, ypos):
    # ypos = [within_kcat_y, ladder_bottom, ladder_middle, ladder_top]
    # Cross-kcat significance (20 vs 50, 50 vs 200) is drawn as vertical
    # ladders: C on the left of the violins, NC mirrored on the right, both
    # sharing the same y-heights and both inside the axis's own x-range.
    name = property_name
    c_data_combined_kcat = []
    nc_data_combined_kcat = []
    combined_df = None

    for kcat in kcat_list:
        c_distribution, nc_distribution = extract_data_life(data, kcat, bfreq, trials)
        c_data_combined_kcat.append(c_distribution)
        nc_data_combined_kcat.append(nc_distribution)
        df_violin = violin_split(c_distribution, nc_distribution, "C", "NC", str(kcat), name)
        combined_df = df_violin if combined_df is None else pd.concat([combined_df, df_violin], ignore_index=True)

    axis = sns.violinplot(x="kcat", y=name, hue="Region", data=combined_df, split=True, ax=axis, inner="quart", legend=False, width=0.95)
    axis.set_ylim(ylim[0], ylim[1])

    for kcat in kcat_list:
        x_pos = kcat_list.index(kcat)
        feature_compare_single_kcat(c_data_combined_kcat[x_pos], nc_data_combined_kcat[x_pos], axis, x_pos - 0.2, x_pos + 0.2, ypos[0], "m", below=True)

    # C cross-kcat: vertical ladder to the left of the violins
    # NC cross-kcat: mirrored vertical ladder to the right of the violins
    # both inside the axis's own x-range (no reliance on drawing past the spine).
    # Margins are tight and the ladders sit close to the violins so the wider
    # violins (width=0.95) fill up the freed horizontal space.
    left_xlim, right_xlim = axis.get_xlim()
    axis.set_xlim(left_xlim - 0.6, right_xlim + 0.7)
    draw_cross_kcat_ladder(axis, c_data_combined_kcat, kcat_list, left_xlim - 0.35, ypos[1:4], color="b", side='left')
    draw_cross_kcat_ladder(axis, nc_data_combined_kcat, kcat_list, right_xlim + 0.45, ypos[1:4], color=NC_LADDER_COLOR, side='right')

def compare_life_violin_BG(axis, data, kcat_list, bfreq, trials, property_name, ylim, ypos):
    # ypos = [within_kcat_y, cross_kcat_C_y, cross_kcat_NC_y]
    name = property_name
    c_data_combined_kcat = []
    nc_data_combined_kcat = []
    combined_df = None
    count = 0   
    for kcat in kcat_list:
        if count == 0:
            print("Calling BG data")
            c_distribution, nc_distribution = extract_data_life_BG(data, kcat, bfreq, trials)
        else:
            c_distribution, nc_distribution = extract_data_life(data, kcat, bfreq, trials)
        count += 1
        c_data_combined_kcat.append(c_distribution)
        nc_data_combined_kcat.append(nc_distribution)
        if count == 0:
           group_name = "BG"
        else:
           group_name = str(kcat)
        df_violin = violin_split(c_distribution, nc_distribution, "C", "NC", group_name, name)
        combined_df = df_violin if combined_df is None else pd.concat([combined_df, df_violin], ignore_index=True)
    print("Combined: ", combined_df)
    combined_df.to_csv("./combined.csv")
    axis = sns.violinplot(x="kcat", y=name, hue="Region", data=combined_df, split=True, ax=axis, inner="quart")
    effective_top = max(ylim[1], ypos[2] * 1.15)
    axis.set_ylim(ylim[0], effective_top)

    for kcat in kcat_list:
        x_pos = kcat_list.index(kcat)
        feature_compare_single_kcat(c_data_combined_kcat[x_pos], nc_data_combined_kcat[x_pos], axis, x_pos - 0.2, x_pos + 0.2, ypos[0], "m", below=True)
    cross_kcat_sig(c_data_combined_kcat, nc_data_combined_kcat, kcat_list, axis, ypos[1], ypos[2])

def make_BG_and_kcat_life_violin(axis, csv_path, hdf5_path, kcat, bfreq, trials, ylim, ypos):
    """Panel E: BG (onlyBG.csv) and a single kcat (life_data.hdf5) as two split
    violins side by side on one shared axis.
    Left  - onlyBG.csv: sync_life vs out_sync_life (paired, n=10)
    Right - life_data.hdf5: C vs NC for a single kcat (paired by trial)
    Both sources are similar in magnitude, so one shared y-axis is fine here
    (pass ylim covering both ranges).
    split=True needs exactly two hue levels total, so both groups reuse the
    same "cond1"/"cond2" hue (cond1 = first list = blue, cond2 = second list
    = orange); the legend spells out what that means for each source.
    """
    bg_df = pd.read_csv(csv_path)
    sync_life = bg_df["sync_life"].to_numpy()
    out_sync_life = bg_df["out_sync_life"].to_numpy()
    c_life, nc_life = extract_data_life(hdf5_path, kcat, bfreq, trials)

    df_bg = violin_split(sync_life, out_sync_life, "C", "NC", "BG", "Life time")
    df_kcat = violin_split(c_life, nc_life, "C", "NC", str(kcat), "Life time")
    #combined_df = pd.concat([df_bg, df_kcat], ignore_index=True)
    combined_df = df_bg

    sns.violinplot(x="kcat", y="Life time", hue="Region", data=combined_df, split=True, ax=axis,
                   inner="quart", legend=False)
    axis.set_ylim(*ylim)
    axis.set_xlabel("")

    palette = sns.color_palette()
    handles = [mpatches.Patch(color=palette[0], label="C"),
               mpatches.Patch(color=palette[1], label="NC")]
    axis.legend(handles=handles, frameon=False, loc='upper left', fontsize=9, title="")

    feature_compare_single_kcat(sync_life, out_sync_life, axis, -0.2, 0.2, ypos[0], "m", below=True)
    #feature_compare_single_kcat(c_life, nc_life, axis, 1 - 0.2, 1 + 0.2, ypos[1], "m", below=True)


def make_density_violin(axis, data, kcat_list, bfreq, trials, property_name, ylim, ypos):
    # ypos = [within_kcat_y, ladder_bottom, ladder_middle, ladder_top]
    # Cross-kcat significance (20 vs 50, 50 vs 200) is drawn as vertical
    # ladders: C on the left of the violins, NC mirrored on the right, both
    # sharing the same y-heights and both inside the axis's own x-range.
    name = property_name
    c_data_combined_kcat = []
    nc_data_combined_kcat = []
    combined_df = None

    for kcat in kcat_list:
        c_distribution, nc_distribution = extract_data(data, kcat, bfreq)
        c_data_combined_kcat.append(c_distribution)
        nc_data_combined_kcat.append(nc_distribution)
        df_violin = violin_split(c_distribution, nc_distribution, "C", "NC", str(kcat), name)
        combined_df = df_violin if combined_df is None else pd.concat([combined_df, df_violin], ignore_index=True)

    axis = sns.violinplot(x="kcat", y=name, hue="Region", data=combined_df, split=True, ax=axis, inner="quart", legend=False, width=0.95)
    axis.set_ylim(ylim[0], ylim[1])

    for kcat in kcat_list:
        x_pos = kcat_list.index(kcat)
        feature_compare_single_kcat(c_data_combined_kcat[x_pos], nc_data_combined_kcat[x_pos], axis, x_pos - 0.2, x_pos + 0.2, ypos[0], "m", below=True)

    # C cross-kcat: vertical ladder to the left of the violins
    # NC cross-kcat: mirrored vertical ladder to the right of the violins
    # both inside the axis's own x-range (no reliance on drawing past the spine).
    # Margins are tight and the ladders sit close to the violins so the wider
    # violins (width=0.95) fill up the freed horizontal space.
    left_xlim, right_xlim = axis.get_xlim()
    axis.set_xlim(left_xlim - 0.6, right_xlim + 0.7)
    draw_cross_kcat_ladder(axis, c_data_combined_kcat, kcat_list, left_xlim - 0.35, ypos[1:4], color="b", side='left')
    draw_cross_kcat_ladder(axis, nc_data_combined_kcat, kcat_list, right_xlim + 0.45, ypos[1:4], color=NC_LADDER_COLOR, side='right')




