import violin_script as vs
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
import heatPanel as hp
import sys
sys.path.insert(0, '../chemistry_min_spacing_L50')
import panelA as pA
import corr


fig = plt.figure(figsize=(18, 38))
spec = fig.add_gridspec(7, 4, height_ratios=[1.6, 1, 1, 1, 1, 1, 1])

ax0L = fig.add_subplot(spec[0, 0])
ax0R = fig.add_subplot(spec[0, 1:2])
ef_spec = spec[0, 3].subgridspec(2, 1, hspace=0.95)
ax4 = fig.add_subplot(ef_spec[0, 0])
ax5 = fig.add_subplot(ef_spec[1, 0])
ax1 = fig.add_subplot(spec[1, :])
ax2 = fig.add_subplot(spec[2, :])
ax3 = fig.add_subplot(spec[3, :])
ax6 = fig.add_subplot(spec[4, :])
ax7 = fig.add_subplot(spec[5, :])
ax8 = fig.add_subplot(spec[6, :])

axes = [ax1, ax2, ax3, ax4, ax5, ax6, ax7, ax8]

ax0R.text(-0.2, 1.1, 'A',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax0R.transAxes)

ax4.text(-0.2, 1.1, 'B',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax4.transAxes)
ax5.text(-0.2, 1.1, 'C',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax5.transAxes)
ax1.text(-0.08, 1.1, 'D',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax1.transAxes)
ax2.text(-0.08, 1.1, 'E',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax2.transAxes)
ax3.text(-0.08, 1.1, 'F',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax3.transAxes)
ax6.text(-0.08, 1.1, 'G',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax6.transAxes)
ax7.text(-0.08, 1.1, 'H',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax7.transAxes)
ax8.text(-0.08, 1.1, 'I',
        horizontalalignment='left',
        verticalalignment='bottom',
        transform=ax8.transAxes)

life_data = "life_data.hdf5"
density_data = "density_data.hdf5"
area_data = "area_data.hdf5"

kcat_list = [20.0, 50.0, 200.0]


trials = np.arange(0, 20, 1)
bfreq = 1.0



hp.plot_data(ax1, bfreq, 1, 20.0)
ax1.set_title("Kcat =  20.0")
#ax3.set_yticks([])
ax1.set_xlabel("x $\mu m$")

hp.plot_data(ax2, bfreq, 0, 50.0)
ax2.set_title("Kcat =  50.0")
ax2.set_xlabel("x $\mu m$")
#ax2.set_yticks([])

hp.plot_data(ax3, bfreq, 0, 200.0)
ax3.set_title("Kcat = 200.0")
ax3.set_xlabel("x $\mu m$")


for ax in axes:
   ax.spines['top'].set_visible(False)
   ax.spines['right'].set_visible(False)

panel_b_palette = sns.color_palette()

x_stim, x_bg, v_stim, v_bg = corr.collate_data(bfreq, 50.0, None)
corr.make_histogram(x_stim, x_bg, ax5, color1=panel_b_palette[0], color2=panel_b_palette[1])
ax5.set_xlabel("$\delta$ x ($\mu m$)")
ax5.set_ylabel("Count")
ax5.legend(frameon=False, loc='center left', bbox_to_anchor=(1.02, 0.5))

vs.make_BG_and_kcat_life_violin(ax4, "onlyBG.csv", life_data, 50.0, bfreq, trials,
                                 ylim=[0, 150], ypos=[-0.45, -0.45])
for text in ax4.get_legend().get_texts():
    text.set_fontsize(24)
ax4.legend(frameon=False, loc='center left', bbox_to_anchor=(1.02, 0.5))
ax4.set_ylabel("Life \n time (s)")
vs.make_life_violin(ax6, life_data, kcat_list, bfreq, trials, "Life time", ylim=[0, 135], ypos=[-0.35, 10.0, 50.0, 90.0])
print("Plotting density \n")
ax6.set_ylabel("Life \n time (s)")

vs.make_density_violin(ax7, density_data, kcat_list, bfreq, trials, "density", [0, 1.5], [-0.35, 0.1, 0.7, 1.35])
print("Plotting area \n")
ax7.set_ylabel("Density \n ($\mu m^{-1}$)")

vs.make_density_violin(ax8, area_data, kcat_list, bfreq, trials, "area", [0., 0.3], [-0.35, 0.02, 0.15, 0.27])
ax6.set_xlabel("")
ax7.set_xlabel("")
ax8.set_ylabel("Area \n ($\mu m^{2}$)")

ax8.xaxis.set_label_coords(0.5, -0.65)

pA.panelA(ax0R, 3, data_dir='../chemistry_min_spacing_L50/')
ax0L.axis('off')

plt.subplots_adjust(left=None, bottom=0.07, right=None, top=0.975, wspace=0.5, hspace=0.7)

ax6.get_legend().remove()
ax7.get_legend().remove()
ax8.get_legend().remove()

fig.savefig("SuppFig8_40Hz.png", dpi = 100)  # saved copy of the figure
plt.show()
