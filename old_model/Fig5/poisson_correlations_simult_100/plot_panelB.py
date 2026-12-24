# Plot only panel B of all_plot.py: lifetime violin, background-only vs Kcat = 50
import matplotlib.pyplot as plt
import numpy as np
import violin_script as vs

life_data = "life_data.hdf5"
trials = np.arange(0, 15, 1)
bfreq = 1.0

fig, ax4 = plt.subplots(figsize=(8, 5))

vs.make_BG_and_kcat_life_violin(ax4, "onlyBG.csv", life_data, 50.0, bfreq, trials,
                                ylim=[0, 150], ypos=[-0.45, -0.45])
for text in ax4.get_legend().get_texts():
    text.set_fontsize(24)
ax4.legend(frameon=False, loc='center left', bbox_to_anchor=(1.02, 0.5))
ax4.set_ylabel("Life \n time (s)")
ax4.set_yticks([0, 50, 100])

ax4.spines['top'].set_visible(False)
ax4.spines['right'].set_visible(False)

ax4.text(-0.2, 1.1, 'B',
         horizontalalignment='left',
         verticalalignment='bottom',
         transform=ax4.transAxes)

plt.tight_layout()
plt.savefig("panelB.png", dpi=300, bbox_inches='tight')
plt.show()
