# Supplementary Figure 7: size of membrane protrusions in published images

```bash
cd SuppFig7_exp_protrusions
python3 protrusion_figure.py --prevost input_U2OS_prevost_24s.png \
                             --mancinelli input_Neuron_mancinelli_SEM.png
# -> SuppFig7_width_exp.png   (use -o <file> for another name)
```

The script traces the cell edge in each image, fits a baseline between the feet of the bump and
reports its height, full width at half height and base width.

* `input_U2OS_prevost_24s.png`: IRSp53-GFP in a U2OS cell, crop of a figure from Prévost et al. 2015.
* `input_Neuron_mancinelli_SEM.png`: SEM of a dendrite, crop of Fig. S1A (panel 1) from Mancinelli et al. 2021.

These two inputs are crops of published third-party figures. Check that redistributing them is
allowed before making this repository public, or replace them with instructions to download the
originals.

Needs numpy, scipy, matplotlib, pillow (scikit-image optional).
