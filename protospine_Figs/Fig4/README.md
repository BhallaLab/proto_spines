# Figure 4: synaptic signalling model compared with experiments

The signalling chemistry that activates IRSp53 (glutamate → NMDA Ca →
CaMKII → Tiam1 → Rac → IRSp53), run in MOOSE as a jardesigner model, and
compared with experiments. There is no dome and no membrane mechanics in this
figure. The same kinetic model (`IRSp53_activation.g`) drives Fig 5.

## Build the figure from the stored data

```bash
python3 plot_fig4.py             # data/, exp/ -> Fig4.png; prints RMSD and p for each panel
python3 plot_translocation.py    # optional: the K_T fit for panel D -> Camui_translocation.png
python3 ../merge_schematics.py Fig4   # Fig4.png + schematic A -> Fig4_merge.png
```

`Fig4_merge.png` has the layout of the first submission's figure
(`old_model/Figures/Figure_4.svg`, rendered with Inkscape, so
`merge_schematics.py` needs `inkscape` on the path): the schematic A across
the top, the B plot (at 85%) in its lower right, then C–F as in `Fig4.png`.

A few seconds; MOOSE is not needed to plot.

## Regenerate the data

```bash
python3 make_fig4_data.py        # the five runs -> data/fig4_*.csv (about 1 min, in parallel)
```

Needs MOOSE 4.0.0.dev20261008 with jardesigner (`moose` and
`jardesigner.jardesigner` importable). Options: `--only
Ca|CaMKII|CaMKII_spine|Rac|Rac_spine` (one run), `--model spatial` (the
spatial model `cell_model.json`, into `data/spatial/`; not used in the
figure), `--data DIR`.

| File | What |
|---|---|
| `make_fig4_data.py` | Builds the model, adds the stimulus, runs it; one CSV of time courses per run |
| `plot_fig4.py` | Draws the figure |
| `plot_translocation.py` | Fits the translocation rate K_T of panel D |
| `exp/` | Experimental curves digitised from the cited papers (from the first version) |
| `data/` | The stored runs (numbers rounded to 6 significant figures) |

## The model

| File | What |
|---|---|
| `cell_model_1vox.json` | Fig 4. Ball-and-stick cell: passive 10 µm soma; 10 × 1 µm dendrite as one compartment with glu and NMDA receptors and a Ca_conc pool, and the kinetic model as one chemical voxel. An adaptor makes the chemical Ca follow Ca_conc. |
| `cell_model.json` | The spatial version: the dendrite in 50 compartments and voxels of 0.2 µm. For Fig 5. |
| `IRSp53_activation.g` | The kinetic model (also in `../Fig5`). |
| `acc49_IR_v4_high_RT.g` | The first version's kinetic model, from which `IRSp53_activation.g` was made; kept for reference. |
| `prot_wt.xml` | Molecular weights, from which the diffusion constants were computed; kept for reference. |

The current model is `IRSp53_activation.g`. This is equivalent to 
`acc49_IR_v4_high_RT.g` with some parameter changes more applicable to dendrite
shafts rather than spine head, as follows. Additionally the reactions are now
organized into groups representing the key signaling pathways.
Groups are: CaMKII_gr with PP1_active, CaM_gr with Ca, IRSp53_gr.

The cytosolic active form of IRSp53 is renamed from cytosol to IRSp53_active 
and IRSp53_dimer is renamed to IRSp53_inactive; 

Two GTP-hydrolyzing steps Rac_Rev_Reac (Kf 0.5) and Tiam_Rev_Reac (Kf 1.0)
have been made one-way; the Metab reactions are off; 

Since we've shifted to dendritic shaft levels, we now have both PP2A and PP1
to act on CaMKII phospho-forms. To represent this,
the five PP1 dephosphorylations of CaMKII have had their kcat raised by 5x,
and the Km kept as is. Both CaM off-rates of CaMKII have been raised 5x 
so that now active CaMKII decays with tau ~15 s, against ~96 s before; 

The model now incorporates the diffusion constants (the rule is in the
file's header). 

`make_fig4_data.py` adds the initial active and inactive
IRSp53 and the glutamate input. Glutamate is released 0.5 µm
above the middle of the dendrite and reaches it with the analytical 3-D
diffusion profile of the paper (Eq. S36). In the single-voxel model the
compartment gets the glutamate time course directly under the release site.

| Run | Panel | Stimulus |
|---|---|---|
| `Ca` | C | 1 pulse (8000 molecules), 3 s |
| `CaMKII_spine` | D | 45 pulses at 0.5 Hz (32000 molecules each), 250 s; NMDA Gbar ×6.65 for a 10 µM Ca peak |
| `Rac_spine` | E | 30 pulses at 0.5 Hz, 540 s, first pulse at 15 s, after 1000 s without input; NMDA Gbar ×6.65 (10 µM Ca) and PP1 kcat ÷5 on CaMKII |
| `Rac` | F | as `Rac_spine` with the dendritic NMDA Gbar and PP1 (the model's conditions) |
| `CaMKII` | (not plotted) | as `CaMKII_spine` with the dendritic NMDA Gbar (1.6 µM Ca peak) |

## Panels

| Panel | What | RMSD, p |
|---|---|---|
| A | Reaction block diagram (schematic) | empty in Fig4.png; added in Fig4_merge.png |
| B | Glutamate at the dendrite vs release height (Eq. S36) vs AMPAR current | 0.12, 1.1e-2 |
| C | Calcium after one release vs experiment | 0.31, 2.1e-4 |
| D | Camui-α signal, 45 pulses at 0.5 Hz, vs experiment (Otmakhov et al., PLoS ONE 2015) | 0.06, 2.2e-9 |
| E | Rac1-GTP in a spine, 30 pulses at 0.5 Hz, vs experiment (Hedrick et al., Nature 2016, Fig 1d) | 0.28, 3.2e-2 |
| F | Activated IRSp53 in the dendrite (simulation only): the prediction for the model's conditions | |

All curves are normalised: (x − min)/(max − min) for the simulations, x/max
for the calcium experiment. Times are from the first glutamate pulse. RMSD and
the Pearson p-value are computed as in the paper code. The experimental
curves are digitised from the cited papers (`exp/`).

### Panel E: Rac in a spine

The Rac data (`exp/collated_Rac_error.csv`, from the paper repository,
digitised from Hedrick et al. 2016 Fig 1d, where the time axis is compressed)
are from single spines. Two spine differences from the dendrite are put in
the `Rac_spine` run: Ca reaches ~10 µM during the train (the NMDA scaling of
panel D), and CaMKII translocated to the PSD sees less dephosphorylation (the
five PP1 dephosphorylations of CaMKII at kcat ÷5, Km kept, on top of the .g
file). The dendritic model (`Rac`) loses Rac-GTP within ~1 min of the train
(p 0.96); the ÷5 PP1 keeps CaM-bound CaMKII and so Rac-GTP up for minutes,
and is what fits; 10 µM Ca alone does not (p 0.86). Tests, to 525 s: PP1 ÷5
alone RMSD 0.31, p 3.9e-2; both 0.29, 3.8e-2. With PP1 ÷5 resting active
CaMKII rises from 0 to ~7% over ~1000 s, so the Rac runs start with 1000 s
without input. The simulated Rac peaks at the end of the train (60 s), the
data at ~90–120 s.

### Panel D: a special case

The panel D experiment differs from the main model in three ways, so it is
modelled separately:

1. **Spine Ca.** It was done in spines, where Ca reaches about 10 µM. The
   `CaMKII_spine` run scales the NMDA conductance by 6.65 for a 10 µM peak
   (the dendritic run peaks at 1.6 µM).
2. **The reporter.** Camui-α (Takao et al., J Neurosci 2005) reports CaMKII
   that is thr286-phosphorylated (without thr305) or CaM-bound. The Camui sum
   is CaMKII_CaM + CaMKII_thr286_p_CaM + CaMKII_thr286.
3. **Translocation.** Activated CaMKII translocates to the PSD, which reduces
   the fluorescence signal (Otmakhov et al., PLoS ONE 2015; see also Erickson
   et al., Cell 2008). This does not happen in the dendritic shaft.

The translocation is a proxy computed from the recorded run; it does not feed
back on the chemistry. The fraction f of the Camui pool at the PSD follows
df/dt = K_T·a·(1 − f) − K_R·f, with a = Camui / total CaMKII, and the signal
is Camui·(1 − f).

* K_T = 0.056/s was fitted to the experiment (`plot_translocation.py`). The
  effective time constant of translocation is then about 70 s.
* K_R = 0: the fit does not change for any K_R below about 3e-3/s, i.e. no
  return from the PSD within the 100versions of the data.
* Without translocation the Camui sum rises to a plateau during the train
  (RMSD 0.45, p 0.56; the grey dashed line).
* At dendritic Ca the fit needs a 14 times faster K_T and is poorer (RMSD
  0.15, signal peak at 22 s instead of 10 s).

## Differences from the first version

* The previous version runs used the first-order spine driver 
  (`makeNewSpine.py`, which relies on the rdesigneur utility)
  on a 10 µm dendrite in 0.1 µm compartments, with glutamate
  falling on all of them. The rdesigneur utility in MOOSE has now been 
  superseded, and here we use the current jardesigner utility in which the
  cell model is specified in a declarative manner using a .JSON file.
* Here the model is a single voxel under the release site; the
  settings that touched the chemistry are kept from the earlier version
* Panel D: the paper compared CaMKII_thr286 at dendritic Ca (RMSD 0.17,
  p 3.4e-4). In the single voxel, thr286 is a minor form that peaks at 4 s and
  stays low, and total active CaMKII rises throughout the train, so neither
  matches; see the special case above.
