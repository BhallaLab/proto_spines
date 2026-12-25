# Figure 4: synaptic signalling model compared with experiments

## Make the figure (from the stored data)

```bash
cd Fig4/Ca_chem_quantification
python3 heatmap_sim.py            # shows the figure and saves Fig4.png (~5 s)
```

The script also reads `../glut_y_compare/`, `../CaMKII_quantification/`,
`../Rac_quantification/` and `../collated_CaMKII_error.csv`, so keep the whole `Fig4/` folder.
It prints the RMSD and Pearson p-values shown in the panels.

| Panel | What | Data read |
|---|---|---|
| A | Reaction block diagram (schematic) | left empty; added when the figure was assembled |
| B | Glutamate at the dendrite vs release height y (analytical, Eq. S36) vs AMPAR current (ref. 30) | `../glut_y_compare/collated_errors_AMPAR.csv`; RMSD 0.12, p = 1.06e-2 |
| C | Calcium after one glutamate release, sim vs experiment (ref. 81) | `Calcium_Helmchen.csv` + `xml_cache/` (`Source_8000.0_nb_1_..._freq_1.0_CaTau_0.08_phi_entire_6000.0Ca.xml`); RMSD 0.29, p = 1.07e-5 |
| D | Active CaMKII, 45 pulses at 0.5 Hz, sim vs experiment (ref. 30) | `../collated_CaMKII_error.csv` + `xml_cache/` (`../CaMKII_quantification/Source_32000.0_nb_45_..._freq_0.5_..._thr286.xml`); RMSD 0.17, p = 3.40e-4 |
| E | Rac1-GTP, 30 pulses at 0.5 Hz, sim vs experiment (ref. 82) | `../Rac_quantification/collated_Rac_error.csv` + `xml_cache/` (`../Rac_quantification/Source_32000.0_nb_30_..._Rac.xml`); RMSD 0.18, p = 4.74e-4 |
| F | Activated IRSp53 (simulation only) | `xml_cache/` (`../Rac_quantification/Source_32000.0_nb_30_..._cytosol.xml`) |

All curves are normalised to their maxima. The experimental curves are digitised from the cited
papers (mean with asymmetric error bars in the `collated_*` files).

**`xml_cache/`:** panels C–F need four raw MOOSE XML outputs (~95 MB), which are not in the
repository. `heatmap_sim.py` stores the per-time-step maxima it uses in `xml_cache/*.pkl.gz`
(46 kB) and reads them from there. If the raw XML files are in their folders and `xml_cache/`
is deleted, the cache is rebuilt from the raw data.

Note: panel D uses the 45-pulse run (`nb_45`), as in the caption; the hatched bar (90 s) is
the stimulus duration. The original working script plotted the 30-pulse run (`nb_30`; RMSD 0.19,
p = 1.51e-3, the values in the first revised manuscript draft). This was changed on 2026-11-30.

Panel D time alignment: the CaMKII run's first glutamate pulse is at 0.5 s, so the simulated
trace is shifted by 0.5 s (t = 0 is the first pulse, as in the experiment).
History: the earlier run let the model settle for 15 s before the first pulse. Active CaMKII
(thr286) rose from 0.38 to 12.5 during that settling, before any glutamate, so the normalised
trace mostly showed settling. On 2026-12-07 the plot was shifted by 15 s (RMSD 0.24, p = 1.32e-2;
before that it reused panel C's 0.5 s shift: RMSD 0.16, p = 2.77e-4). On 2026-12-08 the run was
redone with 0.5 s settling: thr286 is 1.05 at the first pulse and peaks at 11.0, about 20 s later
(RMSD 0.17, p = 3.40e-4). The run also saves total active CaMKII (`*tot_act_CaMKII.xml`, CaM-bound
+ autonomous); it rises throughout the 90 s train and is not plotted.

## Regenerate the data

Each of the three simulation folders has its own copy of the simulation code
(`makeNewSpine.py`, `chemModel.py`, `tag.py`, `totalEnergy.py`, `dendShape.py`, `magicD.py`,
`Gauss_stim.py`, `writeXML.py`, kinetic model `acc49_IR_v4_high_RT.g`, `prot_wt.xml`). They
differ, so run each simulation in its own folder (needs MOOSE):

| Folder | Panel | Differences | Command |
|---|---|---|---|
| `Ca_chem_quantification/` | C | runtime 3 s, `comptLen` 0.01, pulse at 0.5 s, shape_dt 1 ms | `./run_paper_grid.sh` (1 run) |
| `CaMKII_quantification/` | D | runtime 250 s, pulses from 0.5 s (15 s before 2026-12-08), also writes `tot_CaM_CaMKII.xml` and `tot_act_CaMKII.xml` | `./run_paper_grid.sh` (1 run, 45 pulses) |
| `Rac_quantification/` | E, F | as CaMKII, but its `*thr286.xml` holds tot_CaM_CaMKII | `./run_paper_grid.sh` (1 run) |

`writeXML` appends to existing `*.xml` files, so delete old outputs before re-running. Then
delete `Ca_chem_quantification/xml_cache/` and run `heatmap_sim.py` once to rebuild it.

`run_original.sh` in each folder is the authors' last hand-edited run script (other sources,
pulse counts and CaTau values); `run_paper_grid.sh` runs exactly the parameters plotted.

Raw data: `paper_version_after_review1/chemistry/chem_exp_sim/` on the lab server.
