# Supplementary Figure 4: sensitivity of proto-spine size to key signalling pathway parameters

This panel uses fig 5's model (`../Fig5`): MOOSE chemistry and electrical cell 
with the
second-order membrane model. Screen suppS4 (`../Fig5/make_pairA_screen.py`).

## What it shows

Site 2 of the Fig 5 A protocol on its own (no spine at site 1): 8 bursts of 4
pulses at 100 Hz, 1 s apart, from 25 s; an infusion of active IRSp53 and a
15-dimer nucleus at 30 s; Tiam kcat 50 /s, background Kb 0.005 /s; 150 s.
Each cell is one run: the largest value the dome reaches.

| Panel | Content |
|---|---|
| A, B, C | Total IRSp53 (dimer) 1, 2 and 4 µM. Rows: largest base diameter 2 r_base (µm), largest height (µm), largest cap area π(r_base² + h²) (µm²). Each heatmap: total Rac (y) × total Tiam (x), 0.5–4 µM |

Fig 5 uses Tiam 2, Rac 2 and IRSp53 2 µM: the centre cell of B (diameter
0.28 µm, height 0.11 µm, area 0.10 µm²).

## Key points from the figure

Size rises with each of Tiam, Rac and IRSp53. At low levels the nucleus does
not grow: its height stays at 0 and the diameter shown (0.07–0.10 µm) is the
footprint of the 15-dimer nucleus. Doubling Tiam or Rac has about the same
effect, since both set the Rac-GTP made per burst. The largest dome (Tiam,
Rac and IRSp53 4 µM) reaches 6500 dimers, 0.69 µm across and 0.40 µm high.

## Build the figure (stored data)

```bash
cd protospine_Figs/SuppFig4
python3 make_suppfig4.py          # -> SuppFig4.png, ~3 s
```

## Regenerate the data

```bash
cd ../Fig5
python3 make_pairA_screen.py --name suppS4
./run_screen.sh suppS4 12         # 48 runs of 150 s; ~4 h on 12 cores
cd ../SuppFig4
python3 make_suppfig4.py --runs ../Fig5/runs/suppS4    # -> data/peaks.csv
```

## Files

| File | What |
|---|---|
| `make_suppfig4.py` | Reads the dome shape tables of each run, writes `data/peaks.csv`, draws the figure |
| `data/peaks.csv` | One row per run: tiam, rac, dimer (µM), largest diameter `dia` (µm), `height` (µm), `area` (µm²) and dimer content `N` |

The shape tables do not hold the dome's cap radius; it is recovered from the
height: h = (r_p + r_m)(1 − cos θ), and r_base = r_m sin θ.

## Differences from the first version

The first version's Supp Fig 4 used the earlier model and showed larger
domes (diameter up to 1.28 µm). The layout is the same: IRSp53 1, 2, 4 µM
across, diameter, height and area down, Rac × Tiam in each heatmap.
