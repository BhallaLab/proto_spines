#!/bin/bash
# Regenerate every paper figure from the processed data stored in this repository.
# Needs only Python + numpy/pandas/scipy/matplotlib/seaborn/h5py/pillow (see requirements.txt);
# no MOOSE and no raw simulation output. Takes ~1-2 minutes.
# Figures are written to ./figures/ (compare with ./expected_figures/).
#   ./make_all_figures.sh            # all figures
#   ./make_all_figures.sh Fig3       # only entries whose name contains "Fig3"
set -e
ROOT="$(cd "$(dirname "$0")" && pwd)"
OUT="$ROOT/figures"; mkdir -p "$OUT"
export MPLBACKEND=Agg          # no windows; scripts still call plt.show(), which is then a no-op
# Python to use: $PYTHON if set, else the first python3 that has the required packages
# (e.g. a conda python3 earlier on PATH may lack pandas/seaborn/h5py).
NEEDED="import numpy, pandas, scipy, matplotlib, seaborn, h5py, PIL"
if [ -n "$PYTHON" ]; then
  PY="$PYTHON"
else
  PY=""
  for cand in python3 /usr/bin/python3 /usr/local/bin/python3; do
    if command -v "$cand" > /dev/null 2>&1 && "$cand" -c "$NEEDED" 2> /dev/null; then PY="$cand"; break; fi
  done
  if [ -z "$PY" ]; then
    echo "No python3 with numpy, pandas, scipy, matplotlib, seaborn, h5py and pillow was found."
    echo "Install them (pip install -r requirements.txt) or run: PYTHON=/path/to/python3 $0"
    exit 1
  fi
fi
if ! "$PY" -c "$NEEDED" 2> /dev/null; then
  echo "$PY is missing some of: numpy pandas scipy matplotlib seaborn h5py pillow (see requirements.txt)"
  exit 1
fi
echo "Using $(command -v "$PY") ($("$PY" --version 2>&1))"
FILTER="$1"

#   name in figures/                  folder (run from here)                      command                                         file it writes
ENTRIES=(
  "Fig1                       |Fig1                                    |plot_essentials.py            |Fig1.png"
  "Fig2                       |Fig2/fig2_data                          |fig2.py                       |Fig2.png"
  "Fig3                       |Fig3/1_minute                           |fig3.py                       |Fig3.png"
  "Fig4                       |Fig4/Ca_chem_quantification             |heatmap_sim.py                |Fig4.png"
  "Fig5                       |Fig5/poisson_correlations_simult_100    |all_plot.py                   |Fig5.png"
  "SuppFig1_params            |SuppFig1_params                         |supp_fig1.py                  |SuppFig1_params.png"
  "SuppFig2_spine_merge       |Fig3/supp_merge_energy                  |compare_energy.py             |energy_comparison.png"
  "SuppFig3_signaling         |SuppFig3_signaling                      |heatmap_time_trace_heatmap.py |SuppFig3_signaling.png"
  "SuppFig4_param_sensitivity |SuppFig4_param_sensitivity              |scan_heatmap.py               |size_heatmap_by_dimer.png"
  "SuppFig5_nb_vary           |Fig5/chemistry_min_spacing_L50_100Hz    |Supp_fig.py                   |Supp_heatmap_nb_3to8_spacing_upto8.png"
  "SuppFig6_dia_height        |Fig5/poisson_correlations_simult_100    |dia_violin.py                 |dia_violin.png"
  "SuppFig8_40Hz              |SuppFig8_40Hz/poisson_correlations_simult|all_plot.py                  |SuppFig8_40Hz.png"
  "SuppFig7_exp_protrusions   |SuppFig7_exp_protrusions                |protrusion_figure.py --prevost input_U2OS_prevost_24s.png --mancinelli input_Neuron_mancinelli_SEM.png|SuppFig7_width_exp.png"
  "extra_Fig2_energy_compare  |Fig2/fig2_data                          |energy_compare.py             |energy_compare.png"
  "extra_Fig2_spine_shapes    |Fig2/fig2_data                          |spine_shapes.py               |spine_shapes.png"
  "extra_Fig5_panelB          |Fig5/poisson_correlations_simult_100    |plot_panelB.py                |panelB.png"
)
trim() { local s="$1"; s="${s#"${s%%[![:space:]]*}"}"; echo "${s%"${s##*[![:space:]]}"}"; }
fail=0
for e in "${ENTRIES[@]}"; do
  IFS='|' read -r name dir cmd png <<< "$e"
  name=$(trim "$name"); dir=$(trim "$dir"); cmd=$(trim "$cmd"); png=$(trim "$png")
  [[ -n "$FILTER" && "$name" != *"$FILTER"* ]] && continue
  printf "%-28s ... " "$name"
  log="$OUT/$name.log"
  if (cd "$ROOT/$dir" && $PY $cmd > "$log" 2>&1); then
    mv "$ROOT/$dir/$png" "$OUT/$name.png"; echo "ok -> figures/$name.png"
  else
    echo "FAILED (see figures/$name.log)"; fail=1
  fi
done
exit $fail
