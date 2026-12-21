#!/bin/bash
# make_movie.sh - shape/IRSp53/Ca movie of the two-spine burst-stimulus runs (Fig 5A, Supp Fig 5,
# Supp movies 2 and 3) from a spacing, a burst frequency and a number of bursts.
#
#   ./make_movie.sh                       # step 1: parameter guide (values used in the paper)
#   ./make_movie.sh [options] SP F        # one movie  -> <tag>shapeN3.mp4
#   ./make_movie.sh [options] SP1 F1 SP2 F2   # two movies + side-by-side GIF with titles
#
# SP = spacing in um (used for --spacing AND --dummy_spine_spacing), F = burst frequency in Hz.
# Write numbers as in the file names: 0.5  2.0  5.0  0.25  (not 2, 5, .5, 2.00).
#
# Options:
#   --nb N           number of bursts, 3-8 (default 8)
#   --guide          print the parameter guide for --nb and stop
#   --simulate       run makeNewSpine.py (MOOSE). WITHOUT this flag no simulation is ever run.
#                    The old output of the run is deleted first (writeXML appends); asks to confirm.
#   --yes            do not ask for confirmation before deleting old output
#   --redo-extract   delete <tag>X.xml / <tag>Y.xml and run data_extract.py again
#   --redo-render    make <tag>shapeN3.mp4 again even if it exists
#   --dry-run        only print what would be done
# Env: PYTHON (default /usr/bin/python3), MOOSE_PYTHONPATH (default: lab MOOSE install).
#
# Run it from this folder's own copy (the modules differ between folders). Needs ffmpeg on PATH.
set -euo pipefail
cd "$(dirname "$0")"

PY=${PYTHON:-/usr/bin/python3}
MOOSE_PYTHONPATH=${MOOSE_PYTHONPATH:-/home/bhalla/vinuvarghese/moose-latest/moose-core/python}
export MPLBACKEND=Agg

NB=8; SIMULATE=0; YES=0; REDO_EXTRACT=0; REDO_RENDER=0; DRYRUN=0; GUIDE=0
POS=()

usage() { sed -n '2,25p' "$0" | sed 's/^# \{0,1\}//'; }
die()   { echo "ERROR: $*" >&2; exit 1; }

while [ $# -gt 0 ]; do
  case "$1" in
    --nb)           [ $# -ge 2 ] || die "--nb needs a value"; NB=$2; shift 2 ;;
    --guide)        GUIDE=1; shift ;;
    --simulate)     SIMULATE=1; shift ;;
    --yes)          YES=1; shift ;;
    --redo-extract) REDO_EXTRACT=1; shift ;;
    --redo-render)  REDO_RENDER=1; shift ;;
    --dry-run)      DRYRUN=1; shift ;;
    -h|--help)      usage; exit 0 ;;
    -*)             die "unknown option $1 (try --help)" ;;
    *)              POS+=("$1"); shift ;;
  esac
done

[[ "$NB" =~ ^[3-8]$ ]] || die "--nb must be an integer from 3 to 8 (paper: Fig 5A uses 8, Supp Fig 5 shows 3-8)"

# ---- Step 1: parameter guide -------------------------------------------------------------
# Grid of run_paper_grid.sh (spacings per nb) and the burst frequencies of the paper heatmaps.
declare -A SPACINGS=(
  [3]="0.25 0.3 0.4 0.5 1.0 2.0 4.0 8.0"
  [4]="1.0 2.0 4.0 8.0"
  [5]="1.0 2.0 4.0 8.0"
  [6]="0.25 0.5 0.75 1.0 2.0 4.0 8.0 12.0 16.0"
  [7]="0.25 0.5 0.75 1.0 2.0 4.0 8.0 10.0 12.0 14.0 16.0"
  [8]="0.25 0.5 0.75 1.0 2.0 4.0 8.0 10.0 12.0 14.0 16.0"
)
FREQS="0.5 1.0 2.0 3.0 5.0"

print_guide() {
  cat <<EOF
=== Step 1: parameters used in the paper (Fig 5A, Supp Fig 5) ===
Two spines, each burst = 4 pulses at 100 Hz, nb bursts, 50 um dendrite.
  nb       number of bursts: 3-8 (Fig 5A = 8; Supp Fig 5 = 3-8). Your choice: nb = $NB
  SP       spacing between the two spines in um (--spacing = --dummy_spine_spacing).
           Paper grid for nb = $NB: ${SPACINGS[$NB]}
  F        burst frequency in Hz = 1 / inter-burst interval (the y axis of Fig 5A).
           Paper grid: 0.5 1.0 2.0 3.0 5.0 Hz  (interval 2, 1, 0.5, 0.33, 0.2 s).
           0.25 Hz (4 s) is an extra, not in the heatmaps; raw runs exist only for nb 7 and 8.
Outcome after the run:  L = only the left spine remains (dark green in Fig 5A),
  B = both spines (blue), M = spines merged into one (purple), R = right only, N = none (grey).

Outcome for nb = $NB in the paper (rows: frequency, columns: spacing in um):
EOF
  if [ -f "spacingVsIBI_${NB}.csv" ]; then
    "$PY" - "$NB" <<'EOF'
import sys, pandas as pd
d = pd.read_csv(f"spacingVsIBI_{sys.argv[1]}.csv")
t = d.pivot(index="freq", columns="spacing", values="spineID").sort_index(ascending=False)
t.index.name = "F (Hz)"; t.columns.name = None
print(t.to_string())
EOF
  else
    echo "  (spacingVsIBI_${NB}.csv not found)"
  fi
  if [ "$NB" = 8 ]; then
    cat <<'EOF'

Suggested comparisons (nb = 8):
  ./make_movie.sh 0.5 5.0 2.0 5.0     M vs B  (Supp movie 2: merge vs two spines)
  ./make_movie.sh 2.0 1.0 16.0 0.25   L vs far apart, slow (Supp movie 3)
  ./make_movie.sh 0.25 5.0 1.0 5.0    L vs B at 5 Hz
  ./make_movie.sh 8.0 2.0 10.0 2.0    L vs B: the spacing threshold at 2 Hz
EOF
  fi
  echo
}

# Look up one (SP,F) outcome in the stored paper table, to tell the user what to expect.
paper_outcome() {  # SP F
  [ -f "spacingVsIBI_${NB}.csv" ] || { echo "no stored table"; return; }
  "$PY" - "$NB" "$1" "$2" <<'EOF'
import sys, pandas as pd
nb, sp, f = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
names = {"L":"left spine only","R":"right spine only","B":"both spines","M":"merged","N":"no spine"}
d = pd.read_csv(f"spacingVsIBI_{nb}.csv")
r = d[(d.spacing == sp) & (d.freq == f)]
print(f"{r.iloc[0].spineID} ({names[r.iloc[0].spineID]})" if len(r) else "not in the paper heatmap grid")
EOF
}

if [ "$GUIDE" = 1 ] || [ ${#POS[@]} -eq 0 ]; then
  print_guide
  [ ${#POS[@]} -eq 0 ] && [ "$GUIDE" = 0 ] && echo "Give SP F (one movie) or SP1 F1 SP2 F2 (two movies + GIF). --help for options."
  exit 0
fi
[ ${#POS[@]} -eq 2 ] || [ ${#POS[@]} -eq 4 ] || die "give SP F, or SP1 F1 SP2 F2 (got ${#POS[@]} values)"

# ---- Check the numbers: same text format as the file names -------------------------------
check_num() {  # name value
  [[ "$2" =~ ^[0-9]+\.[0-9]+$ ]] || die "$1='$2': write it with a decimal point, e.g. 2.0 or 0.25"
  if [[ "$2" =~ \.[0-9]*0$ && ! "$2" =~ \.0$ ]]; then die "$1='$2': no trailing zero (use 0.5, not 0.50): it must match the file names"; fi
  return 0
}
for ((i = 0; i < ${#POS[@]}; i++)); do check_num "${POS[$i]}" "${POS[$i]}"; done

if [ "$DRYRUN" = 0 ]; then
  command -v ffmpeg >/dev/null || die "ffmpeg not on PATH (sudo apt install ffmpeg). matplotlib cannot write .mp4 without it"
fi

run() { if [ "$DRYRUN" = 1 ]; then echo "[dry-run] $*"; else "$@"; fi; }

tag_of() { echo "NstimL_2.0_nb_${NB}_spine_spacing_$1_spacing_$1_freq_$2_ypos_0.25_coactive_0.0"; }

RAW_SUFFIXES=(phi.csv theta.csv sstart.csv hmean.csv rp.csv mConc.csv cConc.csv chemTimes.csv
              shapeTimes.csv stimD.csv marker.xml membrane.xml cytosol.xml Ca.xml)

# One run: simulate (only with --simulate) -> extract -> render. Result: <tag>shapeN3.mp4
make_one() {  # SP F
  local SP=$1 F=$2 TAG; TAG=$(tag_of "$SP" "$F")
  local ARGS=(--ns 2 --kagg -100.0 --mu0 -4.5 --spacing "$SP" --nb "$NB" --freq "$F" --yposR 1.0 --ypos 0.25
              --bfreq 1.0 --bs 1.0 --s 8000 --typeStim b --spine_create_delay 5.0 --NstimL 2
              --cyt_conc 0.0002 --dummy_spine_spacing "$SP" --coactive 0.0)
  echo "=== spacing $SP um, freq $F Hz, nb $NB"
  echo "    paper outcome: $(paper_outcome "$SP" "$F")"
  case " ${SPACINGS[$NB]} " in *" $SP "*) ;; *) echo "    note: spacing $SP is not in the paper grid for nb $NB";; esac
  case " $FREQS " in *" $F "*) ;; *) echo "    note: freq $F is not in the paper grid ($FREQS)";; esac

  if [ "$SIMULATE" = 1 ]; then
    local old=(); shopt -s nullglob; old=("${TAG}"*); shopt -u nullglob
    if [ ${#old[@]} -gt 0 ]; then
      echo "    --simulate: ${#old[@]} old output files of this run (${TAG}*) will be deleted (writeXML appends)."
      if [ "$DRYRUN" = 0 ] && [ "$YES" = 0 ]; then
        read -r -p "    Delete them and re-simulate? [y/N] " a; [[ "$a" =~ ^[Yy]$ ]] || die "stopped; nothing deleted"
      fi
      run rm -f -- "${old[@]}"
    fi
    echo "    simulating (MOOSE)"
    if [ "$DRYRUN" = 1 ]; then
      echo "[dry-run] PYTHONPATH=$MOOSE_PYTHONPATH $PY makeNewSpine.py ${ARGS[*]}"
    else
      PYTHONPATH="$MOOSE_PYTHONPATH${PYTHONPATH:+:$PYTHONPATH}" "$PY" makeNewSpine.py "${ARGS[@]}"
    fi
  else
    echo "    no --simulate: using the existing output"
  fi

  # Raw output must exist now (or the extraction cannot work).
  local missing=() s
  for s in "${RAW_SUFFIXES[@]}"; do [ -s "${TAG}${s}" ] || missing+=("${s}"); done
  if [ ${#missing[@]} -gt 0 ]; then
    if [ "$DRYRUN" = 1 ] && [ "$SIMULATE" = 0 ]; then
      echo "    [dry-run] raw output missing here (${missing[*]}); a real run would stop"
    elif [ "$DRYRUN" = 0 ]; then
      die "no simulation output for this run (missing: ${missing[*]}). Copy the files ${TAG}* here, or add --simulate to run it (MOOSE; slow)."
    fi
  fi

  # Shape time series -> <tag>X.xml, <tag>Y.xml
  local have_xy=0; [ -s "${TAG}X.xml" ] && [ -s "${TAG}Y.xml" ] && have_xy=1
  if [ "$REDO_EXTRACT" = 1 ] || [ "$have_xy" = 0 ]; then
    run rm -f -- "${TAG}X.xml" "${TAG}Y.xml"
    echo "    extracting shapes (data_extract.py)"
    run "$PY" data_extract.py "${ARGS[@]}"
  else
    echo "    X.xml / Y.xml exist: skipping extraction (--redo-extract to redo)"
  fi

  # Render
  if [ "$REDO_RENDER" = 1 ] || [ ! -s "${TAG}shapeN3.mp4" ]; then
    echo "    rendering (read_xyc_anim.py)"
    run "$PY" read_xyc_anim.py "${ARGS[@]}"
  else
    echo "    ${TAG}shapeN3.mp4 exists: skipping render (--redo-render to redo)"
  fi
  echo "    -> ${TAG}shapeN3.mp4"
}

make_one "${POS[0]}" "${POS[1]}"
if [ ${#POS[@]} -eq 4 ]; then
  make_one "${POS[2]}" "${POS[3]}"
  L="$(tag_of "${POS[0]}" "${POS[1]}")shapeN3.mp4"; R="$(tag_of "${POS[2]}" "${POS[3]}")shapeN3.mp4"
  T1="spacing = ${POS[0]} um, freq = ${POS[1]} Hz"; T2="spacing = ${POS[2]} um, freq = ${POS[3]} Hz"
  OUT="Supp_mov_nb${NB}_${POS[0]}_${POS[1]}_vs_${POS[2]}_${POS[3]}.gif"
  echo "=== side by side -> $OUT (stops at the shorter movie, 25 fps)"
  run ffmpeg -y -v error -i "$L" -i "$R" -filter_complex "
   [0:v]pad=iw:ih+50:0:50:white,drawtext=text='$T1':fontsize=26:fontcolor=black:x=(w-text_w)/2:y=10[l];
   [1:v]pad=iw:ih+50:0:50:white,drawtext=text='$T2':fontsize=26:fontcolor=black:x=(w-text_w)/2:y=10[r];
   [l][r]hstack=inputs=2:shortest=1" -r 25 "$OUT"
fi
echo "done."
