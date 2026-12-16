#!/usr/bin/env bash
set -euo pipefail
base=${1:-/eos/user/d/dongl/share/qguo/vbfhmm/sync_2024_v9}
out=${2:-"$base/Inc_compact"}
script="$(dirname "$0")/skim_inc_dirs.py"
prefix="$base/DYto2Mu-2Jets_Bin-MLL"
suffix=amcatnloFXFX_RunIII2024Summer24
inc="${prefix}-105to160_$suffix"
"${PYTHON:-python3}" "$script" -y 2024 -i "$inc" "${inc}_ext1-v2" -o "$out/DY_105To160_Inc_failvbffilter.root"
"${PYTHON:-python3}" "$script" -y 2024 -i "${prefix}-105to160_Fil-VBF_$suffix" -o "$out/DY_105To160_Fil-VBF_passvbffilter.root"
"${PYTHON:-python3}" "$script" -y 2024 -i "${prefix}-50_$suffix" -o "$out/DYto2Mu_50FxFx.root"
