#!/usr/bin/env bash
set -euo pipefail
mode=none
if [[ ${1:-} == --dy-filter ]]; then
    mode=${2:?Use none or auto}
    shift 2
fi
case "$mode" in
    none) inc_tag=Inc; fil_tag=Fil-VBF ;;
    auto) inc_tag=Inc_failvbffilter; fil_tag=Fil-VBF_passvbffilter ;;
    *) echo "Batch --dy-filter accepts none or auto" >&2; exit 2 ;;
esac
base=${1:-/eos/user/d/dongl/share/qguo/vbfhmm/sync_2024_v9}
out=${2:-"$base/Inc_compact_${mode}"}
script="$(dirname "$0")/skim_inc_dirs.py"
prefix="$base/DYto2Mu-2Jets_Bin-MLL"
suffix=amcatnloFXFX_RunIII2024Summer24
inc="${prefix}-105to160_$suffix"
"${PYTHON:-python3}" "$script" -y 2024 --dy-filter "$mode" -i "$inc" "${inc}_ext1-v2" -o "$out/DY_105To160_${inc_tag}.root"
"${PYTHON:-python3}" "$script" -y 2024 --dy-filter "$mode" -i "${prefix}-105to160_Fil-VBF_$suffix" -o "$out/DY_105To160_${fil_tag}.root"
"${PYTHON:-python3}" "$script" -y 2024 --dy-filter "$mode" -i "${prefix}-50_$suffix" -o "$out/DYto2Mu_50FxFx.root"
