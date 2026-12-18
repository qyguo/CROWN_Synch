#!/usr/bin/env bash
# Run from the directory containing theory_sums/ and scripts/.
set -eu
mode=${1:-all}
input=${DNN_DIR:-/eos/home-d/dongl/share/qguo/vbfhmm/2024_v1/skimmed_ntuples/SRSB_all/simpleDNN_DA_1215_2024}
out=${OUTPUT_DIR:-pdf_comparison_2024_${mode}}
dy=()
if [[ ${DY_SHIFTS:-0} != 1 ]]; then dy+=(--no-dy-shifts); fi
python3 scripts/combine_vbf.py -i "$input" -o "$out/shapes" -y 2024 \
    --config scripts/combine_vbf_2024.json --jet-weights --region all \
    --pdf hessian --pdf-mode "$mode" "${dy[@]}"
python3 scripts/generate_vbf_datacards_v2.py --era 2024 --prefix vbf_ch3 \
    --shape-dir "$out/shapes" --output-dir "$out/cards" --exclude-rare \
    --pdf hessian --pdf-mode "$mode" "${dy[@]}"
