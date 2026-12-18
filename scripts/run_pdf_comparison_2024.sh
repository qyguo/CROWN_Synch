#!/usr/bin/env bash
# Run from the directory containing theory_sums/ and scripts/.
set -eu
mode=${1:-all}
input=${DNN_DIR:-/eos/home-d/dongl/share/qguo/vbfhmm/2024_v1/skimmed_ntuples/SRSB_all/simpleDNN_DA_1215_2024}
out=${OUTPUT_DIR:-pdf_comparison_2024_${mode}}
case "${DY_SHIFTS:-1}" in
    1) set -- ; echo "[DY] JES/JER enabled for shapes and cards" ;;
    0) set -- --no-dy-shifts ; echo "[DY] WARNING: JES/JER disabled for shapes and cards" >&2 ;;
    *) echo "DY_SHIFTS must be 1 or 0" >&2; exit 2 ;;
esac
python3 scripts/combine_vbf.py -i "$input" -o "$out/shapes" -y 2024 \
    --config scripts/combine_vbf_2024.json --jet-weights --region all \
    --pdf hessian --pdf-mode "$mode" "$@"
python3 scripts/generate_vbf_datacards_v2.py --era 2024 --prefix vbf_ch3 \
    --shape-dir "$out/shapes" --output-dir "$out/cards" --exclude-rare \
    --pdf hessian --pdf-mode "$mode" "$@"
