#!/usr/bin/env bash
# Run all four independent eras or set ERAS="2022EE 2023BPix".
set -eo pipefail
cd "$(dirname "$0")"
base=${BASE:-/eos/user/d/dongl/share/qguo/vbfhmm}
read -ra eras <<< "${ERAS:-2022 2022EE 2023 2023BPix}"
for arg in "$@"; do
    case "$arg" in
        --*shared*|-i|-o|-y) echo "Use BASE, OUT and ERAS. No shared splitting for v12." >&2; exit 2 ;;
    esac
done
for phase in check run; do
    opts=()
    if [[ $phase == check ]]; then opts+=(--plan-only); fi
    for era in "${eras[@]}"; do
        case "$era" in
            2022|2022EE|2023|2023BPix) ;;
            *) echo "Unknown era: $era" >&2; exit 2 ;;
        esac
        src="$base/${era}_v1"
        dest="${OUT:-$base}/${era}_v1"
        echo "[$phase] $era input=$src output=$dest"
        "${PYTHON:-python3}" -u merge_skim.py -i "$src" -o "$dest" -y "$era" \
            --mode "${MODE:-all}" "${opts[@]}" "$@"
    done
    if [[ " $* " == *" --plan-only "* ]]; then break; fi
done
