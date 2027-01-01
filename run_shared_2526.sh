#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
base=${BASE:-/eos/user/d/dongl/share/qguo/vbfhmm}
out=${OUT:-"$base/shared_all_mc_2526"}
for phase in check run; do
    opts=()
    if [[ $phase == check ]]; then opts+=(--plan-only); fi
    for year in 2025 2026; do
        "${PYTHON:-python3}" -u merge_skim.py -i "$base/${year}_v1" -o "$out" -y "$year" \
            --share-all-mc --mode "${MODE:-all}" "${opts[@]}" "$@"
    done
    if [[ " $* " == *" --plan-only "* ]]; then break; fi
done
