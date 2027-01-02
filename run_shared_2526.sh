#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
base=${BASE:-/eos/user/d/dongl/share/qguo/vbfhmm}
out=${OUT:-"$base/shared_all_mc_2526"}
status=0
read -ra years <<< "${ERAS:-2025 2026}"
case "${1:-}" in
    2025|2026) years=("$1"); shift ;;
    --year|-y) years=("${2:?Specify 2025 or 2026}"); shift 2 ;;
    --parallel)
        shift
        bash ./run_shared_2526.sh 2025 "$@" & pid25=$!
        bash ./run_shared_2526.sh 2026 "$@" & pid26=$!
        wait "$pid25" || status=1
        wait "$pid26" || status=1
        exit "$status" ;;
esac
for year in "${years[@]}"; do
    case "$year" in 2025|2026) ;; *) echo "Invalid year: $year" >&2; exit 2 ;; esac
    peer=2026
    if [[ $year == 2026 ]]; then peer=2025; fi
    if ! "${PYTHON:-python3}" -u merge_skim.py -i "$base/${year}_v1" -o "$out" -y "$year" \
        --share-all-mc --peer-dir "$base/${peer}_v1" --keep-going --mode "${MODE:-all}" "$@"; then
        echo "[era failed] $year, continuing" >&2
        status=1
    fi
done
exit "$status"
