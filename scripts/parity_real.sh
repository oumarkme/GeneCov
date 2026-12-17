#!/usr/bin/env bash
# Real-data parity over many files, several at a time.
#
# Usage: parity_real.sh <genecov depth example> <samtools sandbox or .sif> <apptainer> <bed>
#        <out dir> <list.tsv> <parallel jobs>
# list.tsv: label<TAB>path<TAB>reference ("-" for BAM)<TAB>grid (quick, core, or full).
# Labels name the output folders; keep sample IDs out of them.
# Writes <out dir>/summary.tsv. Exit 1 on any difference.
set -euo pipefail
genecov=$1; img=$2; apptainer=$3; bed=$4; out=$5; list=$6; jobs=$7
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out"
export genecov img apptainer bed out here
run_one() {
    IFS=$'\t' read -r label path ref grid <<< "$1"
    [[ $ref == - ]] && ref=""
    bash "$here/parity_depth.sh" "$genecov" "$img" "$apptainer" "$bed" "$out/$label" "$path" \
        "$ref" "$grid" > /dev/null 2> "$out/$label.err" || true
    echo "$label done"
}
export -f run_one
grep -v '^#' "$list" | xargs -d '\n' -P "$jobs" -I{} bash -c 'run_one "$1"' _ {}
printf 'label\toptions\tpositions\tdiffering\tsamtools_s\tgenecov_s\n' > "$out/summary.tsv"
while IFS=$'\t' read -r label _; do
    tail -n +2 "$out/$label/parity.tsv" | sed "s/^/$label\t/" >> "$out/summary.tsv"
done < <(grep -v '^#' "$list")
awk -F'\t' 'NR > 1 {n++; p += $3; if ($4 != 0) d++} END {print n+0 " comparisons, " p+0 " positions, " d+0 " with differences"}' "$out/summary.tsv"
# A file without comparison rows failed to run: count it as a failure.
while IFS=$'\t' read -r label _; do
    if [[ $(tail -n +2 "$out/$label/parity.tsv" 2>/dev/null | wc -l) == 0 ]]; then
        echo "FAILED to run: $label (see $out/$label.err)"; exit 1
    fi
done < <(grep -v '^#' "$list")
! awk -F'\t' 'NR > 1 && $4 != 0 {f=1} END {exit !f}' "$out/summary.tsv"
