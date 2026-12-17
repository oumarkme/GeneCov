#!/usr/bin/env bash
# Random-file parity: for each seed, make a random SAM, reference, and BED (fuzz_sam.py),
# convert to BAM and CRAM with samtools, and run the full option grid of parity_depth.sh.
#
# Usage: parity_fuzz.sh <genecov depth example> <samtools sandbox or .sif> <apptainer> <python>
#        <out dir> <first seed> <last seed> <reads per file>
# Writes <out dir>/fuzz.tsv (seed, format, options, positions, differing). Exit 1 on any difference.
# Set APPTAINER_BINDS to the folders the container must see.
set -euo pipefail

genecov=$1; img=$2; apptainer=$3; python=$4; out=$5; first=$6; last=$7; n=$8
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out"
# Folders the container must see, comma-separated (apptainer --bind), from the environment.
bind=(); [[ -n ${APPTAINER_BINDS:-} ]] && bind=(--bind "$APPTAINER_BINDS")
st() { "$apptainer" exec "${bind[@]}" "$img" samtools "$@"; }

printf 'seed\tformat\toptions\tpositions\tdiffering\n' > "$out/fuzz.tsv"
fail=0
for seed in $(seq "$first" "$last"); do
    p=$out/s$seed
    "$python" -I "$here/fuzz_sam.py" "$seed" "$n" "$p"
    st faidx "$p.fa"
    st view -b -o "$p.bam" "$p.sam"
    st view -C -T "$p.fa" -o "$p.cram" "$p.sam"
    for fmt in bam cram; do
        ref=""; [[ $fmt == cram ]] && ref=$p.fa
        if ! bash "$here/parity_depth.sh" "$genecov" "$img" "$apptainer" "$p.bed" "$p-$fmt" \
            "$p.$fmt" "$ref" full > /dev/null 2> "$p-$fmt.err"; then
            fail=1
        fi
        tail -n +2 "$p-$fmt/parity.tsv" | cut -f1-3 | sed "s/^/$seed\t$fmt\t/" >> "$out/fuzz.tsv"
    done
done
awk -F'\t' 'NR > 1 {n++; p += $4; if ($5 != 0) d++} END {print n " comparisons, " p " positions, " d+0 " with differences"}' "$out/fuzz.tsv"
exit $fail
