#!/usr/bin/env bash
# Per-base parity of GeneCov depth against samtools depth over a grid of options.
#
# Usage: parity_depth.sh <genecov depth example> <samtools sandbox or .sif> <apptainer> <bed>
#        <out dir> <input.bam|cram> [reference.fasta] [grid]
# grid: "full" (42 option sets), "core" (6), or "quick" (-Q 20 -q 20 -s only; default).
# Writes <out dir>/parity.tsv: options, positions compared, differing positions, wall seconds.
# Exit 1 if any position differs. Set APPTAINER_BINDS to the folders the container must see.
set -euo pipefail

genecov=$1; samtools_img=$2; apptainer=$3; bed=$4; out=$5; aln=$6; ref=${7:-}; grid=${8:-quick}
mkdir -p "$out"
# Folders the container must see, comma-separated (apptainer --bind), from the environment.
bind=(); [[ -n ${APPTAINER_BINDS:-} ]] && bind=(--bind "$APPTAINER_BINDS")
refopt=(); [[ -n $ref ]] && refopt=(--reference "$ref")

if [[ $grid == full ]]; then
    sets=()
    for Q in 0 20 30; do for q in 0 20 30; do for s in "" "-s"; do for J in "" "-J"; do
        sets+=("-Q $Q -q $q $s $J")
    done; done; done; done
    sets+=("-Q 20 -q 20 -s -G SUPPLEMENTARY" "-Q 20 -q 20 -s -g DUP" "-Q 0 -q 0 -l 50"
           "-Q 20 -q 20 --require-flags PROPER_PAIR" "-Q 20 -q 20 --incl-flags READ1"
           "-Q 0 -q 0 -s -J -g DUP")
elif [[ $grid == core ]]; then
    sets=("-Q 20 -q 20 -s" "-Q 0 -q 0" "-Q 20 -q 20" "-Q 20 -q 20 -s -J" "-Q 30 -q 30 -s"
          "-Q 20 -q 20 -s -G SUPPLEMENTARY")
else
    sets=("-Q 20 -q 20 -s")
fi

printf 'options\tpositions\tdiffering\tsamtools_s\tgenecov_s\n' > "$out/parity.tsv"
fail=0
for o in "${sets[@]}"; do
    # shellcheck disable=SC2086
    t0=$(date +%s)
    "$apptainer" exec "${bind[@]}" "$samtools_img" samtools depth -@ 3 -a -b "$bed" $o \
        "${refopt[@]}" "$aln" > "$out/samtools.tsv"
    t1=$(date +%s)
    # shellcheck disable=SC2086
    "$genecov" -b "$bed" $o "${refopt[@]}" -@ 8 "$aln" > "$out/genecov.tsv" 2> "$out/genecov.err"
    t2=$(date +%s)
    # samtools prints nothing on contigs without reads: those positions must be 0 in GeneCov.
    res=$(awk -F'\t' 'NR==FNR {d[$1":"$2]=$3; n++; next}
        { k=$1":"$2; m++; v=(k in d) ? d[k] : 0; if (v != $3) { x++; if (x <= 5) print "DIFF", k, v, $3 > "/dev/stderr" } ; if (k in d) seen++ }
        END { if (seen != n) { print "samtools has " n-seen " positions GeneCov lacks" > "/dev/stderr"; x += n-seen }
              print m "\t" x+0 }' "$out/samtools.tsv" "$out/genecov.tsv")
    printf '%s\t%s\t%s\t%s\n' "$o" "$res" "$((t1 - t0))" "$((t2 - t1))" | tee -a "$out/parity.tsv"
    [[ $(cut -f2 <<< "$res") == 0 ]] || fail=1
done
rm -f "$out/samtools.tsv" "$out/genecov.tsv"
exit $fail
