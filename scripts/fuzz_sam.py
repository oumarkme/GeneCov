#!/usr/bin/env python3
"""Random coordinate-sorted SAM, reference, and BED for depth parity tests.

Usage: fuzz_sam.py SEED N_READS OUT_PREFIX

Writes OUT_PREFIX.sam, OUT_PREFIX.fa, and OUT_PREFIX.bed. Records stress the rules in
docs/depth_spec.md: shared read names (pairs, supplementary, duplicates, mates on other
contigs), every flag, MAPQ 0 to 255, all CIGAR operations, missing QUAL, and BED lines with
overlaps, zero-length intervals, 1-based single positions, comments, and track lines.
SEQ is never '*' when bases are aligned (samtools reads past the quality array then).
"""

import random
import sys

CONTIGS = [("c1", 3000), ("c2", 2000), ("c3", 1200), ("c4", 800)]


def cigar_and_lengths(rng):
    """Random valid CIGAR; returns (string, query length, reference length)."""
    ops = []
    if rng.random() < 0.1:
        ops.append(("H", rng.randint(1, 20)))
    if rng.random() < 0.3:
        ops.append(("S", rng.randint(1, 30)))
    for _ in range(rng.randint(1, 6)):
        op = rng.choices("MMMM=XIDNP", k=1)[0]
        ops.append((op, rng.randint(1, 60 if op in "M=X" else 12)))
    if rng.random() < 0.3:
        ops.append(("S", rng.randint(1, 30)))
    if rng.random() < 0.1:
        ops.append(("H", rng.randint(1, 20)))
    q = sum(n for o, n in ops if o in "MIS=X")
    r = sum(n for o, n in ops if o in "MDN=X")
    return "".join(f"{n}{o}" for o, n in ops), q, r


def main():
    seed, n_reads, prefix = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    names = [f"t{i}" for i in range(max(4, n_reads // 3))]
    recs = []
    for _ in range(n_reads):
        tid = rng.randrange(len(CONTIGS))
        name, length = CONTIGS[tid]
        cig, qlen, rlen = cigar_and_lengths(rng)
        if rlen == 0 and rng.random() < 0.5:
            cig, qlen, rlen = "10M", 10, 10
        pos = rng.randint(1, max(1, length - rlen))
        flag = 0
        for bit, p in [(0x1, 0.8), (0x2, 0.5), (0x8, 0.1), (0x10, 0.5), (0x20, 0.5),
                       (0x40, 0.5), (0x80, 0.3), (0x100, 0.05), (0x200, 0.05),
                       (0x400, 0.1), (0x800, 0.1)]:
            if rng.random() < p:
                flag |= bit
        if rng.random() < 0.03:
            flag |= 0x4
        mapq = rng.choice([0, 1, 19, 20, 21, 29, 30, 31, 60, 254, 255])
        r = rng.random()
        if r < 0.6:
            rnext, pnext = "=", max(1, pos + rng.randint(-300, 300))
        elif r < 0.75:
            rnext, pnext = "=", 0
        elif r < 0.9:
            rnext, pnext = rng.choice(CONTIGS)[0], rng.randint(1, 800)
            if rnext == name:
                rnext = "="
        else:
            rnext, pnext = "*", 0
        seq = "".join(rng.choice("ACGT") for _ in range(qlen)) if qlen else "*"
        if qlen and rng.random() > 0.05:
            qual = "".join(chr(33 + rng.choice([2, 10, 19, 20, 21, 29, 30, 31, 40]))
                           for _ in range(qlen))
        else:
            qual = "*"
        recs.append((tid, pos, rng.choice(names), flag, name, mapq, cig, rnext, pnext,
                     seq, qual))
    recs.sort(key=lambda x: (x[0], x[1]))
    with open(prefix + ".sam", "w") as f:
        f.write("@HD\tVN:1.6\tSO:coordinate\n")
        for name, length in CONTIGS:
            f.write(f"@SQ\tSN:{name}\tLN:{length}\n")
        for tid, pos, qn, flag, rn, mapq, cig, rnext, pnext, seq, qual in recs:
            f.write(f"{qn}\t{flag}\t{rn}\t{pos}\t{mapq}\t{cig}\t{rnext}\t{pnext}\t0\t"
                    f"{seq}\t{qual}\n")
        # unplaced unmapped reads at the end
        for i in range(5):
            f.write(f"u{i}\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n")
    with open(prefix + ".fa", "w") as f:
        for name, length in CONTIGS:
            seq = "".join(rng.choice("ACGT") for _ in range(length))
            f.write(f">{name}\n")
            for i in range(0, length, 60):
                f.write(seq[i:i + 60] + "\n")
    with open(prefix + ".bed", "w") as f:
        f.write("# comment\ntrack name=fuzz\n")
        for _ in range(40):
            name, length = rng.choice(CONTIGS)
            s = rng.randint(0, length - 1)
            e = min(length, s + rng.choice([0, 1, 5, 50, 300]))
            f.write(f"{name}\t{s}\t{e}\tr{s}\n")
        name, length = rng.choice(CONTIGS)
        f.write(f"{name} {rng.randint(1, length)}\n")


if __name__ == "__main__":
    main()
