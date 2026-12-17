# Depth rules of `samtools depth` 1.25

GeneCov reimplements these rules and must reproduce them exactly. Source: `bam2depth.c`
in samtools 1.25 (MIT license; James Bonfield's 2021 rewrite). Line numbers refer to that file.

The parity target is the depth value at every target position, with an unreported position
counted as 0. Output formatting (which zero rows `-a` prints) is out of scope; see the last section.

## 1. Which records are read

* With `-b BED`, samtools does **not** use the index. It streams the whole file in order
  and uses the BED only to decide which positions to print (lines 231, 302). Depth at a
  position therefore counts every read that covers it, wherever the read starts.
* With `-r REGION`, it uses the index iterator and clips output to the region (lines 96-99, 471).
* Multiple input files are merged by (tid, pos); ties go to the lower file index (lines 583-595).

## 2. Record filters (lines 552-571, 649-664), in this order

1. `tid < 0`: skip.
2. `flag & excl` non-zero: skip. Default `excl` = UNMAP | SECONDARY | QCFAIL | DUP (0x704).
   `-g` removes bits, `-G` adds bits. Supplementary (0x800) is **kept** by default.
3. `--incl-flags`: if set, at least one of its bits must be present.
4. `--require-flags`: all of its bits must be present.
5. `MAPQ < -Q`: skip. MAPQ 255 passes any threshold.
6. `-l`: skip if used query length < `-l`. Used length = `l_qseq` minus leading and trailing
   soft clips; if SEQ is `*`, the sum of M, I, =, X lengths (lines 124-159).

## 3. Overlap removal `-s` (lines 598-626)

One hash per input file, keyed by **QNAME only** (not READ1/READ2, not supplementary),
storing an end position. The hash is never cleared between chromosomes.

For each record that passed the filters, in merged order:

* Only if `flag & PAIRED` and not `flag & MUNMAP`:
  * QNAME not in hash: insert QNAME -> `bam_endpos` only if `mpos == -1`, or
    (`tid == mtid` and `mpos <= bam_endpos`). Clip = 0.
  * QNAME in hash: clip = stored end position; remove the entry.
* Otherwise clip = 0.

Consequences that a naive "mate overlap" rewrite gets wrong:

* A supplementary alignment can consume the entry, so the real mate is not clipped.
* An entry whose mate was filtered (duplicate, low MAPQ) stays in the hash; a later record with
  the same QNAME on **another chromosome** is clipped by that stored coordinate.
* The clip ignores base qualities: the second-seen read loses every reference position
  `< clip`, even when the first read's base there failed `-q`.

Because the hash state depends on every earlier record in the file, exact parity requires
streaming the whole file in order, as samtools does with `-b`. Per-region index queries
cannot reproduce it.

## 4. Depth from one record (lines 361-469)

Walk the CIGAR with reference position `i` (starts at `pos`) and query position `spos` (starts at 0):

| Op | Reference | Query | Depth |
|---|---|---|---|
| M, =, X | advance | advance | +1 at each position with `i >= clip` and `qual[spos] >= -q` |
| I, S | - | advance | none |
| H, P | - | - | none |
| N | advance | - | none |
| D (default) | advance | - | none |
| D with `-J` | advance | - | +1 at each position `>= clip` if `qual[spos] >= -q`, where `spos` is the next query base; if `spos >= l_qseq`, +1 without a quality check |
| B or other | error | | |

* `-q 0` (default) counts every base without reading qualities.
* Missing QUAL (all 0xFF) means quality 255, so every base passes.
* SEQ `*` with `-q > 0`: samtools reads past the quality array (undefined). GeneCov must
  reject or flag this case; it is excluded from parity.
* `bam_endpos` = pos + reference length of M, D, N, =, X; pos + 1 if that length is 0 or the
  read is unmapped.
* Unmapped reads (flag 0x4) are excluded by default. With `-g UNMAP`, samtools walks the CIGAR
  of an unmapped read but tracks its end as pos + 1, so it keeps the added depth only at
  positions that earlier reads already reached (found by the random tests, 2026-12-16).
  GeneCov always excludes unmapped reads; this option is outside parity.

## 5. Output with `-a -b` (formatting only)

* Positions are printed per contig in file order, only for contigs with at least one record that
  passed the filters. BED positions on a contig with no such record are not printed with `-a`
  (only with `-aa`). GeneCov reports them as depth 0.
* A position covered by two overlapping BED intervals is printed once.
* An unsorted file stops with "Data is not position sorted".

## Parity test plan

Reference: `Environments/samtools_1.25.sif` (biocontainers `samtools:1.25--h9dcdb79_0`).
Pass = zero differing positions in every comparison.

1. Real data: at least 20 WES BAM and CRAM files, all target positions, over the grid
   `-Q` {0, 20, 30} x `-q` {0, 20, 30} x `-s` {off, on} x `-J` {off, on}, plus `-g SUPPLEMENTARY`-style flag variants.
2. Synthetic files: one small SAM per rule above (overlap with a supplementary, filtered mate,
   cross-chromosome carry-over, `-J` at read ends, missing QUAL, MAPQ 255, N and P ops).
3. Random tests: random reads, CIGARs, flags, mates, and qualities, compared automatically.
