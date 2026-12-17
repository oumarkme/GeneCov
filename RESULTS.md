# Results

## 2026-12-17: Unreadable parts of a file are skipped; counted values stay exact

A DRAGEN 4.3.6 exome CRAM (966 MB) made with the reference `hg38-alt_masked.cnv.graph.hla` stopped
GeneCov v0.1.0 with a reference checksum error when read with our GRCh38 analysis-set FASTA. Their
`@SQ` M5 checksums differ for 269 contigs, including chr9, chr13, chr16, chr21, and chrX, and 525
CRAM contigs (HLA and others) are missing from the FASTA. GeneCov v0.2.0 skipped 7 slices with a
checksum mismatch and the slices on missing contigs, and finished in 27 to 40 s with 12 to 16 threads.
None of the 1,491 panel genes lay in a skipped part. All 20,150 exon rows equaled
`samtools depth -a -Q 20 -q 20 -s --input-fmt-option ignore_md5=1` on the same file (mean depth and
% ≥ 20x; depth does not depend on reference bases). With extra targets, *SOX1* and a BED region
inside a skipped part (chr13:111.34 to 112.08 Mb) were marked "not counted", and *ARHGEF7* next to
it was counted. A BAM cut after 300 MB gave *PCSK9* (before the cut) and marked *BRCA2* and *LDLR*
"not counted".
Command: `GeneCov run -i <cram> -r <fasta> -g <genes.txt> -t 16 -o run.tsv`.
Caveat: overlap correction pairs reads by name only (as samtools does), so a read whose mate or
other alignment was skipped can be counted differently from a complete file, also outside the
marked parts; the Input QC warning says so.

## 2026-12-17: Parallel depth counting cuts run time from 73 s to 43 to 49 s, with exact parity

On the same exome BAM (182 million records, 9.4 GB) with the 1,491-gene test panel, a full run took
43 to 49 s with 16 threads, against 73 s for the earlier build (and 156 s for `samtools depth`).
With 8 threads it took 56 s; `--any-mapq` added 25% to 40% (57 to 60 s). Peak memory was 1.5 GB
(2.7 GB with `--any-mapq`). Changes: BAM records are parsed from raw decompressed bytes on worker
threads, and up to 8 workers count depth, each taking all records of a read name in file order.
Profiling showed that the reading thread had limited the earlier build: it was busy 94% of the time.
After the change, the BGZF decompression threads limit speed. Timings vary by about 10% with
other load on the server.
Parity after the change: the exome BAM with the core grid (6 option sets, 23,101,998 positions) and
50 fuzz seeds as BAM and CRAM (4,200 comparisons, 9,310,140 positions) gave 0 differing positions.
The samtools recipe in the README reproduced GeneCov's exon mean depth and % ≥ 20x for all 52
exons of *BRCA2*, *SMN1*, and *LDLR*.
Command: `GeneCov run -i <bam> -g <genes.txt> -t 16 -o run.tsv`; parity with `scripts/parity_real.sh`
and `scripts/parity_fuzz.sh`.
Caveat: one BAM on one server; CRAM speed was not timed.

## 2026-12-17: Gene, exon, and region statistics match samtools on a real exome

We ran GeneCov v0.1.0 on one exome BAM (GRCh38) with a test panel of 1,491 genes (MANE Select CDS ±10 bp)
and 10 pharmacogenomic BED regions, then recomputed every statistic from `samtools depth 1.25 -a -Q 20 -q 20 -s`
over the same 3,850,081 positions. All values agreed: 20,149 exon rows (241,788 values), 1,491 gene
rows (19,383 values), 10 region rows, and all 535 low-coverage segments (< 20x). Mean target depth
was 243.6x and 96.6% of bases had ≥ 20x. GeneCov took 60 to 72 s with 16 threads; samtools took 156 s.
The input QC sheet reported binned base qualities (2, 12, 24, 40), so BQ ≥ 20 removes the same bases as BQ ≥ 24.
Command: `GeneCov run -i <bam> -g <genes.txt> -b <regions.bed> -t 16 -o run.tsv`. The alignment file
and per-sample outputs are not part of this repository.

On a synthetic BAM, the Windows x64 exe gave the same mean, min, max, and base counts as samtools
on all 33 non-empty regions. Its browser server answered info, gene lookup, file check, and run
requests (refusing requests without the GeneCov header).

Caveat: one sample, one capture design, one BAM; the depth parity tests below cover CRAM.
After changes to `input.rs` (FASTA index fallback, header text), we reran depth parity: the same
exome BAM (quick grid, 3,850,081 positions) and 30 fuzz seeds (2,520 comparisons, 5,693,604 positions)
gave 0 differing positions.

## 2026-12-17: Built-in gene models from Ensembl 2026_04; GTF and GFF3 agree

The built-in annotation holds 78,941 genes and 646,577 transcripts from the Ensembl gene set 2026_04
(GRCh38.p14, GFF3, md5 checked). It adds RefSeq accessions for 19,373 MANE transcripts (MANE v1.5)
and 101,507 HGNC symbols, previous symbols, and aliases. It takes 12.2 MB compressed and loads in 1.0 s.
The GTF and the GFF3 of 2026_04 gave identical gene blocks for all 78,941 genes (only the order of
neighboring genes differed). The same converter on the Ensembl 115 GTF reproduced the earlier Python
build byte for byte. Against Ensembl 115, 1,485 of the 1,491 test-panel genes kept the same regions.
Three genes changed symbol (COXFA4, DRC2, DRC4, now the current names in Ensembl) and PEG10 changed
transcript version, with the same regions. Two genes changed MANE transcript: NLRP5 (ENST00000390649.8, 3,903 bp → ENST00000850973.1, 3,730 bp)
and NXF5 (ENST00000537026.6, 1,998 bp → ENST00000263032.5, 2,442 bp).
Command: `annot build genes.gff3.bgz hgnc_complete_set.txt MANE.GRCh38.v1.5.summary.txt.gz <label>`.

Caveat: GeneCov CDS regions include the stop codon. A target BED made from Ensembl GTF CDS lines
alone lacks it: 3 bp at the 3' end of each coding gene, and 4 exons that hold only the stop codon.

## 2026-12-17: Rust depth engine matches samtools depth 1.25 at every position

The GeneCov depth engine (`crates/core`) gave the same per-base depth as samtools depth 1.25
at all 887,444,640 compared positions, with 0 differing positions in all 8,640 comparisons.
Table: [results/parity-depth-samtools_1_25.tsv](results/parity-depth-samtools_1_25.tsv).

| Data | Files | Option sets | Comparisons | Positions | Differing |
|---|---|---|---|---|---|
| Real exome BAM (4 sequencing batches) | 20 | 6 each; 42 on one file | 162 | 601,196,418 | 0 |
| Real exome CRAM (made from 5 of these BAMs by samtools 1.25, GRCh38 reference) | 5 | 6 each; 42 on one file | 72 | 267,198,408 | 0 |
| CRAM with lossy read names (chr19 of one sample) | 1 | 6 | 6 | 986,958 | 0 |
| Random SAM converted to BAM and CRAM (seeds 1 to 100, 3,000 reads each) | 200 | 42 | 8,400 | 18,062,856 | 0 |

* Targets: MANE Select coding exons ±10 bp plus pharmacogenomic sites of the 1,491-gene test panel
  (3,711,089 positions) for real data; edge-case BED files for random data.
* Option sets: the core 6 are `-Q 20 -q 20 -s`, `-Q 0 -q 0`, `-Q 20 -q 20`, `-Q 20 -q 20 -s -J`,
  `-Q 30 -q 30 -s`, and `-Q 20 -q 20 -s -G SUPPLEMENTARY`. The full 42 are listed in
  `scripts/parity_depth.sh`.
* Random files cover all flag bits, MAPQ 0 to 255, every CIGAR operation, reads that share a name,
  and missing QUAL (about 5% of reads).
* Speed: samtools took a median 2.2 times as long as GeneCov on BAM and 1.7 times as long on CRAM,
  per comparison. Total runtime was 20,056 s vs 9,028 s on BAM and 7,717 s vs 4,987 s on CRAM.
  Caveat: samtools ran with `-@ 3` and GeneCov with `-@ 8`, so this is not a matched-thread benchmark.
* Commands: `scripts/parity_real.sh` (real data), `scripts/parity_fuzz.sh` with `scripts/fuzz_sam.py`
  (random data), run on a Linux server with the samtools 1.25 container
  (biocontainers `samtools:1.25--h9dcdb79_0`).
* Negative finding (2026-12-16): with `-g UNMAP` on BAM, samtools 1.25 reports depth from unmapped
  reads in a way that depends on its internal buffer. GeneCov always excludes unmapped reads, so this
  case is outside parity ([docs/depth_spec.md](docs/depth_spec.md)). The first random run had
  6 differing comparisons, all from this option set; we removed that set from the grid.
* Not covered: CRAM with binned or dropped base qualities from a real pipeline. Random files include
  missing QUAL, and the Input QC sheet flags such files.
