# GeneCov

[![Release](https://img.shields.io/github/v/release/oumarkme/GeneCov)](https://github.com/oumarkme/GeneCov/releases)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/license-GPL--3.0--or--later-blue)](LICENSE)

GeneCov reports the read depth of a gene list in BAM or CRAM files, per gene and per exon, and
writes it to one Excel workbook or to tab-separated text files. Laboratories use it to show how
well an exome or gene panel covers their genes. You type gene symbols; GeneCov finds the MANE
Select coding exons itself and counts depth with the same rules as `samtools depth` 1.25.
GeneCov is one program with a browser interface; it runs offline and keeps all data on your
computer.

Status: experimental. Version 0.3.0. License: GPL-3.0-or-later.

## Features

* Gene symbols, previous or alias symbols, Ensembl IDs, or RefSeq accessions as input. Gene models
  for 78,941 GRCh38 genes are built into the program (Ensembl 2026_04, MANE v1.5, HGNC symbols).
* Regions: coding exons (default), all exons, whole transcript, or whole gene; MANE Select, MANE
  Plus Clinical, Ensembl canonical, or all transcripts; padding in bases.
* Per-base depth identical to `samtools depth -a -Q 20 -q 20 -s` at every compared position (see
  [Validation](#validation)).
* Mean, median, minimum, and maximum depth, % of bases at chosen depths, and a pass rule (default
  ≥ 20x in ≥ 95% of bases) for each gene, exon, and extra BED region.
* Low-coverage segments with exon numbers and HGVS c. positions on the MANE transcript.
* Any number of samples in one run. With two or more samples, the workbook gives the mean of each
  value across samples by default; each sample's own values and sample-by-gene matrices are optional.
* An input check that flags files already filtered by MAPQ, binned base qualities, unmarked
  duplicates, and lossy CRAM.
* Optional: % of each target inside the capture design BED, depth before the MAPQ filter (shows
  paralog and pseudogene regions), and sample-by-exon and sample-by-region matrices.

## Installation

Download the file for your system from the
[Releases page](https://github.com/oumarkme/GeneCov/releases). No further software is required.

| System | File |
|---|---|
| Windows, x64 | `GeneCov_v0.3.0_windows_x64.exe` |
| Windows, ARM64 | `GeneCov_v0.3.0_windows_arm64.exe` |
| macOS, Apple Silicon | `GeneCov_v0.3.0_macos_arm64.app.zip` |
| Linux, x64 (command line) | `GeneCov_v0.3.0_linux_x64` |

The programs are not code-signed, so each system warns at the first start. Windows: select
"More info", then "Run anyway". macOS: open the app once, then select **Open Anyway** in System
Settings, Privacy & Security.

## Quick start

1. Start the program. The interface opens in the default web browser.
2. Add BAM or CRAM files, or a sample list. A CRAM file also needs its reference FASTA.
3. Enter gene symbols, one per line (for example `BRCA2`, `LDLR`, `GBA`).
4. Keep the defaults (MANE Select coding exons ± 10 bases, MAPQ ≥ 20, base quality ≥ 20) and
   select **RUN**.

GeneCov saves the workbook to the Downloads folder by default. Closing the browser tab ends the program.

The same run from the command line:

```sh
GeneCov run -i sample1.bam -i sample2.cram -r GRCh38.fa -g genes.txt -o coverage.xlsx
```

`GeneCov lookup BRCA2` prints the gene body and exon coordinates (1-based) without reading any
alignment file:

```text
BRCA2	ENSG00000139618.19	13:32315086-32400268	+	symbol
  ENST00000380152.8	NM_000059.4	MANE Select; Ensembl canonical	CDS [32316461,32398770]
    exon 1	32315508-32315667	160 bp
    exon 2	32316422-32316527	106 bp
```

`GeneCov run --help` lists all options; they match the choices in the interface.

## The same result with samtools

GeneCov counts depth with the rules of `samtools depth` 1.25, so its per-base depth can be
reproduced with samtools alone. `GeneCov targets` writes the exact regions GeneCov counts:

```sh
# 1. Target regions (MANE Select coding exons ± 10 bases), one BED line per exon.
GeneCov targets -g genes.txt --chr > targets.bed
# 2. Depth at every target base with GeneCov's default filters. The default flag filter of
#    samtools depth already excludes unmapped, secondary, QC-fail, and duplicate reads.
samtools depth -a -b targets.bed -Q 20 -q 20 -s sample.bam > depth.tsv
#    For CRAM, add: --reference GRCh38.fa
# 3. Mean depth and % of bases at >= 20x for each exon target.
awk -v min=20 'NR == FNR { d[$1 ":" $2] = $3; next }
  { n = s = p = 0
    for (i = $2 + 1; i <= $3; i++) { x = d[$1 ":" i] + 0; s += x; n++; if (x >= min) p++ }
    printf "%s\t%d\t%d\t%s\t%.2f\t%.2f\n", $1, $2 + 1, $3, $4, s / n, 100 * p / n }' \
  depth.tsv targets.bed > exons.tsv
```

| GeneCov setting | samtools depth option |
|---|---|
| Minimum MAPQ 20, base quality 20 | `-Q 20 -q 20` |
| Overlapping mates counted once | `-s` |
| Count deletions as covered | `-J` |
| Keep duplicates | `-g DUP` |
| Exclude supplementary alignments | `-G SUPPLEMENTARY` |

Gene-level values in GeneCov use the union of a gene's exon targets, so bases where two padded
exon targets overlap count once. GeneCov reads the file once for all genes and samples it is
given, adds the statistics, exon numbers, and HGVS positions, and checks the input files.

## Input

| Item | Requirement |
|---|---|
| Alignments | Coordinate-sorted BAM or CRAM aligned to GRCh38 (contig names `chr1` or `1`). No index is needed: each file is read once from start to end. |
| Sample list | Text file with one path per line, or `label<TAB>path`. |
| Reference | FASTA, required for CRAM; a missing `.fai` index is built in memory. |
| Genes | One per line, or separated by commas. A transcript after the gene (`LDLR NM_000527`) selects that transcript. |
| Gene models | Built in, or your own GTF or GFF3 (plain or gzip), for example for GRCh37. |
| BED regions | Optional extra regions, such as pharmacogenomic sites; 0-based start. |
| Capture BED | Optional: the capture design of the exome kit, to report how much of each target it contains. |

## Output

| Sheet | Contents |
|---|---|
| Genes | One row per sample and gene: depth statistics, pass or fail, bases and exons below the pass depth, notes. |
| Exons | One row per sample and exon, with the exon number on the transcript. |
| Low coverage | Each run of bases below the pass depth, with exon and HGVS position. |
| Regions | One row per sample and BED region. |
| … all samples | With several samples: the mean of each statistic, the lowest sample, and the samples passing. |
| Matrix | Gene by sample: % at the pass depth and mean depth (with values for each sample). Optional exon and region matrices. |
| Input QC | Read counts, MAPQ and base-quality checks, and warnings for each file. |
| Gene lookup, Settings | How each gene was found, and every setting of the run. |

With one sample, the workbook holds that sample's values. With two or more samples, it holds by
default only the summaries across samples (the "all samples" sheets), with Input QC, Gene lookup,
and Settings. Tick "Values for each sample" (`--per-sample`) to add the Genes, Exons, Low coverage,
and Regions sheets for every sample and the gene-by-sample matrices.

Optional columns: `% in capture` (with a capture BED), and `Mean depth, any MAPQ` with
`% of depth with MAPQ < N` (option `--any-mapq`). A high share of low-MAPQ depth marks paralog
and pseudogene regions, such as *SMN1* and *SMN2*, where short reads cannot be placed uniquely.

Text output (`-o name.tsv`) writes one file per sheet and has no row limit; Excel allows
1,048,575 rows per sheet.

### Damaged files and a mismatched reference

A run always finishes. A file that cannot be opened is reported as an error for that sample, and
the other samples are counted. When part of a file cannot be read, GeneCov skips that part and
counts the rest. Examples are a CRAM slice whose reference sequence differs from the FASTA you
chose, a contig the FASTA lacks, a damaged record, and a file cut short. Every gene, exon, and
region that touches a skipped part is marked "not counted" and shows no statistics, rather than
a false low depth. The Input QC sheet lists each reason and where it occurred. For complete
results from such a CRAM, use the exact reference it was made with; its `@PG` header lines
usually name it.

## Methods

1. Gene names are matched in this order: gene ID, transcript ID or RefSeq accession, current
   symbol, then HGNC previous and alias symbols. A gene without a MANE Select transcript falls
   back to the Ensembl canonical transcript, with a note.
2. Target regions are built from the chosen transcripts, padded, and merged. Coding regions
   include the stop codon, as the Ensembl translation does (Ensembl GTF `CDS` lines omit it).
3. GeneCov reads each file once from start to end and counts depth at every target base with the
   rules of `samtools depth` 1.25: the default flag filter (unmapped, secondary, QC-fail, and
   duplicate reads excluded), minimum MAPQ and base quality, and overlapping mates counted once.
   The rules are written out in [docs/depth_spec.md](docs/depth_spec.md). BGZF blocks and CRAM
   containers are decoded in parallel ([noodles](https://github.com/zaeleus/noodles)), and up to
   8 workers count depth. All records with one read name go to the same worker, in file order,
   so the overlap correction sees every mate pair exactly as samtools does.
4. Statistics are computed for each gene, exon, and region. Summaries across samples take the mean
   of each statistic.

### Validation

GeneCov depth was compared with `samtools depth` 1.25 at every target position
([RESULTS.md](RESULTS.md)):

| Data | Comparisons | Positions | Differing |
|---|---|---|---|
| Real exome BAM, 20 files, up to 42 option sets | 162 | 601,196,418 | 0 |
| Real exome CRAM, 5 files | 72 | 267,198,408 | 0 |
| CRAM with lossy read names, 1 file | 6 | 986,958 | 0 |
| Random BAM and CRAM files, 100 seeds × 42 option sets | 8,400 | 18,062,856 | 0 |
| Total | 8,640 | 887,444,640 | 0 |

On one exome BAM with a panel of 1,491 genes, all gene, exon, and region statistics and all 535
low-coverage segments equaled the values recomputed from `samtools depth` output. The BAM held
182 million records (9.4 GB). GeneCov took 43 to 49 s with 16 threads and 56 s with 8 threads;
`samtools depth` took 156 s. The option `--any-mapq` adds 25% to 40%.

### Limitations

* The built-in gene models are for GRCh38 only; other builds need your own GTF or GFF3.
* Base qualities binned by the sequencer (for example 2, 12, 24, 40) make a threshold of 20 act as
  24; the Input QC sheet reports this.
* Unmapped reads are always excluded, unlike `samtools depth -g UNMAP`.
* The macOS, Windows ARM64, and Linux programs are built by the release workflow but have not been
  run on those systems.

## Build and test

Rust 1.100 (pinned in `rust-toolchain.toml`).

```sh
cargo test --workspace --release
cargo run --release -p genecov                  # opens the interface
scripts/build_windows.sh x64                    # Windows exe from Linux; requires cargo-xwin
```

The scripts in `scripts/` compare GeneCov with samtools in a container (`parity_*.sh`) and rebuild
the Windows program. Pushing a tag `vX.Y.Z` makes GitHub Actions test the code, build the
programs, and publish a release.

## License and contact

Copyright (C) 2026 Jen-Hsiang Ou. GeneCov is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by the Free Software Foundation,
either version 3 of the License, or (at your option) any later version. See `LICENSE`, and
`THIRD_PARTY_NOTICES.md` for the components and data it includes.

GeneCov is for research use and is not a diagnostic device. Report problems and questions in the
[Issues](https://github.com/oumarkme/GeneCov/issues) of the repository. Project page:
<https://oumarkme.github.io/GeneCov/>.
