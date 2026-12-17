# Third-party notices

## Software

The programs statically link open-source Rust crates, for example `noodles`, `rust_xlsxwriter`,
`ruzstd`, `flate2`, `tiny_http`, `serde_json`, `open`, and `rfd`. Checked with `cargo metadata` for
Windows x64 on 2026-12-17 (90 packages): MIT, Apache-2.0, Zlib, Unlicense, CC0, 0BSD, MIT-0,
Unicode-3.0, or the bzip2 license (`libbz2-rs-sys`). `Cargo.lock` fixes the versions. All of these
licenses allow combination with GPL-3.0.

samtools is not included, linked, or called by GeneCov. GeneCov reimplements the counting rules of
`samtools depth` 1.25 (MIT/Expat license), described in `docs/depth_spec.md`, and the test scripts
use samtools as an external reference.

## Gene annotation data

The program contains a compressed table of gene models built from these public sources:

* Ensembl gene set 2026_04 for GRCh38.p14 (GCA_000001405.29), GFF3:
  <https://ftp.ebi.ac.uk/pub/ensemblorganisms/>. Terms: <https://www.ensembl.org/info/about/legal/>.
* HGNC complete set (downloaded 2026-12-17) for current, previous, and alias gene symbols:
  <https://www.genenames.org/>. Terms: <https://www.genenames.org/about/license/>.
* NCBI MANE GRCh38 v1.5 summary for the RefSeq accessions of MANE transcripts:
  <https://ftp.ncbi.nlm.nih.gov/refseq/MANE/>. Terms: <https://www.ncbi.nlm.nih.gov/home/about/policies/>.

GeneCov itself is released under GPL-3.0-or-later (see `LICENSE`).
