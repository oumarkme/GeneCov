// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Command line: `GeneCov run ...`, `GeneCov lookup ...`, and `GeneCov targets ...`, without
//! the browser.

use std::path::{Path, PathBuf};
use std::sync::atomic::AtomicBool;

use genecov_core::regions::{Choice, Mode};
use genecov_core::report::{self, OutFormat};
use genecov_core::run::{self, default_threads, label_from_path, parse_sample_list, Sample};
use genecov_core::stats::PassRule;

use crate::setup::{self, Settings};

const RUN_HELP: &str = "\
GeneCov run: read depth of genes and exons in BAM or CRAM files.

Input (at least one file; a gene list, a BED file, or both):
  -i, --input FILE        BAM or CRAM file (repeat for more)
  --samples FILE          list of files: one per line, or label<TAB>path
  -r, --reference FASTA   reference genome (needed for CRAM)
  -g, --genes FILE        gene symbols or IDs; 'GENE NM_xxx' picks a transcript
  --gene NAME             one gene (repeat for more)
  --gtf FILE              gene models from this GTF or GFF3 instead of the built-in Ensembl 2026_04
  -b, --bed FILE          regions to count as well (for example PGx sites)

Regions:
  --mode M                cds (default), exons, transcript, gene
  --transcripts T         mane (default), mane_clinical, canonical, all
  --pad N                 bases added on each side (default 10)

Filters (samtools depth rules):
  --min-mapq N            default 20
  --min-bq N              default 20
  --no-overlap-correction count both mates where they overlap (samtools depth without -s)
  --count-deletions       count deletions as covered (samtools depth -J)
  --keep-duplicates       do not exclude reads marked as duplicates
  --exclude-supplementary exclude supplementary alignments

Summary:
  --thresholds LIST       depth thresholds, default 1,10,20,30,50,100
  --pass-depth N          default 20
  --pass-pct P            default 95: a region passes when >= P% of bases have >= N reads
  --capture BED           capture design: adds the % of each gene, exon, and region inside it
  --any-mapq              also count depth with no MAPQ filter (other filters unchanged): adds the
                          mean depth at any MAPQ and the % of it removed by --min-mapq, which is
                          high in paralogous or pseudogene regions; takes about a third longer
  --per-sample            with several samples, also write each sample's own values (Genes, Exons,
                          Low coverage, and Regions sheets, and sample-by-gene matrices); by
                          default only the summaries across samples are written
  --matrices              also write sample-by-exon and sample-by-region tables of mean depth
                          and % of bases at the pass depth

Output:
  -o, --output PATH       file.xlsx, or a name ending in .tsv for text files (default genecov.xlsx)
  -t, --threads N         default: half the CPUs, at most 16
";

const TARGETS_HELP: &str = "\
GeneCov targets: the target regions GeneCov counts for a gene list, as BED (0-based start), one
line per exon target (or per region for --mode transcript or gene). Use it to repeat a GeneCov run
with samtools depth.

  GeneCov targets (-g FILE | --gene NAME ...) [--gtf FILE] [--mode M] [--transcripts T] [--pad N]
                  [--chr]

  --mode, --transcripts, --pad   as in GeneCov run (defaults: cds, mane, 10)
  --chr                          contig names with 'chr' (chr1, chrM), as in UCSC-style references
";

const LOOKUP_HELP: &str = "\
GeneCov lookup: gene body and exons of genes, 1-based, from the built-in annotation.

  GeneCov lookup [--gtf FILE] [--transcripts T] [--bed] GENE [GENE ...]

  --bed   print the exons as BED (0-based start) instead of a table
";

fn value(args: &[String], i: &mut usize) -> Result<String, String> {
    *i += 1;
    args.get(*i)
        .cloned()
        .ok_or_else(|| format!("{} needs a value.", args[*i - 1]))
}

fn number<T: std::str::FromStr>(v: &str, what: &str) -> Result<T, String> {
    v.parse()
        .map_err(|_| format!("{what} must be a number; got '{v}'."))
}

pub fn main(args: &[String]) -> i32 {
    let res = match args.first().map(String::as_str) {
        Some("run") => cmd_run(&args[1..]),
        Some("lookup") => cmd_lookup(&args[1..]),
        Some("targets") => cmd_targets(&args[1..]),
        _ => Err("Commands: run, lookup, targets.".into()),
    };
    match res {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("Error: {e}");
            1
        }
    }
}

fn cmd_run(args: &[String]) -> Result<(), String> {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{RUN_HELP}");
        return Ok(());
    }
    let mut s = Settings {
        samples: Vec::new(),
        reference: None,
        genes: String::new(),
        gtf: None,
        bed: None,
        region: setup::default_region(),
        depth: setup::default_depth(),
        thresholds: setup::DEFAULT_THRESHOLDS.to_vec(),
        pass: PassRule {
            depth: 20,
            pct: 95.0,
        },
        matrices: false,
        per_sample: false,
        capture: None,
        any_mapq: false,
        threads: default_threads(),
    };
    let (mut dups, mut supp) = (true, false);
    let mut output = PathBuf::from("genecov.xlsx");
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-i" | "--input" => {
                let p = PathBuf::from(value(args, &mut i)?);
                s.samples.push(Sample {
                    label: label_from_path(&p),
                    path: p,
                });
            }
            "--samples" => {
                let p = PathBuf::from(value(args, &mut i)?);
                let text = std::fs::read_to_string(&p)
                    .map_err(|e| format!("Cannot read {}: {e}", p.display()))?;
                s.samples.extend(parse_sample_list(&text, p.parent())?);
            }
            "-r" | "--reference" => s.reference = Some(value(args, &mut i)?.into()),
            "-g" | "--genes" => {
                let p = value(args, &mut i)?;
                let text =
                    std::fs::read_to_string(&p).map_err(|e| format!("Cannot read {p}: {e}"))?;
                s.genes.push_str(&text);
                s.genes.push('\n');
            }
            "--gene" => {
                s.genes.push_str(&value(args, &mut i)?);
                s.genes.push('\n');
            }
            "--gtf" => s.gtf = Some(value(args, &mut i)?.into()),
            "-b" | "--bed" => s.bed = Some(value(args, &mut i)?.into()),
            "--mode" => {
                let v = value(args, &mut i)?;
                s.region.mode = Mode::parse(&v).ok_or(format!("Unknown --mode '{v}'."))?;
            }
            "--transcripts" => {
                let v = value(args, &mut i)?;
                s.region.choice =
                    Choice::parse(&v).ok_or(format!("Unknown --transcripts '{v}'."))?;
            }
            "--pad" => s.region.pad = number(&value(args, &mut i)?, "--pad")?,
            "--min-mapq" => s.depth.min_mapq = number(&value(args, &mut i)?, "--min-mapq")?,
            "--min-bq" => s.depth.min_bq = number(&value(args, &mut i)?, "--min-bq")?,
            "--no-overlap-correction" => s.depth.remove_overlaps = false,
            "--count-deletions" => s.depth.count_deletions = true,
            "--keep-duplicates" => dups = false,
            "--exclude-supplementary" => supp = true,
            "--thresholds" => s.thresholds = setup::parse_thresholds(&value(args, &mut i)?)?,
            "--pass-depth" => s.pass.depth = number(&value(args, &mut i)?, "--pass-depth")?,
            "--pass-pct" => s.pass.pct = number(&value(args, &mut i)?, "--pass-pct")?,
            "--matrices" => s.matrices = true,
            "--per-sample" => s.per_sample = true,
            "--capture" => s.capture = Some(value(args, &mut i)?.into()),
            "--any-mapq" => s.any_mapq = true,
            "-o" | "--output" => output = value(args, &mut i)?.into(),
            "-t" | "--threads" => s.threads = number(&value(args, &mut i)?, "--threads")?,
            _ => return Err(format!("Unknown option '{a}' (see GeneCov run --help).")),
        }
        i += 1;
    }
    if s.region.pad < 0 {
        return Err("--pad cannot be negative.".into());
    }
    setup::set_exclusions(&mut s.depth, dups, supp);
    let (dir, stem, format) = split_output(&output);
    if !dir.is_dir() {
        return Err(format!(
            "The output folder does not exist: {}",
            dir.display()
        ));
    }
    let job = setup::build_job(&s, None)?;
    eprintln!(
        "{} sample(s), {} gene(s), {} BED region(s), {} not found, {} thread(s)",
        job.samples.len(),
        job.genes.len(),
        job.regions.len(),
        job.not_found.len(),
        job.threads
    );
    for m in &job.not_found {
        eprintln!("  not found: {}", m.query);
    }
    let cancel = AtomicBool::new(false);
    let results = run::run(&job, &|m| eprintln!("{m}"), &|_, _| {}, &cancel)?;
    let tables = report::tables(&job, &results, env!("CARGO_PKG_VERSION"));
    for f in report::write(&dir, &stem, format, &tables)? {
        eprintln!("Saved {}", f.display());
    }
    if results.iter().any(|r| r.error.is_some()) {
        return Err("Some samples failed; see the Input QC sheet.".into());
    }
    Ok(())
}

/// Folder, file stem, and format of an output path (`.tsv` gives text files).
fn split_output(p: &Path) -> (PathBuf, String, OutFormat) {
    let dir = p
        .parent()
        .filter(|d| !d.as_os_str().is_empty())
        .map(Path::to_path_buf)
        .unwrap_or_else(|| PathBuf::from("."));
    let name = p
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| "genecov".into());
    if let Some(st) = name.strip_suffix(".tsv") {
        (dir, st.to_string(), OutFormat::Tsv)
    } else {
        (
            dir,
            name.strip_suffix(".xlsx").unwrap_or(&name).to_string(),
            OutFormat::Xlsx,
        )
    }
}

fn cmd_targets(args: &[String]) -> Result<(), String> {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{TARGETS_HELP}");
        return Ok(());
    }
    let (mut gtf, mut chr, mut genes) = (None, false, String::new());
    let mut region = setup::default_region();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-g" | "--genes" => {
                let p = value(args, &mut i)?;
                genes.push_str(
                    &std::fs::read_to_string(&p).map_err(|e| format!("Cannot read {p}: {e}"))?,
                );
                genes.push('\n');
            }
            "--gene" => {
                genes.push_str(&value(args, &mut i)?);
                genes.push('\n');
            }
            "--gtf" => gtf = Some(PathBuf::from(value(args, &mut i)?)),
            "--mode" => {
                let v = value(args, &mut i)?;
                region.mode = Mode::parse(&v).ok_or(format!("Unknown --mode '{v}'."))?;
            }
            "--transcripts" => {
                let v = value(args, &mut i)?;
                region.choice = Choice::parse(&v).ok_or(format!("Unknown --transcripts '{v}'."))?;
            }
            "--pad" => region.pad = number(&value(args, &mut i)?, "--pad")?,
            "--chr" => chr = true,
            a => {
                return Err(format!(
                    "Unknown option '{a}' (see GeneCov targets --help)."
                ))
            }
        }
        i += 1;
    }
    if region.pad < 0 {
        return Err("--pad cannot be negative.".into());
    }
    let ann = setup::annotation(gtf.as_deref(), None)?;
    let queries = genecov_core::regions::parse_gene_list(&genes);
    let (targets, not_found) = genecov_core::regions::build(&ann, &queries, &region)?;
    for n in &not_found {
        eprintln!("{}: {}", n.query, n.reason);
    }
    let contig = |c: &str| {
        let bare = c.strip_prefix("chr").unwrap_or(c);
        match (chr, bare) {
            (true, "MT" | "M") => "chrM".to_string(),
            (true, _) => format!("chr{bare}"),
            (false, _) => c.to_string(),
        }
    };
    for g in &targets {
        let c = contig(&g.gene().contig);
        let sym = &g.gene().symbol;
        if g.exons.is_empty() {
            for &(s, e) in &g.intervals {
                println!("{c}\t{s}\t{e}\t{sym}");
            }
        } else {
            for x in &g.exons {
                println!(
                    "{c}\t{}\t{}\t{sym}_{}_exon{}",
                    x.start, x.end, x.transcript, x.number
                );
            }
        }
    }
    Ok(())
}

fn cmd_lookup(args: &[String]) -> Result<(), String> {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{LOOKUP_HELP}");
        return Ok(());
    }
    let (mut gtf, mut bed, mut names) = (None, false, Vec::new());
    let mut region = setup::default_region();
    region.pad = 0;
    region.mode = Mode::Exons;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--gtf" => gtf = Some(PathBuf::from(value(args, &mut i)?)),
            "--bed" => bed = true,
            "--transcripts" => {
                let v = value(args, &mut i)?;
                region.choice = Choice::parse(&v).ok_or(format!("Unknown --transcripts '{v}'."))?;
            }
            a => names.push(a.to_string()),
        }
        i += 1;
    }
    let ann = setup::annotation(gtf.as_deref(), None)?;
    for n in &names {
        let v = setup::describe_gene(&ann, n, &region)?;
        if let Some(e) = v.get("error").and_then(|e| e.as_str()) {
            eprintln!("{e}");
            continue;
        }
        let gs = |k: &str| v[k].as_str().unwrap_or("").to_string();
        if !bed {
            println!(
                "{}\t{}\t{}:{}-{}\t{}\t{}",
                gs("symbol"),
                gs("id"),
                gs("contig"),
                v["start"],
                v["end"],
                gs("strand"),
                gs("how")
            );
        }
        for t in v["transcripts"].as_array().into_iter().flatten() {
            let tid = t["id"].as_str().unwrap_or("");
            if !bed {
                println!(
                    "  {tid}\t{}\t{}\tCDS {}",
                    t["refseq"].as_str().unwrap_or(""),
                    t["tags"].as_str().unwrap_or(""),
                    t["cds"]
                );
            }
            for x in t["exons"].as_array().into_iter().flatten() {
                let (s0, e0) = (
                    x["start"].as_i64().unwrap_or(0),
                    x["end"].as_i64().unwrap_or(0),
                );
                if bed {
                    println!(
                        "{}\t{}\t{e0}\t{}_{}_exon{}",
                        gs("contig"),
                        s0 - 1,
                        gs("symbol"),
                        tid,
                        x["number"]
                    );
                } else {
                    println!("    exon {}\t{s0}-{e0}\t{} bp", x["number"], x["length"]);
                }
            }
        }
    }
    Ok(())
}
