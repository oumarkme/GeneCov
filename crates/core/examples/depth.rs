// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Parity tool: prints `contig<TAB>pos<TAB>depth` (1-based) for every BED position, like
//! `samtools depth -a -b BED` but also on contigs without reads.
//!
//! Usage: depth [-Q INT] [-q INT] [-s] [-J] [-l INT] [-g FLAGS] [-G FLAGS] [--incl-flags FLAGS]
//!        [--require-flags FLAGS] [--reference FASTA] [-@ THREADS] -b BED IN.bam|IN.cram

use std::io::{BufWriter, Write};
use std::path::PathBuf;

use genecov_core::depth::{count_file, DepthOptions};
use genecov_core::input::{reference_repository, Alignment};
use genecov_core::{bed, targets::Targets};

fn flags(s: &str) -> u16 {
    let s = s.trim();
    if let Some(h) = s.strip_prefix("0x") {
        return u16::from_str_radix(h, 16).expect("bad hex flag");
    }
    if let Ok(v) = s.parse() {
        return v;
    }
    s.split(',')
        .map(|w| match w {
            "PAIRED" => 0x1,
            "PROPER_PAIR" => 0x2,
            "UNMAP" => 0x4,
            "MUNMAP" => 0x8,
            "REVERSE" => 0x10,
            "MREVERSE" => 0x20,
            "READ1" => 0x40,
            "READ2" => 0x80,
            "SECONDARY" => 0x100,
            "QCFAIL" => 0x200,
            "DUP" => 0x400,
            "SUPPLEMENTARY" => 0x800,
            _ => panic!("unknown flag {w}"),
        })
        .fold(0, |a, b| a | b)
}

fn main() {
    let mut opt = DepthOptions::default();
    let (mut bed_path, mut input, mut reference, mut threads) = (None, None, None, 4usize);
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        let mut val = || args.next().expect("missing option value");
        match a.as_str() {
            "-Q" => opt.min_mapq = val().parse().unwrap(),
            "-q" => opt.min_bq = val().parse().unwrap(),
            "-l" => opt.min_len = val().parse().unwrap(),
            "-s" => opt.remove_overlaps = true,
            "-J" => opt.count_deletions = true,
            "-g" => opt.excl_flags &= !flags(&val()),
            "-G" => opt.excl_flags |= flags(&val()),
            "--incl-flags" => opt.incl_flags |= flags(&val()),
            "--require-flags" => opt.require_flags |= flags(&val()),
            "-b" => bed_path = Some(PathBuf::from(val())),
            "--reference" => reference = Some(PathBuf::from(val())),
            "-@" => threads = val().parse().unwrap(),
            _ => input = Some(PathBuf::from(a)),
        }
    }
    let (bed_path, input) = (bed_path.expect("-b BED"), input.expect("input file"));
    let run = || -> Result<(), String> {
        let text = std::fs::read_to_string(&bed_path).map_err(|e| e.to_string())?;
        let recs = bed::parse(&text)?;
        let aln = Alignment::open(&input)?;
        let ivs: Vec<_> = recs
            .into_iter()
            .map(|r| (r.contig, r.start, r.end))
            .collect();
        let t = Targets::from_intervals(&aln.contigs(), &ivs)?;
        let repo = reference.as_deref().map(reference_repository).transpose()?;
        // The app's path: several workers, reads split by name (see depth::count_file).
        let shards = genecov_core::depth::shard_count(threads, &t, 1);
        let counted = count_file(&aln, threads, repo.as_ref(), &t, &[opt], shards, |_| Ok(()))?;
        // Parity needs every record: an unreadable one is an error here.
        if let Some(g) = counted.gaps.first() {
            return Err(g.reason.clone());
        }
        let c = &counted.counters[0];
        eprintln!(
            "records used {}, filtered {}, {shards} workers",
            c.n_used, c.n_filtered
        );
        let d = c.depth();
        let names = t.contig_names();
        let mut out = BufWriter::new(std::io::stdout().lock());
        for (tid, p, k) in t.positions() {
            writeln!(out, "{}\t{}\t{}", names[tid], p + 1, d[k]).map_err(|e| e.to_string())?;
        }
        Ok(())
    };
    if let Err(e) = run() {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}
