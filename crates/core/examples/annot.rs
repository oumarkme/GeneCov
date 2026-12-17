// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Annotation checks.
//!   annot builtin-text                 prints the built-in annotation (compact text)
//!   annot convert <GTF|GFF3>           converts a gene file and prints the compact text
//!   annot build <GTF|GFF3> <HGNC complete set> <MANE summary.gz> <label>
//!                                      prints the text of the built-in annotation: gene models,
//!                                      RefSeq accessions of MANE transcripts, HGNC symbols
//!   annot lookup <query> [<query>...]  prints gene span, transcripts, and exons (1-based)

use std::collections::HashMap;
use std::io::{BufRead, BufReader};
use std::time::Instant;

use genecov_core::annotation::{decompress, Annotation, BUILTIN};

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        Some("builtin-text") => print!("{}", decompress(BUILTIN)?),
        Some("convert") => {
            let t0 = Instant::now();
            let refseq = Annotation::builtin()?.refseq_map();
            let a = Annotation::from_gene_file(std::path::Path::new(&args[1]), &refseq)?;
            eprintln!("{} genes in {:.1} s", a.len(), t0.elapsed().as_secs_f64());
            print!("{}", a.compact_text());
        }
        Some("build") => {
            let [_, gene_file, hgnc, mane, label] = &args[..] else {
                return Err("annot build <gene file> <HGNC> <MANE summary.gz> <label>".into());
            };
            let gz = std::fs::File::open(mane).map_err(|e| e.to_string())?;
            let mut lines = BufReader::new(flate2::read::GzDecoder::new(gz)).lines();
            let head: Vec<String> = lines
                .next()
                .ok_or("empty MANE file")?
                .map_err(|e| e.to_string())?
                .trim_start_matches('#')
                .split('\t')
                .map(String::from)
                .collect();
            let col = |n: &str| head.iter().position(|h| h == n).ok_or(format!("no {n}"));
            let (ens, rs) = (col("Ensembl_nuc")?, col("RefSeq_nuc")?);
            let mut refseq = HashMap::new();
            for l in lines {
                let l = l.map_err(|e| e.to_string())?;
                let f: Vec<&str> = l.split('\t').collect();
                refseq.insert(genecov_core::annotation::key(f[ens]), f[rs].to_string());
            }
            let a = Annotation::from_gene_file(std::path::Path::new(gene_file), &refseq)?;
            let text = a.compact_text();
            let body = text.split_once("\n#biotypes").map(|x| x.1).ok_or("bad text")?;
            print!("#genecov-annotation 1\n#source {label}\n#biotypes{body}");
            // HGNC symbols, previous symbols, and aliases of approved genes with an Ensembl ID.
            let hg = std::fs::read_to_string(hgnc).map_err(|e| e.to_string())?;
            let mut it = hg.lines();
            let head: Vec<&str> = it.next().ok_or("empty HGNC file")?.split('\t').collect();
            let col = |n: &str| head.iter().position(|h| *h == n).ok_or(format!("no {n}"));
            let (st, gid) = (col("status")?, col("ensembl_gene_id")?);
            let cols = [("hgnc", col("symbol")?), ("prev", col("prev_symbol")?), ("alias", col("alias_symbol")?)];
            let (mut n_rs, mut n_syn) = (0, 0);
            for l in it {
                let f: Vec<&str> = l.split('\t').collect();
                let g = f.get(gid).copied().unwrap_or("");
                if f.get(st) != Some(&"Approved") || g.is_empty() {
                    continue;
                }
                for (kind, c) in cols {
                    for s in f.get(c).copied().unwrap_or("").trim_matches('"').split('|') {
                        if !s.is_empty() {
                            println!("S\t{s}\t{g}\t{kind}");
                            n_syn += 1;
                        }
                    }
                }
            }
            for l in body.lines().filter(|l| l.starts_with("T\t")) {
                if l.split('\t').nth(5).is_some_and(|x| !x.is_empty()) {
                    n_rs += 1;
                }
            }
            let mane = body
                .lines()
                .filter(|l| l.starts_with("T\t"))
                .filter(|l| l.split('\t').nth(4).is_some_and(|f| f.contains('M') || f.contains('P')))
                .count();
            eprintln!(
                "{} genes, {} transcripts, {mane} MANE ({n_rs} with RefSeq), {n_syn} HGNC symbols",
                a.len(),
                body.lines().filter(|l| l.starts_with("T\t")).count()
            );
        }
        Some("lookup") => {
            let t0 = Instant::now();
            let a = Annotation::builtin()?;
            eprintln!(
                "loaded {} genes in {:.2} s",
                a.len(),
                t0.elapsed().as_secs_f64()
            );
            let t1 = Instant::now();
            for q in &args[1..] {
                match a.find(q, None)? {
                    None => println!("{q}\tnot found"),
                    Some(f) => {
                        let g = &f.gene;
                        println!(
                            "{q}\t{}\t{}\t{}:{}-{}\t{}\t{}\t{} transcripts\tothers: {}",
                            g.symbol,
                            g.id,
                            g.contig,
                            g.start + 1,
                            g.end,
                            if g.strand < 0 { '-' } else { '+' },
                            f.how,
                            g.transcripts.len(),
                            f.others.join("; ")
                        );
                        for t in g
                            .transcripts
                            .iter()
                            .filter(|t| t.mane_select || t.mane_plus_clinical)
                        {
                            let ex: Vec<String> = t
                                .exons
                                .iter()
                                .map(|(s, e)| format!("{}-{}", s + 1, e))
                                .collect();
                            println!(
                                "\t{}\t{}\t{}\tCDS {:?}\t{} exons: {}",
                                t.id,
                                t.refseq,
                                t.tags(),
                                t.cds.map(|(s, e)| (s + 1, e)),
                                ex.len(),
                                ex.join(",")
                            );
                        }
                    }
                }
            }
            eprintln!("lookups in {:.3} ms", t1.elapsed().as_secs_f64() * 1000.0);
        }
        _ => return Err("usage: annot builtin-text | convert <file> | build <file> <HGNC> <MANE> <label> | lookup <query>...".into()),
    }
    Ok(())
}
