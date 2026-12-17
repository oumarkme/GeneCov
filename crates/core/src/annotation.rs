// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Gene models: the built-in Ensembl annotation or a user GTF or GFF3, looked up by gene symbol,
//! gene ID, transcript ID, or RefSeq accession.
//!
//! Both sources are held in one compact, tab-separated text format (`emit` writes it; the
//! built-in file is made by `examples/annot.rs build`):
//!
//! * `#genecov-annotation 1`, `#source <text>`, `#biotypes <name,name,...>` header lines.
//! * `G id symbol biotype contig start length strand`: start 1-based, biotype an index into
//!   `#biotypes`.
//! * `T id name biotype flags refseq offset cds exons`: name `-201` means `<symbol>-201`; flags
//!   M (MANE Select), P (MANE Plus Clinical), C (Ensembl canonical), B (basic); offset of the
//!   transcript start from the gene start; cds `start,length` from the transcript start, stop
//!   codon included, or empty; exons as `gap,length,gap,length,...` from the transcript start.
//! * `S symbol gene_id hgnc|prev|alias`: HGNC symbols that point to a gene.
//!
//! Only gene lines are parsed when loading; the transcripts of a gene are parsed when it is
//! looked up. All coordinates returned are 0-based half-open.

use std::collections::HashMap;
use std::io::{BufRead, Read};

/// The annotation compiled into the program.
pub const BUILTIN: &[u8] = include_bytes!("../data/annotation-GRCh38-ensembl_2026_04.tsv.zst");

#[derive(Clone, Debug, PartialEq)]
pub struct Transcript {
    /// Transcript ID with version, for example `ENST00000380152.8`.
    pub id: String,
    pub name: String,
    pub biotype: String,
    pub mane_select: bool,
    pub mane_plus_clinical: bool,
    pub canonical: bool,
    pub basic: bool,
    /// RefSeq accession of a MANE transcript (empty otherwise).
    pub refseq: String,
    pub start: i64,
    pub end: i64,
    /// Coding bases including the stop codon.
    pub cds: Option<(i64, i64)>,
    /// Exons in genomic order.
    pub exons: Vec<(i64, i64)>,
}

impl Transcript {
    /// MANE Select, MANE Plus Clinical, or Ensembl canonical, for display.
    pub fn tags(&self) -> String {
        let mut t = Vec::new();
        if self.mane_select {
            t.push("MANE Select");
        }
        if self.mane_plus_clinical {
            t.push("MANE Plus Clinical");
        }
        if self.canonical {
            t.push("Ensembl canonical");
        }
        t.join("; ")
    }
}

#[derive(Clone, Debug)]
pub struct Gene {
    /// Gene ID with version, for example `ENSG00000139618.19`.
    pub id: String,
    pub symbol: String,
    pub biotype: String,
    /// Contig name as in the annotation (`13` in Ensembl, `chr13` in GENCODE).
    pub contig: String,
    pub start: i64,
    pub end: i64,
    /// +1 or -1.
    pub strand: i8,
    pub transcripts: Vec<Transcript>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SynonymKind {
    Approved,
    Previous,
    Alias,
}

struct Entry {
    id: String,
    symbol: String,
    biotype: u16,
    contig: String,
    start: i64,
    end: i64,
    strand: i8,
    /// Byte range of this gene's transcript lines in `text`.
    lines: (usize, usize),
}

/// A loaded annotation with its lookup tables.
pub struct Annotation {
    /// Where the gene models come from (release, files).
    pub source: String,
    text: String,
    biotypes: Vec<String>,
    genes: Vec<Entry>,
    by_id: HashMap<String, Vec<usize>>,
    by_symbol: HashMap<String, Vec<usize>>,
    /// Transcript ID or RefSeq accession, without version, to gene.
    by_transcript: HashMap<String, usize>,
    synonyms: HashMap<String, Vec<(String, SynonymKind)>>,
}

/// One gene found for a query, with how it was found.
#[derive(Clone, Debug)]
pub struct Found {
    pub gene: Gene,
    /// How the query was matched, for example "previous HGNC symbol".
    pub how: String,
    /// A transcript named in the query or on its line (ID or RefSeq), if any.
    pub transcript: Option<String>,
    /// Other genes the query could also mean.
    pub others: Vec<String>,
}

/// Upper case without a version suffix (`ENSG00000139618.19` -> `ENSG00000139618`).
pub fn key(s: &str) -> String {
    let s = s.trim();
    let base = match s.rsplit_once('.') {
        Some((b, v)) if !b.is_empty() && v.chars().all(|c| c.is_ascii_digit()) => b,
        _ => s,
    };
    base.to_ascii_uppercase()
}

/// Primary chromosomes (1-22, X, Y, MT, with or without `chr`) sort before scaffolds and patches.
fn is_primary(contig: &str) -> bool {
    let c = contig.strip_prefix("chr").unwrap_or(contig);
    matches!(c, "X" | "Y" | "M" | "MT") || c.parse::<u8>().is_ok_and(|n| (1..=22).contains(&n))
}

pub fn decompress(bytes: &[u8]) -> Result<String, String> {
    let mut src = bytes;
    let mut dec = ruzstd::decoding::StreamingDecoder::new(&mut src)
        .map_err(|e| format!("Cannot read the annotation: {e}"))?;
    let mut text = String::new();
    dec.read_to_string(&mut text)
        .map_err(|e| format!("Cannot read the annotation: {e}"))?;
    Ok(text)
}

pub fn compress(text: &str) -> Vec<u8> {
    ruzstd::encoding::compress_to_vec(text.as_bytes(), ruzstd::encoding::CompressionLevel::Fastest)
}

fn num(f: Option<&str>, line: usize) -> Result<i64, String> {
    f.and_then(|x| x.parse().ok())
        .ok_or_else(|| format!("Annotation line {line}: a number is missing or invalid."))
}

impl Annotation {
    /// The annotation compiled into the program.
    pub fn builtin() -> Result<Annotation, String> {
        Annotation::from_compact(decompress(BUILTIN)?)
    }

    /// Reads the compact text format.
    pub fn from_compact(text: String) -> Result<Annotation, String> {
        if !text.starts_with("#genecov-annotation 1") {
            return Err("Not a GeneCov annotation file.".into());
        }
        let mut a = Annotation {
            source: String::new(),
            text: String::new(),
            biotypes: Vec::new(),
            genes: Vec::new(),
            by_id: HashMap::new(),
            by_symbol: HashMap::new(),
            by_transcript: HashMap::new(),
            synonyms: HashMap::new(),
        };
        let mut off = 0usize;
        for (n, line) in text.split_inclusive('\n').enumerate() {
            let start = off;
            off += line.len();
            let line = line.trim_end_matches(['\n', '\r']);
            if let Some(rest) = line.strip_prefix("#source ") {
                a.source = rest.to_string();
                continue;
            }
            if let Some(rest) = line.strip_prefix("#biotypes ") {
                a.biotypes = rest.split(',').map(String::from).collect();
                continue;
            }
            let mut f = line.split('\t');
            match f.next() {
                Some("G") => {
                    let id = f.next().unwrap_or_default().to_string();
                    let symbol = f.next().unwrap_or_default().to_string();
                    let biotype = num(f.next(), n + 1)? as u16;
                    let contig = f.next().unwrap_or_default().to_string();
                    let s = num(f.next(), n + 1)? - 1;
                    let len = num(f.next(), n + 1)?;
                    let strand = if f.next() == Some("-") { -1 } else { 1 };
                    let i = a.genes.len();
                    a.by_id.entry(key(&id)).or_default().push(i);
                    if !symbol.is_empty() {
                        a.by_symbol
                            .entry(symbol.to_ascii_uppercase())
                            .or_default()
                            .push(i);
                    }
                    a.genes.push(Entry {
                        id,
                        symbol,
                        biotype,
                        contig,
                        start: s,
                        end: s + len,
                        strand,
                        lines: (off, off),
                    });
                }
                Some("T") => {
                    let i = a.genes.len().checked_sub(1).ok_or_else(|| {
                        format!("Annotation line {}: transcript before any gene.", n + 1)
                    })?;
                    a.genes[i].lines.1 = off;
                    if a.genes[i].lines.0 > start {
                        a.genes[i].lines.0 = start;
                    }
                    let id = f.next().unwrap_or_default();
                    a.by_transcript.insert(key(id), i);
                    let refseq = f.nth(3).unwrap_or_default();
                    if !refseq.is_empty() {
                        a.by_transcript.insert(key(refseq), i);
                    }
                }
                Some("S") => {
                    let sym = f.next().unwrap_or_default().to_ascii_uppercase();
                    let gid = f.next().unwrap_or_default().to_string();
                    let kind = match f.next() {
                        Some("hgnc") => SynonymKind::Approved,
                        Some("prev") => SynonymKind::Previous,
                        _ => SynonymKind::Alias,
                    };
                    a.synonyms.entry(sym).or_default().push((gid, kind));
                }
                _ => {}
            }
        }
        // A gene's transcript lines directly follow its gene line.
        for g in a.genes.iter_mut() {
            if g.lines.1 == g.lines.0 {
                g.lines = (0, 0);
            }
        }
        a.text = text;
        Ok(a)
    }

    /// Number of genes.
    pub fn len(&self) -> usize {
        self.genes.len()
    }

    pub fn is_empty(&self) -> bool {
        self.genes.is_empty()
    }

    /// The compact text, for saving a converted GTF.
    pub fn compact_text(&self) -> &str {
        &self.text
    }

    /// Adds the synonyms of another annotation (the built-in HGNC table to a user GTF).
    pub fn add_synonyms_from(&mut self, other: &Annotation) {
        for (k, v) in &other.synonyms {
            self.synonyms.entry(k.clone()).or_insert_with(|| v.clone());
        }
    }

    /// Full gene model of gene `i`.
    fn gene(&self, i: usize) -> Result<Gene, String> {
        let e = &self.genes[i];
        let mut transcripts = Vec::new();
        for line in self.text[e.lines.0..e.lines.1].lines() {
            if line.starts_with('T') {
                transcripts.push(self.transcript(line, e)?);
            }
        }
        Ok(Gene {
            id: e.id.clone(),
            symbol: e.symbol.clone(),
            biotype: self.biotype(e.biotype),
            contig: e.contig.clone(),
            start: e.start,
            end: e.end,
            strand: e.strand,
            transcripts,
        })
    }

    fn biotype(&self, code: u16) -> String {
        self.biotypes
            .get(code as usize)
            .cloned()
            .unwrap_or_default()
    }

    fn transcript(&self, line: &str, g: &Entry) -> Result<Transcript, String> {
        let bad = || format!("Annotation of {} is damaged.", g.id);
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            return Err(bad());
        }
        let n = |s: &str| s.parse::<i64>().map_err(|_| bad());
        let start = g.start + n(f[6])?;
        let cds = match f[7].split_once(',') {
            Some((a, b)) => {
                let s = start + n(a)?;
                Some((s, s + n(b)?))
            }
            None => None,
        };
        let mut exons = Vec::new();
        let mut at = start;
        let parts: Vec<&str> = f[8].split(',').collect();
        for pair in parts.chunks(2) {
            let [gap, len] = pair else { return Err(bad()) };
            let s = at + n(gap)?;
            at = s + n(len)?;
            exons.push((s, at));
        }
        let end = exons.last().map_or(start, |e| e.1);
        let name = match f[2].strip_prefix('-') {
            Some(suffix) => format!("{}-{suffix}", g.symbol),
            None => f[2].to_string(),
        };
        Ok(Transcript {
            id: f[1].to_string(),
            name,
            biotype: self.biotype(n(f[3])? as u16),
            mane_select: f[4].contains('M'),
            mane_plus_clinical: f[4].contains('P'),
            canonical: f[4].contains('C'),
            basic: f[4].contains('B'),
            refseq: f[5].to_string(),
            start,
            end,
            cds,
            exons,
        })
    }

    /// Orders candidate genes: primary chromosomes first, then protein-coding, then file order.
    fn rank(&self, mut v: Vec<usize>) -> Vec<usize> {
        let pc = self
            .biotypes
            .iter()
            .position(|b| b == "protein_coding")
            .map(|p| p as u16);
        v.sort_by_key(|&i| {
            let e = &self.genes[i];
            (!is_primary(&e.contig), Some(e.biotype) != pc, i)
        });
        v.dedup();
        v
    }

    fn found(&self, v: Vec<usize>, how: &str, transcript: Option<String>) -> Result<Found, String> {
        let v = self.rank(v);
        let gene = self.gene(v[0])?;
        let others = v[1..]
            .iter()
            .map(|&i| {
                let e = &self.genes[i];
                format!("{} {} ({})", e.symbol, key(&e.id), e.contig)
            })
            .collect();
        Ok(Found {
            gene,
            how: how.to_string(),
            transcript,
            others,
        })
    }

    /// Finds the gene for a symbol, gene ID, transcript ID, or RefSeq accession. A
    /// `transcript` given on the query's line is passed through to the result.
    ///
    /// Order: Ensembl gene ID, transcript ID or RefSeq accession, gene symbol, approved HGNC
    /// symbol, previous HGNC symbol, HGNC alias. Within one step, a gene on a primary chromosome
    /// and a protein-coding gene are preferred; the rest are listed in `others`.
    pub fn find(&self, query: &str, transcript: Option<&str>) -> Result<Option<Found>, String> {
        let q = query.trim();
        let k = key(q);
        let tx = transcript.map(String::from);
        if let Some(v) = self.by_id.get(&k) {
            return self.found(v.clone(), "gene ID", tx).map(Some);
        }
        if let Some(&i) = self.by_transcript.get(&k) {
            return self
                .found(vec![i], "transcript", tx.or_else(|| Some(q.to_string())))
                .map(Some);
        }
        let upper = q.to_ascii_uppercase();
        if let Some(v) = self.by_symbol.get(&upper) {
            return self.found(v.clone(), "symbol", tx).map(Some);
        }
        if let Some(syn) = self.synonyms.get(&upper) {
            for (kind, label) in [
                (SynonymKind::Approved, "HGNC approved symbol"),
                (SynonymKind::Previous, "previous HGNC symbol"),
                (SynonymKind::Alias, "HGNC alias"),
            ] {
                let mut v = Vec::new();
                for (gid, k2) in syn {
                    if *k2 == kind {
                        if let Some(ix) = self.by_id.get(&key(gid)) {
                            v.extend(ix);
                        }
                    }
                }
                if !v.is_empty() {
                    let mut f = self.found(v, label, tx)?;
                    if f.gene.symbol.eq_ignore_ascii_case(q) {
                        f.how = "symbol".into();
                    } else if kind == SynonymKind::Approved {
                        // A newer HGNC symbol than the annotation's release has.
                        f.how = format!("current HGNC symbol; {} in the annotation", f.gene.symbol);
                    } else {
                        f.how = format!("{label} of {}", f.gene.symbol);
                    }
                    return Ok(Some(f));
                }
            }
        }
        Ok(None)
    }

    /// Converts a GTF (Ensembl, GENCODE, or any GTF with exon lines) to an annotation.
    /// `refseq` maps transcript IDs without version to RefSeq accessions (from the built-in
    /// annotation). Genes keep the order of their first line; transcripts are sorted by start.
    pub fn from_gtf(
        reader: impl BufRead,
        source: &str,
        refseq: &HashMap<String, String>,
    ) -> Result<Annotation, String> {
        Annotation::from_compact(emit(read_gtf(reader)?, source, refseq))
    }

    /// Converts a GFF3 (Ensembl or GENCODE) to an annotation, as [`Annotation::from_gtf`].
    pub fn from_gff3(
        reader: impl BufRead,
        source: &str,
        refseq: &HashMap<String, String>,
    ) -> Result<Annotation, String> {
        Annotation::from_compact(emit(read_gff3(reader)?, source, refseq))
    }

    /// Reads a GTF or GFF3 file, plain or gzip/bgzip-compressed; the format is detected from
    /// the content.
    pub fn from_gene_file(
        path: &std::path::Path,
        refseq: &HashMap<String, String>,
    ) -> Result<Annotation, String> {
        let err = |e: std::io::Error| format!("Cannot read {}: {e}", path.display());
        let file = std::fs::File::open(path)
            .map_err(|e| format!("Cannot open {}: {e}", path.display()))?;
        let mut raw = std::io::BufReader::with_capacity(1 << 20, file);
        let gz = raw.fill_buf().map_err(err)?.starts_with(&[0x1f, 0x8b]);
        let mut reader: Box<dyn BufRead> = if gz {
            let dec = flate2::read::MultiGzDecoder::new(raw);
            Box::new(std::io::BufReader::with_capacity(1 << 20, dec))
        } else {
            Box::new(raw)
        };
        // The format is sniffed from the first 64 KiB, which the parser then reads again.
        let mut peek = Vec::new();
        while peek.len() < 1 << 16 {
            let buf = reader.fill_buf().map_err(err)?;
            if buf.is_empty() {
                break;
            }
            let n = buf.len().min((1 << 16) - peek.len());
            peek.extend_from_slice(&buf[..n]);
            reader.consume(n);
        }
        let head = String::from_utf8_lossy(&peek).into_owned();
        let reader = std::io::Cursor::new(peek).chain(reader);
        let name = path
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        if is_gff3(&head) {
            Annotation::from_gff3(reader, &format!("GFF3 {name}"), refseq)
        } else {
            Annotation::from_gtf(reader, &format!("GTF {name}"), refseq)
        }
    }

    /// Transcript ID without version to RefSeq accession, for MANE transcripts.
    pub fn refseq_map(&self) -> HashMap<String, String> {
        let mut m = HashMap::new();
        for line in self.text.lines().filter(|l| l.starts_with("T\t")) {
            let f: Vec<&str> = line.splitn(7, '\t').collect();
            if f.len() > 5 && !f[5].is_empty() {
                m.insert(key(f[1]), f[5].to_string());
            }
        }
        m
    }
}

#[derive(Default)]
struct GtfTx {
    id: String,
    name: String,
    biotype: String,
    flags: String,
    span: Option<(i64, i64)>,
    exons: Vec<(i64, i64)>,
    cds: Option<(i64, i64)>,
}

struct GtfGene {
    id: String,
    symbol: String,
    biotype: String,
    contig: String,
    span: Option<(i64, i64)>,
    strand: char,
    txs: Vec<String>,
}

/// GTF attributes: `key "value";` pairs; tags are collected separately.
fn gtf_attrs(text: &str) -> (HashMap<&str, &str>, Vec<&str>) {
    let mut out = HashMap::new();
    let mut tags = Vec::new();
    for part in text.split(';') {
        let part = part.trim();
        let Some((k, v)) = part.split_once(' ') else {
            continue;
        };
        let v = v.trim().trim_matches('"');
        if k == "tag" {
            tags.push(v);
        } else {
            out.entry(k).or_insert(v);
        }
    }
    (out, tags)
}

fn with_version(id: &str, version: Option<&&str>) -> String {
    match version {
        Some(v) if !id.contains('.') => format!("{id}.{v}"),
        _ => id.to_string(),
    }
}

type Model = (Vec<GtfGene>, HashMap<String, GtfTx>);

/// Transcript flags from GTF or GFF3 tags.
fn flags_from(tags: &[&str]) -> String {
    let mut f = String::new();
    for (ch, tag) in [
        ('M', "MANE_Select"),
        ('P', "MANE_Plus_Clinical"),
        ('C', "Ensembl_canonical"),
    ] {
        if tags.contains(&tag) {
            f.push(ch);
        }
    }
    if tags.contains(&"basic") || tags.contains(&"gencode_basic") {
        f.push('B');
    }
    f
}

fn read_gtf(reader: impl BufRead) -> Result<Model, String> {
    let mut genes: Vec<GtfGene> = Vec::new();
    let mut gene_ix: HashMap<String, usize> = HashMap::new();
    let mut txs: HashMap<String, GtfTx> = HashMap::new();
    for (n, line) in reader.lines().enumerate() {
        let line = line.map_err(|e| format!("Cannot read the GTF: {e}"))?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() < 9 {
            return Err(format!(
                "GTF line {}: expected 9 tab-separated columns.",
                n + 1
            ));
        }
        let kind = c[2];
        if !matches!(kind, "gene" | "transcript" | "exon" | "CDS" | "stop_codon") {
            continue;
        }
        let bad = || format!("GTF line {}: start or end is not a number.", n + 1);
        let s: i64 = c[3].parse().map_err(|_| bad())?;
        let e: i64 = c[4].parse().map_err(|_| bad())?;
        let (a, tags) = gtf_attrs(c[8]);
        let Some(gid) = a.get("gene_id") else {
            return Err(format!("GTF line {}: no gene_id.", n + 1));
        };
        // Keyed by the bare ID: some GTFs give the version on gene lines only.
        let full = with_version(gid, a.get("gene_version"));
        let gi = *gene_ix.entry(gid.to_string()).or_insert_with(|| {
            genes.push(GtfGene {
                id: full.clone(),
                symbol: String::new(),
                biotype: String::new(),
                contig: c[0].to_string(),
                span: None,
                strand: c[6].chars().next().unwrap_or('+'),
                txs: Vec::new(),
            });
            genes.len() - 1
        });
        let g = &mut genes[gi];
        if full.len() > g.id.len() {
            g.id = full;
        }
        if g.symbol.is_empty() {
            if let Some(v) = a.get("gene_name") {
                g.symbol = v.to_string();
            }
        }
        if g.biotype.is_empty() {
            if let Some(v) = a.get("gene_biotype").or(a.get("gene_type")) {
                g.biotype = v.to_string();
            }
        }
        if kind == "gene" {
            g.span = Some((s, e));
            continue;
        }
        let Some(tid) = a.get("transcript_id") else {
            continue;
        };
        let full = with_version(tid, a.get("transcript_version"));
        let t = txs.entry(tid.to_string()).or_insert_with(|| {
            g.txs.push(tid.to_string());
            GtfTx::default()
        });
        if full.len() > t.id.len() {
            t.id = full;
        }
        if t.name.is_empty() {
            if let Some(v) = a.get("transcript_name") {
                t.name = v.to_string();
            }
        }
        if t.biotype.is_empty() {
            if let Some(v) = a.get("transcript_biotype").or(a.get("transcript_type")) {
                t.biotype = v.to_string();
            }
        }
        match kind {
            "transcript" => {
                t.span = Some((s, e));
                t.flags = flags_from(&tags);
            }
            "exon" => t.exons.push((s, e)),
            _ => {
                t.cds = Some(t.cds.map_or((s, e), |(a0, b0)| (a0.min(s), b0.max(e))));
            }
        }
    }
    Ok((genes, txs))
}

/// Writes genes and transcripts in the compact format. Genes keep their order; transcripts are
/// sorted by start, then ID.
fn emit((genes, mut txs): Model, source: &str, refseq: &HashMap<String, String>) -> String {
    let mut biotypes: Vec<String> = Vec::new();
    let mut code = |b: &str| -> usize {
        match biotypes.iter().position(|x| x == b) {
            Some(i) => i,
            None => {
                biotypes.push(b.to_string());
                biotypes.len() - 1
            }
        }
    };
    let mut body = String::new();
    for g in &genes {
        let mut list: Vec<(&String, &mut GtfTx)> = Vec::new();
        let mut taken: Vec<(String, GtfTx)> =
            g.txs.iter().filter_map(|id| txs.remove_entry(id)).collect();
        for (id, t) in taken.iter_mut() {
            t.exons.sort_unstable();
            if t.span.is_none() {
                t.span = t
                    .exons
                    .first()
                    .map(|f| (f.0, t.exons.iter().map(|x| x.1).max().unwrap_or(f.1)));
            }
            if t.span.is_some() {
                list.push((id, t));
            }
        }
        let span = g.span.or_else(|| {
            let s = list.iter().filter_map(|(_, t)| t.span).map(|x| x.0).min()?;
            let e = list.iter().filter_map(|(_, t)| t.span).map(|x| x.1).max()?;
            Some((s, e))
        });
        let Some((gs, ge)) = span else { continue };
        let gb = code(&g.biotype);
        body.push_str(&format!(
            "G\t{}\t{}\t{gb}\t{}\t{gs}\t{}\t{}\n",
            g.id,
            g.symbol,
            g.contig,
            ge - gs + 1,
            g.strand
        ));
        list.sort_by(|a, b| (a.1.span.unwrap().0, &a.1.id).cmp(&(b.1.span.unwrap().0, &b.1.id)));
        for (_, t) in list {
            let (ts, _) = t.span.unwrap();
            let mut name = t.name.clone();
            if !g.symbol.is_empty() && name.starts_with(&format!("{}-", g.symbol)) {
                name = name[g.symbol.len()..].to_string();
            }
            let cds = t
                .cds
                .map(|(a0, b0)| format!("{},{}", a0 - ts, b0 - a0 + 1))
                .unwrap_or_default();
            let mut parts = Vec::with_capacity(t.exons.len() * 2);
            let mut prev = ts;
            for &(s, e) in &t.exons {
                parts.push((s - prev).to_string());
                parts.push((e - s + 1).to_string());
                prev = e + 1;
            }
            let id = &t.id;
            let rs = if t.flags.contains('M') || t.flags.contains('P') {
                refseq.get(&key(id)).cloned().unwrap_or_default()
            } else {
                String::new()
            };
            let tb = code(&t.biotype);
            body.push_str(&format!(
                "T\t{id}\t{name}\t{tb}\t{}\t{rs}\t{}\t{cds}\t{}\n",
                t.flags,
                ts - gs,
                parts.join(",")
            ));
        }
    }
    format!(
        "#genecov-annotation 1\n#source {source}\n#biotypes {}\n{body}",
        biotypes.join(",")
    )
}

/// GFF3 attributes: `key=value` pairs separated by `;`, values percent-encoded.
fn gff_attrs(text: &str) -> HashMap<String, String> {
    text.split(';')
        .filter_map(|p| p.split_once('='))
        .map(|(k, v)| (k.trim().to_string(), percent_decode(v.trim())))
        .collect()
}

fn percent_decode(v: &str) -> String {
    if !v.contains('%') {
        return v.to_string();
    }
    let b = v.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        let hex = |c: u8| (c as char).to_digit(16);
        if b[i] == b'%' && i + 2 < b.len() {
            if let (Some(h), Some(l)) = (hex(b[i + 1]), hex(b[i + 2])) {
                out.push((h * 16 + l) as u8);
                i += 3;
                continue;
            }
        }
        out.push(b[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

struct GffFeat {
    contig: String,
    start: i64,
    end: i64,
    strand: char,
    parent: Option<String>,
    attrs: HashMap<String, String>,
}

/// An ID without an Ensembl GFF3 type prefix (`gene:ENSG...` -> `ENSG...`), with `version`
/// appended if the ID has none.
fn gff_id(f: &GffFeat, id: &str, own: &str) -> String {
    let base = f
        .attrs
        .get(own)
        .cloned()
        .unwrap_or_else(|| id.split_once(':').map_or(id, |(_, r)| r).to_string());
    match f.attrs.get("version") {
        Some(v) if !base.contains('.') => format!("{base}.{v}"),
        _ => base,
    }
}

/// Reads a GFF3 file (Ensembl or GENCODE): transcripts are the parents of exons, genes the
/// parents of transcripts. CDS and stop_codon features give the coding span.
fn read_gff3(reader: impl BufRead) -> Result<Model, String> {
    let mut feats: HashMap<String, GffFeat> = HashMap::new();
    let mut order: Vec<String> = Vec::new();
    let mut parts: HashMap<String, GtfTx> = HashMap::new();
    let mut part_order: Vec<String> = Vec::new();
    for (n, line) in reader.lines().enumerate() {
        let line = line.map_err(|e| format!("Cannot read the GFF3: {e}"))?;
        if line.starts_with("##FASTA") {
            break;
        }
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() < 9 {
            return Err(format!(
                "GFF3 line {}: expected 9 tab-separated columns.",
                n + 1
            ));
        }
        let bad = || format!("GFF3 line {}: start or end is not a number.", n + 1);
        let s: i64 = c[3].parse().map_err(|_| bad())?;
        let e: i64 = c[4].parse().map_err(|_| bad())?;
        let attrs = gff_attrs(c[8]);
        let parent = attrs.get("Parent").cloned();
        match c[2] {
            "exon" | "CDS" | "stop_codon" => {
                for p in parent.iter().flat_map(|p| p.split(',')) {
                    let t = parts.entry(p.to_string()).or_insert_with(|| {
                        part_order.push(p.to_string());
                        GtfTx::default()
                    });
                    if c[2] == "exon" {
                        t.exons.push((s, e));
                    } else {
                        t.cds = Some(t.cds.map_or((s, e), |(a0, b0)| (a0.min(s), b0.max(e))));
                    }
                }
            }
            _ => {
                if let Some(id) = attrs.get("ID").cloned() {
                    // GFF3 allows one feature on several lines with the same ID.
                    if let Some(f) = feats.get_mut(&id) {
                        f.start = f.start.min(s);
                        f.end = f.end.max(e);
                        continue;
                    }
                    order.push(id.clone());
                    feats.insert(
                        id,
                        GffFeat {
                            contig: c[0].to_string(),
                            start: s,
                            end: e,
                            strand: c[6].chars().next().unwrap_or('+'),
                            parent: parent.map(|p| p.split(',').next().unwrap_or("").to_string()),
                            attrs,
                        },
                    );
                }
            }
        }
    }
    let mut genes: Vec<GtfGene> = Vec::new();
    let mut gene_ix: HashMap<String, usize> = HashMap::new();
    let mut txs: HashMap<String, GtfTx> = HashMap::new();
    let get = |f: &GffFeat, keys: &[&str]| {
        keys.iter()
            .find_map(|k| f.attrs.get(*k).cloned())
            .unwrap_or_default()
    };
    // Genes in file order: every feature that is the parent of a transcript.
    let mut tx_of_gene: HashMap<String, Vec<String>> = HashMap::new();
    let mut orphans = 0usize;
    for tid in &part_order {
        let Some(tf) = feats.get(tid) else {
            orphans += 1;
            continue;
        };
        if tf.parent.as_ref().is_some_and(|p| !feats.contains_key(p)) {
            orphans += 1;
            continue;
        }
        let gid = tf.parent.clone().unwrap_or_else(|| tid.clone());
        tx_of_gene.entry(gid).or_default().push(tid.clone());
    }
    for id in &order {
        let Some(list) = tx_of_gene.get(id) else {
            continue;
        };
        let gf = &feats[id];
        let gi = genes.len();
        gene_ix.insert(id.clone(), gi);
        genes.push(GtfGene {
            id: gff_id(gf, id, "gene_id"),
            symbol: get(gf, &["Name", "gene_name"]),
            biotype: get(gf, &["biotype", "gene_biotype", "gene_type"]),
            contig: gf.contig.clone(),
            span: Some((gf.start, gf.end)),
            strand: gf.strand,
            txs: Vec::new(),
        });
        for tid in list {
            let tf = &feats[tid];
            let mut t = parts.remove(tid).unwrap_or_default();
            let tags: Vec<String> = tf
                .attrs
                .get("tag")
                .map(|v| v.split(',').map(String::from).collect())
                .unwrap_or_default();
            let tags: Vec<&str> = tags.iter().map(String::as_str).collect();
            t.id = gff_id(tf, tid, "transcript_id");
            t.name = get(tf, &["Name", "transcript_name"]);
            t.biotype = get(tf, &["biotype", "transcript_biotype", "transcript_type"]);
            t.flags = flags_from(&tags);
            t.span = Some((tf.start, tf.end));
            genes[gi].txs.push(tid.clone());
            txs.insert(tid.clone(), t);
        }
    }
    if genes.is_empty() {
        return Err("No genes with exons found in the GFF3 file.".into());
    }
    if orphans > 0 {
        return Err(format!(
            "The GFF3 file is incomplete: {orphans} transcript(s) with exons lack their transcript \
             or gene line (a filtered file?). Use the complete file."
        ));
    }
    Ok((genes, txs))
}

/// File format from the first lines: GFF3 when they say `##gff-version 3` or attributes look like
/// `key=value`, otherwise GTF.
fn is_gff3(head: &str) -> bool {
    for line in head.lines() {
        if line.starts_with("##gff-version 3") {
            return true;
        }
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let attrs = line.split('\t').nth(8).unwrap_or("");
        return attrs.contains('=') && !attrs.contains('"');
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    const GTF: &str = "\
1\tx\tgene\t101\t400\t.\t-\t.\tgene_id \"G1\"; gene_version \"2\"; gene_name \"ABC\"; gene_biotype \"protein_coding\";
1\tx\ttranscript\t101\t400\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\"; transcript_version \"3\"; transcript_name \"ABC-201\"; transcript_biotype \"protein_coding\"; tag \"basic\"; tag \"MANE_Select\"; tag \"Ensembl_canonical\";
1\tx\texon\t301\t400\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\"; transcript_version \"3\";
1\tx\texon\t101\t200\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\"; transcript_version \"3\";
1\tx\tCDS\t301\t350\t.\t-\t0\tgene_id \"G1\"; transcript_id \"T1\"; transcript_version \"3\";
1\tx\tCDS\t153\t200\t.\t-\t0\tgene_id \"G1\"; transcript_id \"T1\"; transcript_version \"3\";
1\tx\tstop_codon\t150\t152\t.\t-\t0\tgene_id \"G1\"; transcript_id \"T1\"; transcript_version \"3\";
";

    #[test]
    fn gtf_round_trip_and_lookup() {
        let mut rs = HashMap::new();
        rs.insert("T1".to_string(), "NM_1.1".to_string());
        let a = Annotation::from_gtf(GTF.as_bytes(), "test", &rs).unwrap();
        assert_eq!(a.len(), 1);
        let f = a.find("abc", None).unwrap().unwrap();
        assert_eq!(f.how, "symbol");
        let g = f.gene;
        assert_eq!((g.start, g.end, g.strand), (100, 400, -1));
        let t = &g.transcripts[0];
        assert_eq!(t.id, "T1.3");
        assert_eq!(t.name, "ABC-201");
        assert!(t.mane_select && t.canonical && t.basic && !t.mane_plus_clinical);
        assert_eq!(t.refseq, "NM_1.1");
        assert_eq!(t.exons, vec![(100, 200), (300, 400)]);
        // CDS includes the stop codon.
        assert_eq!(t.cds, Some((149, 350)));
        assert!(a.find("G1.9", None).unwrap().is_some());
        assert!(a.find("NM_1", None).unwrap().is_some());
        assert!(a.find("XYZ", None).unwrap().is_none());
    }

    #[test]
    fn gff3_gives_the_same_model_as_gtf() {
        // Ensembl GFF3 style: typed IDs, version attributes, CDS with the stop codon.
        let gff = "##gff-version 3
1\tx\tgene\t101\t400\t.\t-\t.\tID=gene:G1;Name=ABC;biotype=protein_coding;gene_id=G1;version=2
1\tx\tmRNA\t101\t400\t.\t-\t.\tID=transcript:T1;Parent=gene:G1;Name=ABC-201;biotype=protein_coding;tag=basic,MANE_Select,Ensembl_canonical;transcript_id=T1;version=3
1\tx\texon\t301\t400\t.\t-\t.\tParent=transcript:T1
1\tx\texon\t101\t200\t.\t-\t.\tParent=transcript:T1
1\tx\tCDS\t301\t350\t.\t-\t0\tID=CDS:P1;Parent=transcript:T1
1\tx\tCDS\t150\t200\t.\t-\t0\tID=CDS:P1;Parent=transcript:T1
";
        let rs = HashMap::new();
        let a = Annotation::from_gff3(gff.as_bytes(), "s", &rs).unwrap();
        let b = Annotation::from_gtf(GTF.as_bytes(), "s", &rs).unwrap();
        assert_eq!(a.compact_text(), b.compact_text());
        assert!(is_gff3(gff) && !is_gff3(GTF));
        assert_eq!(percent_decode("a%3Bb%2C"), "a;b,");
        assert_eq!(percent_decode("%a\u{e9}%+5%"), "%a\u{e9}%+5%");
        // A gene written on two lines stays one gene, with the union of the spans.
        let split = gff.replacen(
            "1\tx\tmRNA",
            "1\tx\tgene\t401\t450\t.\t-\t.\tID=gene:G1\n1\tx\tmRNA",
            1,
        );
        let c = Annotation::from_gff3(split.as_bytes(), "s", &rs).unwrap();
        assert_eq!((c.len(), c.gene(0).unwrap().end), (1, 450));
    }

    #[test]
    fn synonyms_resolve_to_the_current_gene() {
        let text = "#genecov-annotation 1\n#source t\n#biotypes protein_coding,lncRNA\n\
G\tENSG1.1\tGBA1\t0\t1\t101\t100\t-\n\
T\tENST1.1\t-201\t0\tMCB\tNM_9.1\t0\t10,80\t0,50,10,20\n\
G\tENSG2.1\tGBA1LP\t1\t1\t301\t50\t+\n\
S\tGBA\tENSG1\tprev\nS\tGBA\tENSG2\talias\n";
        let a = Annotation::from_compact(text.into()).unwrap();
        let f = a.find("gba", None).unwrap().unwrap();
        assert_eq!(f.gene.symbol, "GBA1");
        assert_eq!(f.how, "previous HGNC symbol of GBA1");
        let t = &f.gene.transcripts[0];
        assert_eq!(t.name, "GBA1-201");
        assert_eq!(t.exons, vec![(100, 150), (160, 180)]);
        assert_eq!(t.cds, Some((110, 190)));
    }
}
