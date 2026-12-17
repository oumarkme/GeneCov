// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Target regions of genes: transcript choice, region mode, padding, exon numbers, and HGVS
//! positions. Coordinates are 0-based half-open on the annotation's contig names.

use crate::annotation::{key, Annotation, Found, Gene, Transcript};

/// What part of a gene is a target.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    /// Coding bases of each exon (with the stop codon); exons of non-coding transcripts.
    Cds,
    /// Whole exons, UTRs included.
    Exons,
    /// Transcript start to end: exons and introns.
    Transcript,
    /// Gene start to end (all transcripts of the gene).
    Gene,
}

impl Mode {
    pub fn parse(s: &str) -> Option<Mode> {
        match s.trim().to_ascii_lowercase().as_str() {
            "cds" | "coding" => Some(Mode::Cds),
            "exon" | "exons" => Some(Mode::Exons),
            "transcript" | "exon+intron" => Some(Mode::Transcript),
            "gene" | "gene_span" => Some(Mode::Gene),
            _ => None,
        }
    }

    pub fn describe(self) -> &'static str {
        match self {
            Mode::Cds => "coding exons (CDS, stop codon included)",
            Mode::Exons => "exons (UTRs included)",
            Mode::Transcript => "transcript span (exons and introns)",
            Mode::Gene => "gene span",
        }
    }

    /// Whether exon rows are reported.
    pub fn has_exons(self) -> bool {
        matches!(self, Mode::Cds | Mode::Exons)
    }
}

/// Which transcripts of a gene are used.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Choice {
    /// MANE Select; else Ensembl canonical.
    Mane,
    /// MANE Select and MANE Plus Clinical; else Ensembl canonical.
    ManeClinical,
    /// Ensembl canonical.
    Canonical,
    /// Every transcript of the gene.
    All,
}

impl Choice {
    pub fn parse(s: &str) -> Option<Choice> {
        match s.trim().to_ascii_lowercase().as_str() {
            "mane" | "mane_select" => Some(Choice::Mane),
            "mane_clinical" | "mane+clinical" => Some(Choice::ManeClinical),
            "canonical" => Some(Choice::Canonical),
            "all" => Some(Choice::All),
            _ => None,
        }
    }

    pub fn describe(self) -> &'static str {
        match self {
            Choice::Mane => "MANE Select (else Ensembl canonical)",
            Choice::ManeClinical => "MANE Select and MANE Plus Clinical (else Ensembl canonical)",
            Choice::Canonical => "Ensembl canonical",
            Choice::All => "all transcripts",
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct RegionOptions {
    pub mode: Mode,
    pub choice: Choice,
    /// Bases added on both sides of each region.
    pub pad: i64,
}

/// One exon row: a padded exon (or its coding part) of one transcript.
#[derive(Clone, Debug)]
pub struct ExonTarget {
    pub transcript: String,
    /// Exon number in transcript order, and the number of exons.
    pub number: usize,
    pub total: usize,
    pub start: i64,
    pub end: i64,
}

/// A gene ready for counting.
#[derive(Clone, Debug)]
pub struct GeneTarget {
    pub query: String,
    pub found: Found,
    /// Transcripts used.
    pub transcripts: Vec<Transcript>,
    /// Transcript for exon numbers and HGVS positions of low-coverage segments.
    pub label: Option<Transcript>,
    /// Union of all regions of the gene, merged, on `found.gene.contig`.
    pub intervals: Vec<(i64, i64)>,
    pub exons: Vec<ExonTarget>,
    /// Notes for the user, for example a fallback transcript.
    pub notes: Vec<String>,
}

impl GeneTarget {
    pub fn gene(&self) -> &Gene {
        &self.found.gene
    }

    pub fn bases(&self) -> i64 {
        self.intervals.iter().map(|(s, e)| e - s).sum()
    }
}

/// A query that matched nothing, or a line that could not be read.
#[derive(Clone, Debug)]
pub struct NotFound {
    pub query: String,
    pub reason: String,
}

/// One gene list entry: a gene and, optionally, a transcript.
#[derive(Clone, Debug, PartialEq)]
pub struct Query {
    pub gene: String,
    pub transcript: Option<String>,
}

fn looks_like_transcript(t: &str) -> bool {
    let u = t.to_ascii_uppercase();
    ["ENST", "NM_", "NR_", "XM_", "XR_"]
        .iter()
        .any(|p| u.starts_with(p))
}

/// Reads a gene list: symbols or IDs separated by new lines, commas, semicolons, spaces, or
/// tabs; `#` starts a comment. A transcript (ENST, NM_, NR_) right after a gene on the same line
/// selects that transcript. Repeated genes are kept once.
pub fn parse_gene_list(text: &str) -> Vec<Query> {
    let mut out: Vec<Query> = Vec::new();
    for line in text.trim_start_matches('\u{feff}').lines() {
        let line = line.split('#').next().unwrap_or("");
        for item in line.split([',', ';']) {
            let words: Vec<&str> = item
                .split_whitespace()
                .map(|w| w.trim_matches('"'))
                .filter(|w| !w.is_empty())
                .collect();
            let mut i = 0;
            while i < words.len() {
                let gene = words[i].to_string();
                let tx = words
                    .get(i + 1)
                    .filter(|w| looks_like_transcript(w) && !looks_like_transcript(&gene))
                    .map(|w| w.to_string());
                i += if tx.is_some() { 2 } else { 1 };
                let q = Query {
                    gene,
                    transcript: tx,
                };
                if !out.contains(&q) {
                    out.push(q);
                }
            }
        }
    }
    out
}

fn merge(mut v: Vec<(i64, i64)>) -> Vec<(i64, i64)> {
    v.retain(|(s, e)| s < e);
    v.sort_unstable();
    let mut out: Vec<(i64, i64)> = Vec::with_capacity(v.len());
    for (s, e) in v {
        match out.last_mut() {
            Some(l) if s <= l.1 => l.1 = l.1.max(e),
            _ => out.push((s, e)),
        }
    }
    out
}

fn pad(s: i64, e: i64, p: i64) -> (i64, i64) {
    ((s - p).max(0), e + p)
}

/// Picks the transcripts of `g` for `choice`; a requested transcript wins if the gene has it.
fn choose(
    g: &Gene,
    choice: Choice,
    requested: Option<&str>,
    notes: &mut Vec<String>,
) -> Vec<Transcript> {
    if let Some(r) = requested {
        let k = key(r);
        if let Some(t) = g
            .transcripts
            .iter()
            .find(|t| key(&t.id) == k || (!t.refseq.is_empty() && key(&t.refseq) == k))
        {
            if !t.refseq.is_empty() && key(&t.refseq) == k && t.refseq != r.trim() {
                notes.push(format!(
                    "{r} requested; {} is the version in the annotation",
                    t.refseq
                ));
            }
            return vec![t.clone()];
        }
        notes.push(format!(
            "{r} is not a transcript of {} here; default used",
            g.symbol
        ));
    }
    let pick = |f: &dyn Fn(&Transcript) -> bool| -> Vec<Transcript> {
        g.transcripts.iter().filter(|t| f(t)).cloned().collect()
    };
    let canonical = || {
        let c = pick(&|t| t.canonical);
        if !c.is_empty() {
            return c;
        }
        // No canonical tag (a GTF without tags): the longest coding, else longest transcript.
        let len = |t: &Transcript| t.exons.iter().map(|(s, e)| e - s).sum::<i64>();
        g.transcripts
            .iter()
            .max_by_key(|t| (t.cds.is_some(), len(t)))
            .cloned()
            .into_iter()
            .collect()
    };
    match choice {
        Choice::All => g.transcripts.clone(),
        Choice::Canonical => canonical(),
        Choice::Mane | Choice::ManeClinical => {
            let v = pick(&|t| {
                t.mane_select || (choice == Choice::ManeClinical && t.mane_plus_clinical)
            });
            if v.is_empty() {
                let c = canonical();
                if let Some(t) = c.first() {
                    notes.push(format!("no MANE Select; {} used", t.id));
                }
                c
            } else {
                v
            }
        }
    }
}

/// Builds the target of one found gene.
pub fn gene_target(query: &str, found: Found, opt: &RegionOptions) -> GeneTarget {
    let g = &found.gene;
    let mut notes = Vec::new();
    let transcripts = choose(g, opt.choice, found.transcript.as_deref(), &mut notes);
    let label = transcripts
        .iter()
        .find(|t| t.mane_select)
        .or(transcripts.first())
        .cloned();
    let mut ivs = Vec::new();
    let mut exons = Vec::new();
    let mut noncoding = false;
    match opt.mode {
        Mode::Gene => ivs.push(pad(g.start, g.end, opt.pad)),
        Mode::Transcript => {
            for t in &transcripts {
                ivs.push(pad(t.start, t.end, opt.pad));
            }
        }
        Mode::Cds | Mode::Exons => {
            for t in &transcripts {
                let ordered = in_transcript_order(&t.exons, g.strand);
                let total = ordered.len();
                for (i, &(s, e)) in ordered.iter().enumerate() {
                    let part = match (opt.mode, t.cds) {
                        (Mode::Cds, Some((cs, ce))) => (s.max(cs), e.min(ce)),
                        (Mode::Cds, None) => {
                            noncoding = true;
                            (s, e)
                        }
                        _ => (s, e),
                    };
                    if part.0 >= part.1 {
                        continue;
                    }
                    let (ps, pe) = pad(part.0, part.1, opt.pad);
                    ivs.push((ps, pe));
                    exons.push(ExonTarget {
                        transcript: t.id.clone(),
                        number: i + 1,
                        total,
                        start: ps,
                        end: pe,
                    });
                }
            }
        }
    }
    if noncoding {
        notes.push("non-coding transcript: whole exons used".into());
    }
    if transcripts.is_empty() && opt.mode != Mode::Gene {
        notes.push("no transcript in the annotation".into());
    }
    exons.sort_by_key(|x| (x.start, x.end));
    GeneTarget {
        query: query.to_string(),
        intervals: merge(ivs),
        transcripts,
        label,
        exons,
        notes,
        found,
    }
}

/// Looks up every query and builds its target.
pub fn build(
    ann: &Annotation,
    queries: &[Query],
    opt: &RegionOptions,
) -> Result<(Vec<GeneTarget>, Vec<NotFound>), String> {
    let mut out: Vec<GeneTarget> = Vec::new();
    let mut missing = Vec::new();
    for q in queries {
        match ann.find(&q.gene, q.transcript.as_deref())? {
            Some(f) => {
                // Two names for one gene (a symbol and its old name) are counted once.
                if let Some(prev) = out.iter_mut().find(|t| t.found.gene.id == f.gene.id && t.found.transcript == f.transcript) {
                    prev.notes.push(format!("also listed as {}", q.gene));
                    continue;
                }
                out.push(gene_target(&q.gene, f, opt));
            }
            None => missing.push(NotFound {
                query: q.gene.clone(),
                reason: "not found as a gene symbol, HGNC previous symbol or alias, gene ID, or transcript".into(),
            }),
        }
    }
    Ok((out, missing))
}

/// Exons in transcript order (5' to 3').
fn in_transcript_order(exons: &[(i64, i64)], strand: i8) -> Vec<(i64, i64)> {
    let mut v = exons.to_vec();
    v.sort_unstable();
    if strand < 0 {
        v.reverse();
    }
    v
}

/// Where a genomic position falls on a transcript.
enum Place {
    /// Transcript coordinate (1-based; below 1 upstream, above the length downstream) and the
    /// exon number (0 outside the transcript, then `flank` says which side).
    Exon {
        t: i64,
        exon: usize,
    },
    Flank {
        t: i64,
        upstream: bool,
    },
    /// Intron after exon `after` (1-based): distances to the last base of the exon before and
    /// the first base of the exon after, and their transcript coordinates.
    Intron {
        after: usize,
        t_up: i64,
        d_up: i64,
        t_down: i64,
        d_down: i64,
    },
}

fn place(t: &Transcript, strand: i8, g: i64) -> Place {
    let ex = in_transcript_order(&t.exons, strand);
    let fwd = strand >= 0;
    let len: i64 = ex.iter().map(|(s, e)| e - s).sum();
    let mut acc = 0i64;
    for (i, &(s, e)) in ex.iter().enumerate() {
        if s <= g && g < e {
            let off = if fwd { g - s + 1 } else { e - g };
            return Place::Exon {
                t: acc + off,
                exon: i + 1,
            };
        }
        let before = if fwd { g < s } else { g >= e };
        if before {
            if i == 0 {
                let d = if fwd { s - g } else { g - e + 1 };
                return Place::Flank {
                    t: 1 - d,
                    upstream: true,
                };
            }
            let (ps, pe) = ex[i - 1];
            let (d_up, d_down) = if fwd {
                (g - pe + 1, s - g)
            } else {
                (ps - g, g - e + 1)
            };
            return Place::Intron {
                after: i,
                t_up: acc,
                d_up,
                t_down: acc + 1,
                d_down,
            };
        }
        acc += e - s;
    }
    let (s, e) = *ex.last().unwrap_or(&(g, g));
    let d = if fwd { g - e + 1 } else { s - g };
    Place::Flank {
        t: len + d,
        upstream: false,
    }
}

/// Transcript coordinates of the first and last coding base.
fn cds_coords(t: &Transcript, strand: i8) -> Option<(i64, i64)> {
    let (cs, ce) = t.cds?;
    let first = if strand >= 0 { cs } else { ce - 1 };
    let last = if strand >= 0 { ce - 1 } else { cs };
    match (place(t, strand, first), place(t, strand, last)) {
        (Place::Exon { t: a, .. }, Place::Exon { t: b, .. }) => Some((a, b)),
        _ => None,
    }
}

fn number(t: i64, cds: Option<(i64, i64)>, len: i64) -> String {
    match cds {
        Some((cs, _)) if t < cs => format!("-{}", cs - t),
        Some((_, ce)) if t > ce => format!("*{}", t - ce),
        Some((cs, _)) => (t - cs + 1).to_string(),
        None if t < 1 => format!("-{}", 1 - t),
        None if t > len => format!("*{}", t - len),
        None => t.to_string(),
    }
}

/// HGVS position of 0-based genomic position `g` on `t`, without prefix: `123`, `-15`, `*40`,
/// `123+5`, `124-3`.
pub fn hgvs_pos(t: &Transcript, strand: i8, g: i64) -> String {
    let cds = cds_coords(t, strand);
    let len: i64 = t.exons.iter().map(|(s, e)| e - s).sum();
    match place(t, strand, g) {
        Place::Exon { t: x, .. } | Place::Flank { t: x, .. } => number(x, cds, len),
        Place::Intron {
            t_up,
            d_up,
            t_down,
            d_down,
            ..
        } => {
            if d_up <= d_down {
                format!("{}+{d_up}", number(t_up, cds, len))
            } else {
                format!("{}-{d_down}", number(t_down, cds, len))
            }
        }
    }
}

/// HGVS range of genomic `[s, e)` on `t`, 5' end first: `c.100-5_120` or `c.88`.
pub fn hgvs_range(t: &Transcript, strand: i8, s: i64, e: i64) -> String {
    let prefix = if t.cds.is_some() { "c." } else { "n." };
    let (a, b) = if strand >= 0 { (s, e - 1) } else { (e - 1, s) };
    let (pa, pb) = (hgvs_pos(t, strand, a), hgvs_pos(t, strand, b));
    if a == b {
        format!("{prefix}{pa}")
    } else {
        format!("{prefix}{pa}_{pb}")
    }
}

fn where_label(t: &Transcript, strand: i8, g: i64) -> String {
    match place(t, strand, g) {
        Place::Exon { exon, .. } => format!("exon {exon}"),
        Place::Intron { after, .. } => format!("intron {after}"),
        Place::Flank { upstream: true, .. } => "upstream".into(),
        Place::Flank {
            upstream: false, ..
        } => "downstream".into(),
    }
}

/// Exon or intron of genomic `[s, e)` on `t`, 5' end first: `exon 3` or `intron 2 to exon 3`.
pub fn exon_range(t: &Transcript, strand: i8, s: i64, e: i64) -> String {
    let (a, b) = if strand >= 0 { (s, e - 1) } else { (e - 1, s) };
    let (la, lb) = (where_label(t, strand, a), where_label(t, strand, b));
    if la == lb {
        la
    } else {
        format!("{la} to {lb}")
    }
}

/// Contig name of the annotation as named in an alignment header: exact, then with or without
/// `chr`, then `MT`/`chrM`/`M`.
pub fn resolve_contig<'a>(name: &str, header: &'a [(String, u64)]) -> Option<&'a (String, u64)> {
    let bare = name.strip_prefix("chr").unwrap_or(name);
    let mut tries = vec![name.to_string(), bare.to_string(), format!("chr{bare}")];
    if matches!(bare, "MT" | "M") {
        tries.extend(["chrM", "MT", "M", "chrMT"].map(String::from));
    }
    tries
        .iter()
        .find_map(|t| header.iter().find(|(n, _)| n == t))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Minus-strand transcript, 0-based exons [100,200) and [300,400); CDS [149,350).
    /// Transcript order: exon 1 = [300,400), exon 2 = [100,200). Transcript coordinates:
    /// genomic 399 -> 1, 300 -> 100, 199 -> 101, 100 -> 200. Coding start at genomic 349 ->
    /// t 51; coding end at genomic 149 -> t 151 (c.101).
    fn tx() -> Transcript {
        Transcript {
            id: "T1.1".into(),
            name: "A-201".into(),
            biotype: "protein_coding".into(),
            mane_select: true,
            mane_plus_clinical: false,
            canonical: true,
            basic: true,
            refseq: "NM_1.1".into(),
            start: 100,
            end: 400,
            cds: Some((149, 350)),
            exons: vec![(100, 200), (300, 400)],
        }
    }

    #[test]
    fn hgvs_positions_on_the_minus_strand() {
        let t = tx();
        assert_eq!(hgvs_pos(&t, -1, 349), "1");
        assert_eq!(hgvs_pos(&t, -1, 399), "-50");
        assert_eq!(hgvs_pos(&t, -1, 300), "50");
        assert_eq!(hgvs_pos(&t, -1, 199), "51");
        assert_eq!(hgvs_pos(&t, -1, 149), "101");
        assert_eq!(hgvs_pos(&t, -1, 148), "*1");
        // Intron [200,300): 299 is 1 base after exon 1, 200 is 1 base before exon 2.
        assert_eq!(hgvs_pos(&t, -1, 299), "50+1");
        assert_eq!(hgvs_pos(&t, -1, 200), "51-1");
        // Equal distance goes to the upstream exon.
        assert_eq!(hgvs_pos(&t, -1, 250), "50+50");
        assert_eq!(hgvs_pos(&t, -1, 249), "51-50");
        assert_eq!(hgvs_pos(&t, -1, 400), "-51");
        assert_eq!(hgvs_pos(&t, -1, 99), "*50");
        assert_eq!(hgvs_range(&t, -1, 290, 310), "c.41_50+10");
        assert_eq!(exon_range(&t, -1, 290, 310), "exon 1 to intron 1");
    }

    #[test]
    fn hgvs_positions_on_the_plus_strand_and_noncoding() {
        let mut t = tx();
        assert_eq!(hgvs_pos(&t, 1, 149), "1");
        assert_eq!(hgvs_pos(&t, 1, 100), "-49");
        assert_eq!(hgvs_pos(&t, 1, 349), "101");
        assert_eq!(hgvs_pos(&t, 1, 200), "51+1");
        t.cds = None;
        assert_eq!(hgvs_range(&t, 1, 95, 101), "n.-5_1");
    }

    #[test]
    fn gene_list_parsing() {
        let q = parse_gene_list("\u{feff}BRCA2\nLDLR NM_000527.5, TP53;GBA  # comment\nBRCA2\n");
        let names: Vec<_> = q.iter().map(|x| x.gene.as_str()).collect();
        assert_eq!(names, ["BRCA2", "LDLR", "TP53", "GBA"]);
        assert_eq!(q[1].transcript.as_deref(), Some("NM_000527.5"));
        assert_eq!(parse_gene_list("A B C").len(), 3);
    }

    #[test]
    fn cds_mode_pads_coding_parts_and_numbers_exons() {
        let gene = Gene {
            id: "G1.1".into(),
            symbol: "A".into(),
            biotype: "protein_coding".into(),
            contig: "1".into(),
            start: 100,
            end: 400,
            strand: -1,
            transcripts: vec![tx()],
        };
        let found = Found {
            gene,
            how: "symbol".into(),
            transcript: None,
            others: vec![],
        };
        let opt = RegionOptions {
            mode: Mode::Cds,
            choice: Choice::Mane,
            pad: 10,
        };
        let g = gene_target("A", found, &opt);
        assert_eq!(g.intervals, vec![(139, 210), (290, 360)]);
        let ex: Vec<_> = g.exons.iter().map(|x| (x.number, x.start, x.end)).collect();
        assert_eq!(ex, vec![(2, 139, 210), (1, 290, 360)]);
    }

    #[test]
    fn contig_names_match_across_styles() {
        let h = vec![("chr1".to_string(), 10), ("chrM".to_string(), 5)];
        assert_eq!(resolve_contig("1", &h).unwrap().0, "chr1");
        assert_eq!(resolve_contig("MT", &h).unwrap().0, "chrM");
        assert!(resolve_contig("2", &h).is_none());
    }
}
