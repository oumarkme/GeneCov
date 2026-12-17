// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Settings shared by the page and the command line, and the annotations they load.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};

use genecov_core::annotation::{compress, decompress, Annotation};
use genecov_core::bed;
use genecov_core::depth::{flag, DepthOptions};
use genecov_core::regions::{self, Choice, Mode, RegionOptions};
use genecov_core::run::{Job, Region, Sample};
use genecov_core::stats::PassRule;

/// Everything the user chose.
#[derive(Clone, Debug)]
pub struct Settings {
    pub samples: Vec<Sample>,
    pub reference: Option<PathBuf>,
    pub genes: String,
    pub gtf: Option<PathBuf>,
    /// Regions to count in addition to (or instead of) genes, such as PGx sites.
    pub bed: Option<PathBuf>,
    pub region: RegionOptions,
    pub depth: DepthOptions,
    pub thresholds: Vec<u32>,
    pub pass: PassRule,
    /// Sample-by-exon and sample-by-region matrices.
    pub matrices: bool,
    /// Each sample's own values when there are several samples.
    pub per_sample: bool,
    /// Capture design BED: % of each target inside it.
    pub capture: Option<PathBuf>,
    /// Also count depth with no MAPQ filter.
    pub any_mapq: bool,
    pub threads: usize,
}

/// samtools-style read filters with GeneCov's defaults: MAPQ >= 20, BQ >= 20, mate overlap
/// counted once; unmapped, secondary, QC-fail, and duplicate reads excluded.
pub fn default_depth() -> DepthOptions {
    DepthOptions {
        min_mapq: 20,
        min_bq: 20,
        remove_overlaps: true,
        ..DepthOptions::default()
    }
}

pub fn default_region() -> RegionOptions {
    RegionOptions {
        mode: Mode::Cds,
        choice: Choice::Mane,
        pad: 10,
    }
}

pub const DEFAULT_THRESHOLDS: [u32; 6] = [1, 10, 20, 30, 50, 100];

/// Sets or clears the duplicate and supplementary exclusions.
pub fn set_exclusions(d: &mut DepthOptions, duplicates: bool, supplementary: bool) {
    let set = |f: &mut u16, bit: u16, on: bool| {
        if on {
            *f |= bit
        } else {
            *f &= !bit
        }
    };
    set(&mut d.excl_flags, flag::DUP, duplicates);
    set(&mut d.excl_flags, flag::SUPPLEMENTARY, supplementary);
}

/// Comma- or space-separated whole numbers, sorted, without repeats.
pub fn parse_thresholds(t: &str) -> Result<Vec<u32>, String> {
    let mut v = Vec::new();
    for x in t.split([',', ' ', ';']).filter(|x| !x.trim().is_empty()) {
        v.push(
            x.trim()
                .parse::<u32>()
                .map_err(|_| format!("Depth threshold '{}' is not a whole number.", x.trim()))?,
        );
    }
    v.sort_unstable();
    v.dedup();
    if v.is_empty() {
        return Err("Give at least one depth threshold, for example 10, 20, 30.".into());
    }
    Ok(v)
}

/// The built-in annotation, loaded once (about 1 s) on first use.
pub fn builtin() -> Result<Arc<Annotation>, String> {
    static B: OnceLock<Result<Arc<Annotation>, String>> = OnceLock::new();
    B.get_or_init(|| Annotation::builtin().map(Arc::new))
        .clone()
}

/// User GTF files already read in this session.
static GTFS: Mutex<Vec<(String, Arc<Annotation>)>> = Mutex::new(Vec::new());

/// A user GTF: from this session, else from the cache folder, else read (and cached). The cache
/// key is the file's path, size, and modification time.
pub fn gtf(path: &Path, cache_dir: Option<&Path>) -> Result<Arc<Annotation>, String> {
    let meta =
        std::fs::metadata(path).map_err(|e| format!("Cannot open {}: {e}", path.display()))?;
    let mtime = meta
        .modified()
        .ok()
        .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
        .map_or(0, |d| d.as_secs());
    let id = format!("{}|{}|{}", path.display(), meta.len(), mtime);
    if let Some((_, a)) = GTFS.lock().unwrap().iter().find(|(k, _)| *k == id) {
        return Ok(Arc::clone(a));
    }
    let file = cache_dir.map(|d| d.join(format!("gtf-{:016x}.tsv.zst", fnv(&id))));
    let cached = file
        .as_ref()
        .and_then(|f| std::fs::read(f).ok())
        .and_then(|b| decompress(&b).ok())
        .and_then(|t| Annotation::from_compact(t).ok());
    let mut ann = match cached {
        Some(a) => a,
        None => {
            let refseq = builtin()?.refseq_map();
            let a = Annotation::from_gene_file(path, &refseq)?;
            if a.is_empty() {
                return Err(format!("No genes found in {}.", path.display()));
            }
            if let (Some(f), Some(d)) = (&file, cache_dir) {
                // A failed cache write only makes the next start slower.
                let _ = std::fs::create_dir_all(d)
                    .and_then(|_| std::fs::write(f, compress(a.compact_text())));
            }
            a
        }
    };
    if let Ok(b) = builtin() {
        ann.add_synonyms_from(&b);
    }
    let ann = Arc::new(ann);
    GTFS.lock().unwrap().push((id, Arc::clone(&ann)));
    Ok(ann)
}

/// FNV-1a hash, for cache file names.
fn fnv(s: &str) -> u64 {
    s.bytes().fold(0xcbf29ce484222325u64, |h, b| {
        (h ^ b as u64).wrapping_mul(0x100000001b3)
    })
}

/// The annotation the settings ask for.
pub fn annotation(
    gtf_path: Option<&Path>,
    cache_dir: Option<&Path>,
) -> Result<Arc<Annotation>, String> {
    match gtf_path {
        Some(p) => gtf(p, cache_dir),
        None => builtin(),
    }
}

/// Regions of a BED file; a region without a name is called `contig:start-end` (1-based).
pub fn read_bed(path: &Path) -> Result<Vec<Region>, String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("Cannot read {}: {e}", path.display()))?;
    let recs = bed::parse(&text).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(recs
        .into_iter()
        .map(|r| Region {
            name: r
                .name
                .unwrap_or_else(|| format!("{}:{}-{}", r.contig, r.start + 1, r.end)),
            contig: r.contig,
            start: r.start,
            end: r.end,
        })
        .collect())
}

/// Builds the run from the settings.
pub fn build_job(s: &Settings, cache_dir: Option<&Path>) -> Result<Job, String> {
    if s.samples.is_empty() {
        return Err("Add at least one CRAM or BAM file.".into());
    }
    let queries = regions::parse_gene_list(&s.genes);
    let regions = match &s.bed {
        Some(p) => read_bed(p)?,
        None => Vec::new(),
    };
    if queries.is_empty() && regions.is_empty() {
        return Err("Give a gene list, a BED file of regions, or both.".into());
    }
    let (genes, not_found, source) = if queries.is_empty() {
        (Vec::new(), Vec::new(), String::new())
    } else {
        let ann = annotation(s.gtf.as_deref(), cache_dir)?;
        let (g, nf) = regions::build(&ann, &queries, &s.region)?;
        (g, nf, ann.source.clone())
    };
    if !queries.is_empty() && genes.is_empty() {
        return Err(format!(
            "None of the {} genes was found in the annotation.",
            queries.len()
        ));
    }
    Ok(Job {
        samples: s.samples.clone(),
        reference: s.reference.clone(),
        genes,
        not_found,
        regions,
        region_options: (!queries.is_empty()).then_some(s.region),
        annotation: source,
        depth: s.depth.clone(),
        thresholds: s.thresholds.clone(),
        pass: s.pass,
        matrices: s.matrices,
        per_sample: s.per_sample,
        capture: match &s.capture {
            Some(p) => {
                let name = p
                    .file_name()
                    .map(|n| n.to_string_lossy().into_owned())
                    .unwrap_or_default();
                Some(genecov_core::capture::Capture::new(&name, &read_bed(p)?))
            }
            None => None,
        },
        any_mapq: s.any_mapq,
        threads: s.threads.max(1),
    })
}

/// One gene for the lookup box: gene body and the exons of the chosen transcripts, 1-based.
pub fn describe_gene(
    ann: &Annotation,
    query: &str,
    region: &RegionOptions,
) -> Result<serde_json::Value, String> {
    use serde_json::json;
    let qs = regions::parse_gene_list(query);
    let Some(q) = qs.first() else {
        return Ok(json!({ "error": "Type a gene symbol or ID." }));
    };
    let Some(f) = ann.find(&q.gene, q.transcript.as_deref())? else {
        return Ok(json!({ "error": format!("{} is not in the annotation.", q.gene) }));
    };
    let g = f.gene.clone();
    let target = regions::gene_target(&q.gene, f.clone(), region);
    let strand = if g.strand < 0 { "-" } else { "+" };
    let txs: Vec<serde_json::Value> = target
        .transcripts
        .iter()
        .map(|t| {
            let mut ex: Vec<(i64, i64)> = t.exons.clone();
            if g.strand < 0 {
                ex.reverse();
            }
            json!({
                "id": t.id, "name": t.name, "refseq": t.refseq, "tags": t.tags(),
                "biotype": t.biotype,
                "start": t.start + 1, "end": t.end,
                "cds": t.cds.map(|(a, b)| json!([a + 1, b])),
                "exons": ex.iter().enumerate().map(|(i, (a, b))| {
                    let coding = t.cds.and_then(|(cs, ce)| {
                        let (x, y) = (a.max(&cs), b.min(&ce));
                        (x < y).then(|| json!([x + 1, y]))
                    });
                    json!({ "number": i + 1, "start": a + 1, "end": b, "length": b - a, "cds": coding })
                }).collect::<Vec<_>>(),
            })
        })
        .collect();
    Ok(json!({
        "query": q.gene,
        "symbol": g.symbol, "id": g.id, "biotype": g.biotype, "how": f.how,
        "others": f.others,
        "contig": g.contig, "start": g.start + 1, "end": g.end, "strand": strand,
        "n_transcripts": g.transcripts.len(),
        "transcripts": txs,
        "targets": target.intervals.iter().map(|(a, b)| json!([a + 1, b])).collect::<Vec<_>>(),
        "target_bases": target.bases(),
        "notes": target.notes,
        "source": ann.source,
    }))
}

/// Summary of a gene list for the page: counts, renamed and missing names.
pub fn check_genes(ann: &Annotation, text: &str) -> Result<serde_json::Value, String> {
    use serde_json::json;
    let qs = regions::parse_gene_list(text);
    let mut found = 0usize;
    let mut renamed = Vec::new();
    let mut missing = Vec::new();
    let mut ambiguous = Vec::new();
    let mut seen: HashMap<String, String> = HashMap::new();
    let mut dup = Vec::new();
    for q in &qs {
        match ann.find(&q.gene, q.transcript.as_deref())? {
            Some(f) => {
                found += 1;
                if let Some(prev) = seen.insert(f.gene.id.clone(), q.gene.clone()) {
                    dup.push(format!("{} = {prev}", q.gene));
                }
                if f.how != "symbol" && f.how != "gene ID" && f.how != "transcript" {
                    renamed.push(format!("{} \u{2192} {}", q.gene, f.gene.symbol));
                }
                if !f.others.is_empty() {
                    ambiguous.push(q.gene.clone());
                }
            }
            None => missing.push(q.gene.clone()),
        }
    }
    Ok(json!({
        "total": qs.len(), "found": found, "renamed": renamed, "missing": missing,
        "ambiguous": ambiguous, "duplicates": dup, "source": ann.source,
    }))
}
