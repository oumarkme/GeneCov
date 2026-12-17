// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! One run: every sample is read once, in file order, for depth at all targets and for the
//! input checks; then each gene, exon, and region is summarized.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

use crate::depth::{count_file, DepthCounter, DepthOptions};
use crate::input::{reference_repository, Alignment};
use crate::qc::{self, QcReport};
use crate::regions::{exon_range, hgvs_range, resolve_contig, GeneTarget, NotFound, RegionOptions};
use crate::stats::{low_runs, summarize, PassRule, Stats};
use crate::targets::Targets;

#[derive(Clone, Debug)]
pub struct Sample {
    pub label: String,
    pub path: PathBuf,
}

/// A region from a BED file, 0-based half-open.
#[derive(Clone, Debug)]
pub struct Region {
    pub name: String,
    pub contig: String,
    pub start: i64,
    pub end: i64,
}

/// Everything a run needs.
#[derive(Clone, Debug)]
pub struct Job {
    pub samples: Vec<Sample>,
    pub reference: Option<PathBuf>,
    pub genes: Vec<GeneTarget>,
    pub not_found: Vec<NotFound>,
    /// Regions from a BED file (custom targets or extra sites such as PGx positions).
    pub regions: Vec<Region>,
    pub region_options: Option<RegionOptions>,
    pub annotation: String,
    pub depth: DepthOptions,
    pub thresholds: Vec<u32>,
    pub pass: PassRule,
    /// Also write sample-by-exon and sample-by-region matrices (mean depth, % at pass depth).
    pub matrices: bool,
    /// Capture design: % of each target inside it.
    pub capture: Option<crate::capture::Capture>,
    /// Also count depth with no MAPQ filter (other filters unchanged), to show how much depth
    /// the MAPQ filter removes, as in paralogous or pseudogene regions.
    pub any_mapq: bool,
    pub threads: usize,
}

/// A run of low depth in a gene, with its place on the gene's label transcript.
#[derive(Clone, Debug)]
pub struct LowSegment {
    pub gene: usize,
    pub contig: String,
    pub start: i64,
    pub end: i64,
    pub min: u32,
    pub mean: f64,
    pub transcript: String,
    pub location: String,
    pub hgvs: String,
}

#[derive(Clone, Debug, Default)]
pub struct SampleResult {
    pub label: String,
    pub path: PathBuf,
    pub error: Option<String>,
    pub qc: QcReport,
    /// All target bases together.
    pub overall: Option<Stats>,
    /// Per gene (as `Job::genes`); `None` if the gene's contig is not in the file.
    pub genes: Vec<Option<Stats>>,
    /// Per gene, per exon target.
    pub exons: Vec<Vec<Option<Stats>>>,
    pub regions: Vec<Option<Stats>>,
    /// Mean depth with no MAPQ filter, as `genes`, `exons`, and `regions` (`Job::any_mapq`).
    pub genes_any_mapq: Vec<Option<f64>>,
    pub exons_any_mapq: Vec<Vec<Option<f64>>>,
    pub regions_any_mapq: Vec<Option<f64>>,
    pub low: Vec<LowSegment>,
    /// Contig names (as in this file) of each gene, empty if missing.
    pub gene_contigs: Vec<String>,
    pub region_contigs: Vec<String>,
    /// Targets on contigs this file does not have.
    pub missing_contigs: Vec<String>,
    pub seconds: f64,
}

/// Half the logical CPUs, at least 1 and at most 16: leaves the computer usable.
pub fn default_threads() -> usize {
    std::thread::available_parallelism()
        .map(|n| (n.get() / 2).clamp(1, 16))
        .unwrap_or(2)
}

fn stats_over(
    t: &Targets,
    depth: &[u32],
    tid: Option<usize>,
    ivs: &[(i64, i64)],
    job: &Job,
    buf: &mut Vec<u32>,
) -> Option<Stats> {
    let tid = tid?;
    buf.clear();
    for &(s, e) in ivs {
        t.for_each_overlap(tid, s, e, |_, k| buf.push(depth[k]));
    }
    summarize(buf, &job.thresholds, job.pass)
}

fn mean_over(t: &Targets, depth: &[u32], tid: Option<usize>, ivs: &[(i64, i64)]) -> Option<f64> {
    let tid = tid?;
    let (mut sum, mut n) = (0u64, 0u64);
    for &(s, e) in ivs {
        t.for_each_overlap(tid, s, e, |_, k| {
            sum += depth[k] as u64;
            n += 1;
        });
    }
    (n > 0).then(|| sum as f64 / n as f64)
}

/// Reads one sample. Progress goes to `progress` as a fraction of the genome read.
pub fn run_sample(
    job: &Job,
    sample: &Sample,
    progress: &dyn Fn(f64),
    cancel: &AtomicBool,
) -> SampleResult {
    let t0 = std::time::Instant::now();
    let mut res = SampleResult {
        label: sample.label.clone(),
        path: sample.path.clone(),
        ..Default::default()
    };
    if let Err(e) = run_into(job, sample, progress, cancel, &mut res) {
        res.error = Some(e);
    }
    res.seconds = t0.elapsed().as_secs_f64();
    res
}

fn run_into(
    job: &Job,
    sample: &Sample,
    progress: &dyn Fn(f64),
    cancel: &AtomicBool,
    res: &mut SampleResult,
) -> Result<(), String> {
    let aln = Alignment::open(&sample.path)?;
    let contigs = aln.contigs();
    let clamp = |c: &(String, u64), s: i64, e: i64| (s.max(0), e.min(c.1 as i64));
    let mut ivs: Vec<(String, i64, i64)> = Vec::new();
    let mut missing: Vec<String> = Vec::new();
    for g in &job.genes {
        match resolve_contig(&g.gene().contig, &contigs) {
            Some(c) => {
                res.gene_contigs.push(c.0.clone());
                for &(s, e) in &g.intervals {
                    let (s, e) = clamp(c, s, e);
                    ivs.push((c.0.clone(), s, e));
                }
            }
            None => {
                res.gene_contigs.push(String::new());
                missing.push(format!("{} ({})", g.gene().symbol, g.gene().contig));
            }
        }
    }
    for r in &job.regions {
        match resolve_contig(&r.contig, &contigs) {
            Some(c) => {
                res.region_contigs.push(c.0.clone());
                let (s, e) = clamp(c, r.start, r.end);
                ivs.push((c.0.clone(), s, e));
            }
            None => {
                res.region_contigs.push(String::new());
                missing.push(format!("{} ({})", r.name, r.contig));
            }
        }
    }
    res.missing_contigs = missing;
    let targets = Targets::from_intervals(&contigs, &ivs)?;
    let repo = match (&job.reference, aln.format) {
        (Some(p), _) => Some(reference_repository(p)?),
        (None, crate::input::Format::Cram) => {
            return Err("A CRAM file needs the reference genome (FASTA) it was made with.".into())
        }
        (None, _) => None,
    };
    // Genome offsets for progress.
    let mut starts = Vec::with_capacity(contigs.len());
    let mut total = 0f64;
    for c in &contigs {
        starts.push(total);
        total += c.1 as f64;
    }
    let mut opts = vec![job.depth.clone()];
    if job.any_mapq {
        // The same filters except MAPQ; the first count is unchanged.
        opts.push(DepthOptions {
            min_mapq: 0,
            ..job.depth.clone()
        });
    }
    let shards = crate::depth::shard_count(job.threads, &targets, opts.len());
    let (counters, counts) = count_file(
        &aln,
        job.threads,
        repo.as_ref(),
        &targets,
        &opts,
        shards,
        |b| {
            if cancel.load(Ordering::Relaxed) {
                return Err("Stopped.".into());
            }
            if !b.is_empty() {
                let (tid, pos) = b.position(b.len() - 1);
                if tid >= 0 && total > 0.0 {
                    progress((starts[tid as usize] + pos.max(0) as f64) / total);
                }
            }
            Ok(())
        },
    )?;
    let mut counters = counters.into_iter();
    let depth = counters.next().ok_or("No depth was counted.")?.into_depth();
    let depth_any = counters.next().map(DepthCounter::into_depth);
    progress(1.0);
    let header = qc::header_info(&aln.header_text());
    res.qc = qc::assess(header, counts, &job.depth);
    let names = targets.contig_names();
    let tid_of = |c: &str| names.iter().position(|n| n == c);
    let mut buf = Vec::new();
    // All target bases.
    {
        let all: Vec<u32> = targets.positions().map(|(_, _, k)| depth[k]).collect();
        let mut all = all;
        res.overall = summarize(&mut all, &job.thresholds, job.pass);
    }
    for (gi, g) in job.genes.iter().enumerate() {
        let contig = &res.gene_contigs[gi];
        let tid = if contig.is_empty() {
            None
        } else {
            tid_of(contig)
        };
        res.genes.push(stats_over(
            &targets,
            &depth,
            tid,
            &g.intervals,
            job,
            &mut buf,
        ));
        res.exons.push(
            g.exons
                .iter()
                .map(|x| stats_over(&targets, &depth, tid, &[(x.start, x.end)], job, &mut buf))
                .collect(),
        );
        if let Some(d) = &depth_any {
            res.genes_any_mapq
                .push(mean_over(&targets, d, tid, &g.intervals));
            res.exons_any_mapq.push(
                g.exons
                    .iter()
                    .map(|x| mean_over(&targets, d, tid, &[(x.start, x.end)]))
                    .collect(),
            );
        }
        let Some(tid) = tid else { continue };
        let mut pts = Vec::new();
        for &(s, e) in &g.intervals {
            targets.for_each_overlap(tid, s, e, |p, k| pts.push((p, depth[k])));
        }
        for run in low_runs(pts, job.pass.depth) {
            let (transcript, location, hgvs) = match &g.label {
                Some(t) => (
                    t.id.clone(),
                    exon_range(t, g.gene().strand, run.start, run.end),
                    hgvs_range(t, g.gene().strand, run.start, run.end),
                ),
                None => Default::default(),
            };
            res.low.push(LowSegment {
                gene: gi,
                contig: contig.clone(),
                start: run.start,
                end: run.end,
                min: run.min,
                mean: run.mean,
                transcript,
                location,
                hgvs,
            });
        }
    }
    for (ri, r) in job.regions.iter().enumerate() {
        let contig = &res.region_contigs[ri];
        let tid = if contig.is_empty() {
            None
        } else {
            tid_of(contig)
        };
        res.regions.push(stats_over(
            &targets,
            &depth,
            tid,
            &[(r.start, r.end)],
            job,
            &mut buf,
        ));
        if let Some(d) = &depth_any {
            res.regions_any_mapq
                .push(mean_over(&targets, d, tid, &[(r.start, r.end)]));
        }
    }
    Ok(())
}

/// Runs every sample in turn. `log` gets one line per event; `progress(sample, fraction)` the
/// progress within a sample. A sample that fails keeps its error; a stop ends the run.
pub fn run(
    job: &Job,
    log: &dyn Fn(String),
    progress: &dyn Fn(usize, f64),
    cancel: &AtomicBool,
) -> Result<Vec<SampleResult>, String> {
    let mut out = Vec::new();
    for (i, s) in job.samples.iter().enumerate() {
        log(format!("[{}/{}] {} ...", i + 1, job.samples.len(), s.label));
        let r = run_sample(job, s, &|f| progress(i, f), cancel);
        if cancel.load(Ordering::Relaxed) {
            return Err("Stopped.".into());
        }
        match &r.error {
            Some(e) => log(format!("  {}: error: {e}", s.label)),
            None => {
                let o = r.overall.as_ref();
                log(format!(
                    "  {}: mean depth {:.1}, {:.1}% of bases >= {}x, {:.0} s{}",
                    s.label,
                    o.map_or(0.0, |o| o.mean),
                    o.map_or(0.0, |o| o.pct_pass),
                    job.pass.depth,
                    r.seconds,
                    if r.qc.warnings.is_empty() {
                        String::new()
                    } else {
                        format!(", {} input warning(s)", r.qc.warnings.len())
                    }
                ));
            }
        }
        out.push(r);
    }
    Ok(out)
}

/// Sample label from a file name: the name without `.cram`, `.bam`, `.sorted`, `.dedup`, etc.
pub fn label_from_path(p: &Path) -> String {
    let name = p
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let mut s = name.as_str();
    for ext in [".cram", ".bam"] {
        if let Some(x) = s.strip_suffix(ext) {
            s = x;
        }
    }
    s.to_string()
}

/// Reads a sample list: one file per line, optionally `label<TAB>path` (or `label,path`) .
/// Empty lines and `#` lines are skipped; relative paths are taken from the list's folder.
pub fn parse_sample_list(text: &str, base: Option<&Path>) -> Result<Vec<Sample>, String> {
    let mut out: Vec<Sample> = Vec::new();
    for (n, line) in text.trim_start_matches('\u{feff}').lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = if line.contains('\t') {
            line.split('\t').collect()
        } else if line.contains(',') && !line.contains(":\\") {
            line.split(',').collect()
        } else {
            vec![line]
        };
        let fields: Vec<&str> = fields
            .iter()
            .map(|f| f.trim().trim_matches('"'))
            .filter(|f| !f.is_empty())
            .collect();
        let is_aln = |f: &str| {
            let l = f.to_ascii_lowercase();
            l.ends_with(".cram") || l.ends_with(".bam")
        };
        let Some(pi) = fields.iter().position(|f| is_aln(f)) else {
            if n == 0 {
                continue; // a header line
            }
            return Err(format!(
                "Line {} of the sample list has no .cram or .bam file.",
                n + 1
            ));
        };
        let mut path = PathBuf::from(fields[pi]);
        if path.is_relative() {
            if let Some(b) = base {
                path = b.join(path);
            }
        }
        let label = fields
            .iter()
            .enumerate()
            .find(|(i, f)| *i != pi && !is_aln(f))
            .map(|(_, f)| f.to_string())
            .unwrap_or_else(|| label_from_path(&path));
        out.push(Sample { label, path });
    }
    // Labels must be unique for the sample columns.
    let mut seen = std::collections::HashMap::<String, usize>::new();
    for s in out.iter_mut() {
        let k = seen.entry(s.label.clone()).or_insert(0);
        *k += 1;
        if *k > 1 {
            s.label = format!("{}_{}", s.label, k);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sample_lists() {
        let s = parse_sample_list(
            "label\tpath\nA\t/d/a.cram\n/d/b.sorted.bam\n# skip\nc.cram\n/x/a.cram\tA\n",
            Some(Path::new("/base")),
        )
        .unwrap();
        let v: Vec<_> = s
            .iter()
            .map(|x| (x.label.as_str(), x.path.to_str().unwrap()))
            .collect();
        assert_eq!(
            v,
            [
                ("A", "/d/a.cram"),
                ("b.sorted", "/d/b.sorted.bam"),
                ("c", "/base/c.cram"),
                ("A_2", "/x/a.cram")
            ]
        );
        assert!(parse_sample_list("x.cram\nnot a file\n", None).is_err());
    }
}
