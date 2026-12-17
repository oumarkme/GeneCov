// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Output tables, written as one Excel workbook or as tab-separated text files.
//! Positions in every table are 1-based and inclusive (start = 0-based start + 1).

use std::path::{Path, PathBuf};

use rust_xlsxwriter::{Color, Format, Workbook, XlsxError};

use crate::run::{Job, SampleResult};
use crate::stats::Stats;

#[derive(Clone, Debug, PartialEq)]
pub enum Cell {
    S(String),
    I(i64),
    /// A number shown with this many decimals.
    F(f64, u8),
    Pass(bool),
    Empty,
}

pub struct Table {
    pub name: &'static str,
    pub header: Vec<String>,
    pub rows: Vec<Vec<Cell>>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutFormat {
    Xlsx,
    Tsv,
}

impl OutFormat {
    pub fn parse(s: &str) -> Option<OutFormat> {
        match s.trim().to_ascii_lowercase().as_str() {
            "xlsx" | "excel" => Some(OutFormat::Xlsx),
            "tsv" | "text" => Some(OutFormat::Tsv),
            _ => None,
        }
    }
}

fn s(x: impl Into<String>) -> Cell {
    Cell::S(x.into())
}

fn f1(x: f64) -> Cell {
    Cell::F(x, 1)
}

fn f2(x: f64) -> Cell {
    Cell::F(x, 2)
}

fn i(x: impl TryInto<i64>) -> Cell {
    x.try_into().map(Cell::I).unwrap_or(Cell::Empty)
}

/// Column titles of the statistics columns.
fn stat_header(job: &Job) -> Vec<String> {
    let mut h: Vec<String> = [
        "Bases",
        "Mean depth",
        "Median depth",
        "Min depth",
        "Max depth",
    ]
    .map(String::from)
    .to_vec();
    for t in &job.thresholds {
        h.push(format!("% >= {t}x"));
    }
    h.push(pass_title(job));
    h
}

fn pass_title(job: &Job) -> String {
    format!("Pass (>= {}x in >= {}%)", job.pass.depth, job.pass.pct)
}

/// One matrix cell: % of bases at the pass depth (`pick` 0) or mean depth (`pick` 1).
fn matrix_cell(st: &Option<Stats>, pick: usize) -> Cell {
    match st {
        Some(x) if pick == 0 => f2(x.pct_pass),
        Some(x) => f2(x.mean),
        None => Cell::Empty,
    }
}

/// Titles of the optional columns after the statistics: capture and any-MAPQ depth.
fn extra_header(job: &Job) -> Vec<String> {
    let mut h = Vec::new();
    if job.capture.is_some() {
        h.push("% in capture".into());
    }
    if job.any_mapq {
        h.push("Mean depth, any MAPQ".into());
        h.push(format!("% of depth with MAPQ < {}", job.depth.min_mapq));
    }
    h
}

/// Optional cells: % of the target in the capture BED, mean depth with no MAPQ filter, and the
/// share of that depth the MAPQ filter removes. `mean` is the filtered mean depth.
fn extra_cells(
    job: &Job,
    contig: &str,
    ivs: &[(i64, i64)],
    mean: Option<f64>,
    any: Option<f64>,
) -> Vec<Cell> {
    let mut v = Vec::new();
    if let Some(c) = &job.capture {
        v.push(c.pct(contig, ivs).map_or(Cell::Empty, f2));
    }
    if job.any_mapq {
        v.push(any.map_or(Cell::Empty, f2));
        v.push(match (mean, any) {
            (Some(m), Some(a)) if a > 0.0 => f2(100.0 * (a - m).max(0.0) / a),
            _ => Cell::Empty,
        });
    }
    v
}

/// Mean of the values present; `None` if there are none.
fn mean_of(v: impl Iterator<Item = Option<f64>>) -> Option<f64> {
    let x: Vec<f64> = v.flatten().collect();
    (!x.is_empty()).then(|| x.iter().sum::<f64>() / x.len() as f64)
}

/// Exon label: `exon 3`, with the transcript when the gene uses several.
fn exon_label(g: &crate::regions::GeneTarget, x: &crate::regions::ExonTarget) -> String {
    if g.transcripts.len() > 1 {
        format!("{} exon {}", x.transcript, x.number)
    } else {
        format!("exon {}", x.number)
    }
}

/// Exons of gene `gi` in one sample with bases below the pass depth: `exon 1: 30 bp; ...`.
fn low_exons(r: &SampleResult, g: &crate::regions::GeneTarget, gi: usize) -> String {
    g.exons
        .iter()
        .zip(&r.exons[gi])
        .filter_map(|(x, st)| {
            let st = st.as_ref()?;
            (st.low_bases > 0).then(|| format!("{}: {} bp", exon_label(g, x), st.low_bases))
        })
        .collect::<Vec<_>>()
        .join("; ")
}

/// Across samples: `exon 1: 3/20 samples, up to 30 bp; ...`.
fn low_exons_all(good: &[&SampleResult], g: &crate::regions::GeneTarget, gi: usize) -> String {
    g.exons
        .iter()
        .enumerate()
        .filter_map(|(xi, x)| {
            // Samples where this exon was counted.
            let n = good.iter().filter(|r| r.exons[gi][xi].is_some()).count();
            let low: Vec<usize> = good
                .iter()
                .filter_map(|r| r.exons[gi][xi].as_ref())
                .map(|st| st.low_bases)
                .filter(|&b| b > 0)
                .collect();
            let worst = low.iter().max()?;
            Some(format!(
                "{}: {}/{n} samples, up to {worst} bp",
                exon_label(g, x),
                low.len()
            ))
        })
        .collect::<Vec<_>>()
        .join("; ")
}

/// Note for a row whose records could not all be read.
const NOT_COUNTED: &str = "not counted: records here could not be read (see Input QC)";

/// Statistics cells; `why` explains an empty row.
fn stat_cells(st: Option<&Stats>, job: &Job) -> Vec<Cell> {
    stat_cells_or(st, job, "contig not in file")
}

fn stat_cells_or(st: Option<&Stats>, job: &Job, why: &str) -> Vec<Cell> {
    match st {
        Some(x) => {
            let mut v = vec![i(x.bases), f2(x.mean), f1(x.median), i(x.min), i(x.max)];
            v.extend(x.pct.iter().map(|&p| f2(p)));
            v.push(Cell::Pass(x.pass));
            v
        }
        None => {
            let mut v = vec![s(why)];
            v.resize(5 + job.thresholds.len() + 1, Cell::Empty);
            v
        }
    }
}

/// Across samples: mean of each statistic; the lowest % at the pass depth; samples passing.
fn summary_header(job: &Job) -> Vec<String> {
    let mut h: Vec<String> = [
        "Bases",
        "Samples",
        "Mean depth (mean)",
        "Mean depth (lowest)",
    ]
    .map(String::from)
    .to_vec();
    for t in &job.thresholds {
        h.push(format!("% >= {t}x (mean)"));
    }
    h.push(format!("% >= {}x (lowest)", job.pass.depth));
    h.push("Samples passing".into());
    h.push(format!("{} on the mean", pass_title(job)));
    h
}

fn summary_cells(v: &[&Stats], job: &Job) -> Vec<Cell> {
    let n = v.len();
    if n == 0 {
        let mut c = vec![Cell::Empty, i(0)];
        c.resize(4 + job.thresholds.len() + 3, Cell::Empty);
        return c;
    }
    let mean = |f: &dyn Fn(&Stats) -> f64| v.iter().map(|x| f(x)).sum::<f64>() / n as f64;
    let mut c = vec![
        i(v[0].bases),
        i(n),
        f2(mean(&|x| x.mean)),
        f2(v.iter().map(|x| x.mean).fold(f64::INFINITY, f64::min)),
    ];
    for k in 0..job.thresholds.len() {
        c.push(f2(mean(&|x| x.pct[k])));
    }
    let mean_pass = mean(&|x| x.pct_pass);
    c.push(f2(v
        .iter()
        .map(|x| x.pct_pass)
        .fold(f64::INFINITY, f64::min)));
    c.push(i(v.iter().filter(|x| x.pass).count()));
    c.push(Cell::Pass(mean_pass + 1e-9 >= job.pass.pct));
    c
}

fn ok(results: &[SampleResult]) -> Vec<&SampleResult> {
    results.iter().filter(|r| r.error.is_none()).collect()
}

/// Contig name as in the first sample that has it.
fn gene_contig(results: &[SampleResult], gi: usize, fallback: &str) -> String {
    ok(results)
        .iter()
        .map(|r| r.gene_contigs[gi].clone())
        .find(|c| !c.is_empty())
        .unwrap_or_else(|| fallback.to_string())
}

/// UTC date and time `yyyy-mm-dd hh:mm`.
pub fn now_utc() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    let (days, rem) = (secs.div_euclid(86_400), secs.rem_euclid(86_400));
    // Civil date from days since 1970-01-01 (Howard Hinnant's algorithm).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + if m <= 2 { 1 } else { 0 };
    format!(
        "{y:04}-{m:02}-{d:02} {:02}:{:02} UTC",
        rem / 3600,
        (rem % 3600) / 60
    )
}

/// Builds every table of the report.
pub fn tables(job: &Job, results: &[SampleResult], app_version: &str) -> Vec<Table> {
    let multi = job.samples.len() > 1;
    // One sample: its own values are the summary. Several: summaries, plus each sample on request.
    let each = !multi || job.per_sample;
    let good = ok(results);
    let mut out = Vec::new();
    let exons_used = job.region_options.is_some_and(|o| o.mode.has_exons());

    // Genes, one row per sample and gene.
    if !job.genes.is_empty() {
        let mut h: Vec<String> = [
            "Sample",
            "Query",
            "Gene",
            "Gene ID",
            "Contig",
            "Start",
            "End",
            "Strand",
            "Transcripts",
            "RefSeq",
        ]
        .map(String::from)
        .to_vec();
        h.extend(stat_header(job));
        h.push(format!("Bases < {}x", job.pass.depth));
        h.extend(extra_header(job));
        if exons_used {
            h.push(format!("Exons < {}x", job.pass.depth));
        }
        h.push("Notes".into());
        let mut rows = Vec::new();
        for r in &good {
            for (gi, g) in job.genes.iter().enumerate() {
                let gene = g.gene();
                let (start, end) = g
                    .intervals
                    .first()
                    .zip(g.intervals.last())
                    .map(|(a, b)| (a.0 + 1, b.1))
                    .unwrap_or((gene.start + 1, gene.end));
                let mut row = vec![
                    s(&r.label),
                    s(&g.query),
                    s(&gene.symbol),
                    s(&gene.id),
                    s(if r.gene_contigs[gi].is_empty() {
                        &gene.contig
                    } else {
                        &r.gene_contigs[gi]
                    }),
                    i(start),
                    i(end),
                    s(if gene.strand < 0 { "-" } else { "+" }),
                    s(g.transcripts
                        .iter()
                        .map(|t| t.id.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")),
                    s(g.transcripts
                        .iter()
                        .filter(|t| !t.refseq.is_empty())
                        .map(|t| t.refseq.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")),
                ];
                let st = r.genes[gi].as_ref();
                if r.gene_skipped.get(gi) == Some(&true) {
                    row.extend(stat_cells_or(st, job, NOT_COUNTED));
                } else {
                    row.extend(stat_cells(st, job));
                }
                row.push(st.map_or(Cell::Empty, |x| i(x.low_bases)));
                row.extend(extra_cells(
                    job,
                    &gene.contig,
                    &g.intervals,
                    st.map(|x| x.mean),
                    r.genes_any_mapq.get(gi).copied().flatten(),
                ));
                if exons_used {
                    row.push(s(low_exons(r, g, gi)));
                }
                let mut notes = g.notes.clone();
                if g.found.how != "symbol" {
                    notes.insert(0, format!("found as {}", g.found.how));
                }
                row.push(s(notes.join("; ")));
                rows.push(row);
            }
        }
        if each {
            out.push(Table {
                name: "Genes",
                header: h,
                rows,
            });
        }
        if multi {
            let mut h: Vec<String> = ["Gene", "Gene ID", "Contig", "Start", "End"]
                .map(String::from)
                .to_vec();
            h.extend(summary_header(job));
            h.extend(extra_header(job));
            if exons_used {
                h.push(format!("Exons < {}x", job.pass.depth));
            }
            let mut rows = Vec::new();
            for (gi, g) in job.genes.iter().enumerate() {
                let v: Vec<&Stats> = good.iter().filter_map(|r| r.genes[gi].as_ref()).collect();
                let (start, end) = g
                    .intervals
                    .first()
                    .zip(g.intervals.last())
                    .map(|(a, b)| (a.0 + 1, b.1))
                    .unwrap_or((g.gene().start + 1, g.gene().end));
                let mut row = vec![
                    s(&g.gene().symbol),
                    s(&g.gene().id),
                    s(gene_contig(results, gi, &g.gene().contig)),
                    i(start),
                    i(end),
                ];
                row.extend(summary_cells(&v, job));
                row.extend(extra_cells(
                    job,
                    &g.gene().contig,
                    &g.intervals,
                    mean_of(good.iter().map(|r| r.genes[gi].as_ref().map(|x| x.mean))),
                    mean_of(
                        good.iter()
                            .map(|r| r.genes_any_mapq.get(gi).copied().flatten()),
                    ),
                ));
                if exons_used {
                    row.push(s(low_exons_all(&good, g, gi)));
                }
                rows.push(row);
            }
            out.push(Table {
                name: "Genes, all samples",
                header: h,
                rows,
            });
            // Gene-by-sample matrices hold each sample's values.
            if each {
                for (name, pick) in [
                    ("Matrix % at pass depth", 0usize),
                    ("Matrix mean depth", 1usize),
                ] {
                    let mut h: Vec<String> = vec!["Gene".into(), "Gene ID".into()];
                    h.extend(good.iter().map(|r| r.label.clone()));
                    let rows = job
                        .genes
                        .iter()
                        .enumerate()
                        .map(|(gi, g)| {
                            let mut row = vec![s(&g.gene().symbol), s(&g.gene().id)];
                            row.extend(good.iter().map(|r| matrix_cell(&r.genes[gi], pick)));
                            row
                        })
                        .collect();
                    out.push(Table {
                        name,
                        header: h,
                        rows,
                    });
                }
            }
        }
    }

    // Exons.
    if exons_used && job.genes.iter().any(|g| !g.exons.is_empty()) {
        let base = ["Gene", "Transcript", "Exon", "Contig", "Start", "End"];
        let mut h: Vec<String> = vec!["Sample".into()];
        h.extend(base.map(String::from));
        h.extend(stat_header(job));
        h.extend(extra_header(job));
        let mut rows = Vec::new();
        for r in &good {
            for (gi, g) in job.genes.iter().enumerate() {
                for (xi, x) in g.exons.iter().enumerate() {
                    let mut row = vec![
                        s(&r.label),
                        s(&g.gene().symbol),
                        s(&x.transcript),
                        s(format!("{}/{}", x.number, x.total)),
                        s(gene_contig(results, gi, &g.gene().contig)),
                        i(x.start + 1),
                        i(x.end),
                    ];
                    let st = r.exons[gi][xi].as_ref();
                    if r.exon_skipped.get(gi).and_then(|v| v.get(xi)) == Some(&true) {
                        row.extend(stat_cells_or(st, job, NOT_COUNTED));
                    } else {
                        row.extend(stat_cells(st, job));
                    }
                    row.extend(extra_cells(
                        job,
                        &g.gene().contig,
                        &[(x.start, x.end)],
                        st.map(|x| x.mean),
                        r.exons_any_mapq.get(gi).and_then(|v| v[xi]),
                    ));
                    rows.push(row);
                }
            }
        }
        if each {
            out.push(Table {
                name: "Exons",
                header: h,
                rows,
            });
        }
        if multi {
            let mut h: Vec<String> = base.map(String::from).to_vec();
            h.extend(summary_header(job));
            h.extend(extra_header(job));
            let mut rows = Vec::new();
            for (gi, g) in job.genes.iter().enumerate() {
                for (xi, x) in g.exons.iter().enumerate() {
                    let v: Vec<&Stats> = good
                        .iter()
                        .filter_map(|r| r.exons[gi][xi].as_ref())
                        .collect();
                    let mut row = vec![
                        s(&g.gene().symbol),
                        s(&x.transcript),
                        s(format!("{}/{}", x.number, x.total)),
                        s(gene_contig(results, gi, &g.gene().contig)),
                        i(x.start + 1),
                        i(x.end),
                    ];
                    row.extend(summary_cells(&v, job));
                    row.extend(extra_cells(
                        job,
                        &g.gene().contig,
                        &[(x.start, x.end)],
                        mean_of(
                            good.iter()
                                .map(|r| r.exons[gi][xi].as_ref().map(|x| x.mean)),
                        ),
                        mean_of(
                            good.iter()
                                .map(|r| r.exons_any_mapq.get(gi).and_then(|v| v[xi])),
                        ),
                    ));
                    rows.push(row);
                }
            }
            out.push(Table {
                name: "Exons, all samples",
                header: h,
                rows,
            });
        }
    }

    // Sample-by-exon matrices, on request.
    if job.matrices && exons_used {
        let keys: Vec<(usize, usize)> = job
            .genes
            .iter()
            .enumerate()
            .flat_map(|(gi, g)| (0..g.exons.len()).map(move |xi| (gi, xi)))
            .collect();
        if !keys.is_empty() {
            for (name, pick) in [
                ("Exon matrix % at pass depth", 0usize),
                ("Exon matrix mean depth", 1usize),
            ] {
                let mut h: Vec<String> = ["Gene", "Transcript", "Exon", "Contig", "Start", "End"]
                    .map(String::from)
                    .to_vec();
                h.extend(good.iter().map(|r| r.label.clone()));
                let rows = keys
                    .iter()
                    .map(|&(gi, xi)| {
                        let g = &job.genes[gi];
                        let x = &g.exons[xi];
                        let mut row = vec![
                            s(&g.gene().symbol),
                            s(&x.transcript),
                            s(format!("{}/{}", x.number, x.total)),
                            s(gene_contig(results, gi, &g.gene().contig)),
                            i(x.start + 1),
                            i(x.end),
                        ];
                        row.extend(good.iter().map(|r| matrix_cell(&r.exons[gi][xi], pick)));
                        row
                    })
                    .collect();
                out.push(Table {
                    name,
                    header: h,
                    rows,
                });
            }
        }
    }

    // Low-coverage segments.
    if !job.genes.is_empty() {
        let h = [
            "Sample",
            "Gene",
            "Transcript",
            "Location",
            "HGVS",
            "Contig",
            "Start",
            "End",
            "Bases",
            "Min depth",
            "Mean depth",
        ]
        .map(String::from)
        .to_vec();
        let mut rows = Vec::new();
        for r in &good {
            for x in &r.low {
                rows.push(vec![
                    s(&r.label),
                    s(&job.genes[x.gene].gene().symbol),
                    s(&x.transcript),
                    s(&x.location),
                    s(&x.hgvs),
                    s(&x.contig),
                    i(x.start + 1),
                    i(x.end),
                    i(x.end - x.start),
                    i(x.min),
                    f1(x.mean),
                ]);
            }
        }
        if each {
            out.push(Table {
                name: "Low coverage",
                header: h,
                rows,
            });
        }
    }

    // BED regions.
    if !job.regions.is_empty() {
        let mut h: Vec<String> = ["Sample", "Name", "Contig", "Start", "End"]
            .map(String::from)
            .to_vec();
        h.extend(stat_header(job));
        h.extend(extra_header(job));
        let mut rows = Vec::new();
        for r in &good {
            for (ri, x) in job.regions.iter().enumerate() {
                let mut row = vec![
                    s(&r.label),
                    s(&x.name),
                    s(if r.region_contigs[ri].is_empty() {
                        &x.contig
                    } else {
                        &r.region_contigs[ri]
                    }),
                    i(x.start + 1),
                    i(x.end),
                ];
                let why = if r.region_contigs[ri].is_empty() {
                    "contig not in file"
                } else if r.region_skipped.get(ri) == Some(&true) {
                    NOT_COUNTED
                } else {
                    "no bases (empty region, or outside the contig)"
                };
                let st = r.regions[ri].as_ref();
                row.extend(stat_cells_or(st, job, why));
                row.extend(extra_cells(
                    job,
                    &x.contig,
                    &[(x.start, x.end)],
                    st.map(|x| x.mean),
                    r.regions_any_mapq.get(ri).copied().flatten(),
                ));
                rows.push(row);
            }
        }
        if each {
            out.push(Table {
                name: "Regions",
                header: h,
                rows,
            });
        }
        if job.matrices {
            for (name, pick) in [
                ("Region matrix % at pass depth", 0usize),
                ("Region matrix mean depth", 1usize),
            ] {
                let mut h: Vec<String> = ["Name", "Contig", "Start", "End"]
                    .map(String::from)
                    .to_vec();
                h.extend(good.iter().map(|r| r.label.clone()));
                let rows = job
                    .regions
                    .iter()
                    .enumerate()
                    .map(|(ri, x)| {
                        let mut row = vec![s(&x.name), s(&x.contig), i(x.start + 1), i(x.end)];
                        row.extend(good.iter().map(|r| matrix_cell(&r.regions[ri], pick)));
                        row
                    })
                    .collect();
                out.push(Table {
                    name,
                    header: h,
                    rows,
                });
            }
        }
        if multi {
            let mut h: Vec<String> = ["Name", "Contig", "Start", "End"]
                .map(String::from)
                .to_vec();
            h.extend(summary_header(job));
            h.extend(extra_header(job));
            let rows = job
                .regions
                .iter()
                .enumerate()
                .map(|(ri, x)| {
                    let v: Vec<&Stats> =
                        good.iter().filter_map(|r| r.regions[ri].as_ref()).collect();
                    let mut row = vec![s(&x.name), s(&x.contig), i(x.start + 1), i(x.end)];
                    row.extend(summary_cells(&v, job));
                    row.extend(extra_cells(
                        job,
                        &x.contig,
                        &[(x.start, x.end)],
                        mean_of(good.iter().map(|r| r.regions[ri].as_ref().map(|x| x.mean))),
                        mean_of(
                            good.iter()
                                .map(|r| r.regions_any_mapq.get(ri).copied().flatten()),
                        ),
                    ));
                    row
                })
                .collect();
            out.push(Table {
                name: "Regions, all samples",
                header: h,
                rows,
            });
        }
    }

    // Input checks.
    {
        let mut h: Vec<String> = [
            "Sample",
            "File",
            "Status",
            "Reads",
            "Primary mapped",
            "Duplicate %",
            "MAPQ 0 %",
            "Lowest MAPQ",
            "MAPQ filter acts as",
            "Base quality values",
            "BQ filter acts as",
            "Reads without base qualities %",
            "Mean read length",
            "Secondary",
            "Supplementary",
            "QC fail",
            "Unmapped",
            "Sort order",
            "Read group samples",
            "Programs (@PG)",
            "Target bases",
            "Mean target depth",
        ]
        .map(String::from)
        .to_vec();
        for t in &job.thresholds {
            h.push(format!("Target % >= {t}x"));
        }
        h.push("Targets on missing contigs".into());
        h.push("Warnings".into());
        let mut rows = Vec::new();
        for r in results {
            let q = &r.qc;
            let mut row = vec![s(&r.label), s(r.path.display().to_string())];
            let Some(c) = q.counts.as_ref() else {
                row.push(s(format!(
                    "error: {}",
                    r.error.as_deref().unwrap_or("not read")
                )));
                rows.push(row);
                continue;
            };
            let vals = if q.bq_values.len() <= 12 {
                q.bq_values
                    .iter()
                    .map(|x| x.to_string())
                    .collect::<Vec<_>>()
                    .join(", ")
            } else {
                format!(
                    "{} values, {} to {}",
                    q.bq_values.len(),
                    q.bq_values[0],
                    q.bq_values[q.bq_values.len() - 1]
                )
            };
            let acts = |set: i32, eff: Option<u32>| match (set, eff) {
                (0, _) => s("off"),
                (_, Some(e)) => s(format!(">= {e}")),
                (_, None) => s("removes everything"),
            };
            row.extend([
                s(match &r.error {
                    Some(e) => format!("error: {e}"),
                    None if q.warnings.is_empty() => "ok".into(),
                    None => format!("{} warning(s)", q.warnings.len()),
                }),
                i(c.records),
                i(c.primary_mapped),
                q.duplicate_pct().map_or(Cell::Empty, f2),
                q.mapq0_pct().map_or(Cell::Empty, f2),
                q.lowest_mapq.map_or(Cell::Empty, i),
                acts(job.depth.min_mapq, q.effective_mapq),
                s(vals),
                acts(job.depth.min_bq, q.effective_bq),
                q.no_qual_pct().map_or(Cell::Empty, f2),
                q.mean_read_length().map_or(Cell::Empty, f1),
                i(c.secondary),
                i(c.supplementary),
                i(c.qc_fail),
                i(c.unmapped),
                s(&q.header.sort_order),
                s(q.header.samples.join(", ")),
                s(q.header
                    .programs
                    .iter()
                    .map(|p| {
                        let name = if p[1].is_empty() { &p[0] } else { &p[1] };
                        if p[2].is_empty() {
                            name.clone()
                        } else {
                            format!("{name} {}", p[2])
                        }
                    })
                    .collect::<Vec<_>>()
                    .join("; ")),
            ]);
            match &r.overall {
                Some(o) => {
                    row.push(i(o.bases));
                    row.push(f2(o.mean));
                    row.extend(o.pct.iter().map(|&p| f2(p)));
                }
                None => row.extend(vec![Cell::Empty; 2 + job.thresholds.len()]),
            }
            row.push(s(r.missing_contigs.join(", ")));
            row.push(s(q.warnings.join(" | ")));
            rows.push(row);
        }
        out.push(Table {
            name: "Input QC",
            header: h,
            rows,
        });
    }

    // Lookups that need attention.
    {
        let h = [
            "Query",
            "Result",
            "Gene",
            "Found as",
            "Notes",
            "Other genes with this name",
        ]
        .map(String::from)
        .to_vec();
        let mut rows = Vec::new();
        for m in &job.not_found {
            rows.push(vec![
                s(&m.query),
                s("not found"),
                Cell::Empty,
                Cell::Empty,
                s(&m.reason),
                Cell::Empty,
            ]);
        }
        for g in &job.genes {
            if g.found.how != "symbol" || !g.notes.is_empty() || !g.found.others.is_empty() {
                rows.push(vec![
                    s(&g.query),
                    s("found"),
                    s(&g.gene().symbol),
                    s(&g.found.how),
                    s(g.notes.join("; ")),
                    s(g.found.others.join("; ")),
                ]);
            }
        }
        out.push(Table {
            name: "Gene lookup",
            header: h,
            rows,
        });
    }

    // Settings.
    {
        let d = &job.depth;
        let mut kv: Vec<(String, String)> = vec![
            ("GeneCov version".into(), app_version.into()),
            ("Run at".into(), now_utc()),
            ("Samples".into(), job.samples.len().to_string()),
            (
                "Reference".into(),
                job.reference
                    .as_ref()
                    .map(|p| p.display().to_string())
                    .unwrap_or_default(),
            ),
            ("Annotation".into(), job.annotation.clone()),
        ];
        if let Some(o) = &job.region_options {
            kv.push(("Region".into(), o.mode.describe().into()));
            kv.push(("Transcripts".into(), o.choice.describe().into()));
            kv.push(("Padding (bases on each side)".into(), o.pad.to_string()));
        }
        kv.extend([
            ("Genes".into(), job.genes.len().to_string()),
            ("Genes not found".into(), job.not_found.len().to_string()),
            ("BED regions".into(), job.regions.len().to_string()),
            ("Minimum MAPQ".into(), d.min_mapq.to_string()),
            ("Minimum base quality".into(), d.min_bq.to_string()),
            (
                "Reads excluded (flags)".into(),
                format!(
                    "0x{:x} ({})",
                    d.excl_flags | crate::depth::flag::UNMAP,
                    flag_names(d.excl_flags | crate::depth::flag::UNMAP)
                ),
            ),
            (
                "Overlapping mates counted once".into(),
                yes(d.remove_overlaps),
            ),
            (
                "Deletions counted as covered".into(),
                yes(d.count_deletions),
            ),
            (
                "Depth thresholds".into(),
                job.thresholds
                    .iter()
                    .map(|t| t.to_string())
                    .collect::<Vec<_>>()
                    .join(", "),
            ),
            (
                "Pass rule".into(),
                format!(">= {}% of bases at >= {}x", job.pass.pct, job.pass.depth),
            ),
            (
                "Depth rules".into(),
                format!(
                    "samtools depth 1.25 -a -b <targets> -Q {} -q {}{}{} -G 0x{:x}",
                    d.min_mapq,
                    d.min_bq,
                    if d.remove_overlaps { " -s" } else { "" },
                    if d.count_deletions { " -J" } else { "" },
                    d.excl_flags
                ),
            ),
            (
                "Coordinates".into(),
                "1-based, start and end included; contig names as in each file".into(),
            ),
            (
                "Capture BED".into(),
                job.capture
                    .as_ref()
                    .map_or("none".into(), |c| c.name.clone()),
            ),
            (
                "Depth also counted at any MAPQ".into(),
                if job.any_mapq { "yes" } else { "no" }.into(),
            ),
            (
                "Exon and region matrices".into(),
                if job.matrices { "yes" } else { "no" }.into(),
            ),
            (
                "Values for each sample".into(),
                if job.samples.len() < 2 || job.per_sample {
                    "yes"
                } else {
                    "no (summaries across samples only)"
                }
                .into(),
            ),
            ("Threads".into(), job.threads.to_string()),
        ]);
        out.push(Table {
            name: "Settings",
            header: vec!["Setting".into(), "Value".into()],
            rows: kv.into_iter().map(|(k, v)| vec![s(k), s(v)]).collect(),
        });
    }
    out
}

fn yes(b: bool) -> String {
    if b { "yes" } else { "no" }.into()
}

fn flag_names(f: u16) -> String {
    use crate::depth::flag::*;
    let mut v = Vec::new();
    for (bit, n) in [
        (UNMAP, "unmapped"),
        (SECONDARY, "secondary"),
        (QCFAIL, "QC fail"),
        (DUP, "duplicate"),
        (SUPPLEMENTARY, "supplementary"),
    ] {
        if f & bit != 0 {
            v.push(n);
        }
    }
    v.join(", ")
}

fn xe(e: XlsxError) -> String {
    format!("Cannot write the Excel file: {e}")
}

/// Largest number of data rows in one sheet.
const MAX_ROWS: usize = 1_048_575;

/// A free file name in `dir`: `stem.xlsx`, else `stem-2.xlsx`, and so on (for TSV, the files
/// `stem-<table>.tsv`).
pub fn free_stem(dir: &Path, stem: &str, format: OutFormat, names: &[&str]) -> String {
    let taken = |st: &str| match format {
        OutFormat::Xlsx => dir.join(format!("{st}.xlsx")).exists(),
        OutFormat::Tsv => names
            .iter()
            .any(|n| dir.join(format!("{st}-{}.tsv", file_part(n))).exists()),
    };
    if !taken(stem) {
        return stem.to_string();
    }
    (2..)
        .map(|k| format!("{stem}-{k}"))
        .find(|c| !taken(c))
        .unwrap()
}

fn file_part(name: &str) -> String {
    name.to_ascii_lowercase()
        .replace(", ", "-")
        .replace(['%', '>', '='], "")
        .split_whitespace()
        .collect::<Vec<_>>()
        .join("_")
}

/// Writes the tables; returns the files written.
pub fn write(
    dir: &Path,
    stem: &str,
    format: OutFormat,
    tables: &[Table],
) -> Result<Vec<PathBuf>, String> {
    let names: Vec<&str> = tables.iter().map(|t| t.name).collect();
    let stem = free_stem(dir, stem, format, &names);
    match format {
        OutFormat::Xlsx => {
            if let Some(t) = tables.iter().find(|t| t.rows.len() > MAX_ROWS) {
                return Err(format!(
                    "The sheet '{}' has {} rows, more than Excel allows; choose TSV output.",
                    t.name,
                    t.rows.len()
                ));
            }
            let path = dir.join(format!("{stem}.xlsx"));
            write_xlsx(&path, tables)?;
            Ok(vec![path])
        }
        OutFormat::Tsv => {
            let mut out = Vec::new();
            for t in tables {
                let path = dir.join(format!("{stem}-{}.tsv", file_part(t.name)));
                let mut text = t.header.join("\t");
                text.push('\n');
                for r in &t.rows {
                    let cells: Vec<String> = r.iter().map(cell_text).collect();
                    text.push_str(&cells.join("\t"));
                    text.push('\n');
                }
                std::fs::write(&path, text)
                    .map_err(|e| format!("Cannot write {}: {e}", path.display()))?;
                out.push(path);
            }
            Ok(out)
        }
    }
}

fn cell_text(c: &Cell) -> String {
    match c {
        Cell::S(x) => x.replace(['\t', '\n'], " "),
        Cell::I(x) => x.to_string(),
        Cell::F(x, d) => format!("{x:.*}", *d as usize),
        Cell::Pass(true) => "PASS".into(),
        Cell::Pass(false) => "FAIL".into(),
        Cell::Empty => String::new(),
    }
}

fn write_xlsx(path: &Path, tables: &[Table]) -> Result<(), String> {
    let mut wb = Workbook::new();
    let base = Format::new().set_font_name("Arial").set_font_size(10);
    let head = base
        .clone()
        .set_bold()
        .set_background_color(Color::RGB(0xE6E6E6))
        .set_text_wrap();
    let n1 = base.clone().set_num_format("0.0");
    let n2 = base.clone().set_num_format("0.00");
    let pass = base.clone().set_font_color(Color::RGB(0x009E73));
    let fail = base.clone().set_font_color(Color::RGB(0xD55E00)).set_bold();
    for t in tables {
        let ws = wb.add_worksheet();
        ws.set_name(t.name).map_err(xe)?;
        let mut widths: Vec<usize> = t.header.iter().map(|h| h.len().clamp(6, 24)).collect();
        for (c, h) in t.header.iter().enumerate() {
            ws.write_string_with_format(0, c as u16, h, &head)
                .map_err(xe)?;
        }
        for (r, row) in t.rows.iter().enumerate() {
            let r = (r + 1) as u32;
            for (c, cell) in row.iter().enumerate() {
                let col = c as u16;
                let res = match cell {
                    Cell::S(x) => {
                        if c < widths.len() {
                            widths[c] = widths[c].max(x.chars().count().min(60));
                        }
                        ws.write_string_with_format(r, col, x, &base)
                    }
                    Cell::I(x) => ws.write_number_with_format(r, col, *x as f64, &base),
                    Cell::F(x, 1) => ws.write_number_with_format(r, col, *x, &n1),
                    Cell::F(x, _) => ws.write_number_with_format(r, col, *x, &n2),
                    Cell::Pass(true) => ws.write_string_with_format(r, col, "PASS", &pass),
                    Cell::Pass(false) => ws.write_string_with_format(r, col, "FAIL", &fail),
                    Cell::Empty => continue,
                };
                res.map_err(xe)?;
            }
        }
        for (c, w) in widths.iter().enumerate() {
            ws.set_column_width(c as u16, (*w as f64) + 2.0)
                .map_err(xe)?;
        }
        if t.name != "Settings" {
            ws.set_freeze_panes(1, 0).map_err(xe)?;
            if !t.rows.is_empty() {
                ws.autofilter(0, 0, t.rows.len() as u32, (t.header.len() - 1) as u16)
                    .map_err(xe)?;
            }
        }
    }
    let tmp = path.with_extension("xlsx.part");
    wb.save(&tmp).map_err(xe)?;
    std::fs::rename(&tmp, path).map_err(|e| format!("Cannot save {}: {e}", path.display()))
}
