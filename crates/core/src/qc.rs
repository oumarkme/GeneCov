// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Input checks: what the file says about its own history (header), and what its reads show
//! (flags, MAPQ, base qualities). Their purpose is to warn when a file was filtered or reduced
//! before GeneCov, so that a GeneCov filter does less than its setting suggests.

use crate::depth::{flag, DepthOptions, Read};

/// Every this many primary mapped reads, one is used for the base-quality table.
const BQ_EVERY: u64 = 8;

/// Counts collected while reading a file.
#[derive(Clone, Debug)]
pub struct ReadCounts {
    pub records: u64,
    pub unmapped: u64,
    pub secondary: u64,
    pub supplementary: u64,
    pub qc_fail: u64,
    /// Primary mapped reads marked as duplicates.
    pub duplicate: u64,
    pub primary_mapped: u64,
    pub paired: u64,
    /// Paired reads without a name (`*`): their mates cannot be matched.
    pub unnamed_paired: u64,
    /// Primary mapped reads without base qualities.
    pub no_qual: u64,
    pub bases: u64,
    /// MAPQ of primary mapped reads.
    pub mapq: Vec<u64>,
    /// Base qualities of about one in BQ_EVERY primary mapped reads with qualities, chosen by name.
    pub bq: Vec<u64>,
}

impl Default for ReadCounts {
    fn default() -> Self {
        ReadCounts {
            records: 0,
            unmapped: 0,
            secondary: 0,
            supplementary: 0,
            qc_fail: 0,
            duplicate: 0,
            primary_mapped: 0,
            paired: 0,
            unnamed_paired: 0,
            no_qual: 0,
            bases: 0,
            mapq: vec![0; 256],
            bq: vec![0; 256],
        }
    }
}

impl ReadCounts {
    /// Adds counts from another part of the same file.
    pub fn merge(&mut self, o: &ReadCounts) {
        self.records += o.records;
        self.unmapped += o.unmapped;
        self.secondary += o.secondary;
        self.supplementary += o.supplementary;
        self.qc_fail += o.qc_fail;
        self.duplicate += o.duplicate;
        self.primary_mapped += o.primary_mapped;
        self.paired += o.paired;
        self.unnamed_paired += o.unnamed_paired;
        self.no_qual += o.no_qual;
        self.bases += o.bases;
        for (a, b) in self.mapq.iter_mut().zip(&o.mapq) {
            *a += b;
        }
        for (a, b) in self.bq.iter_mut().zip(&o.bq) {
            *a += b;
        }
    }

    pub fn observe(&mut self, r: &Read) {
        self.records += 1;
        let f = r.flag;
        if f & flag::PAIRED != 0 {
            self.paired += 1;
            if r.name == b"*" || r.name.is_empty() {
                self.unnamed_paired += 1;
            }
        }
        if f & flag::QCFAIL != 0 {
            self.qc_fail += 1;
        }
        if f & flag::UNMAP != 0 {
            self.unmapped += 1;
            return;
        }
        if f & flag::SECONDARY != 0 {
            self.secondary += 1;
            return;
        }
        if f & flag::SUPPLEMENTARY != 0 {
            self.supplementary += 1;
            return;
        }
        self.primary_mapped += 1;
        if f & flag::DUP != 0 {
            self.duplicate += 1;
        }
        self.mapq[r.mapq as usize] += 1;
        self.bases += r.l_qseq as u64;
        if r.qual.first() == Some(&0xff) || r.qual.is_empty() {
            self.no_qual += 1;
        } else if sampled(r.name) {
            for &q in r.qual {
                self.bq[q as usize] += 1;
            }
        }
    }
}

/// Picks about one read in `BQ_EVERY` by its name (FNV-1a), so the base-quality sample does not
/// depend on how reads are split among threads.
fn sampled(name: &[u8]) -> bool {
    let h = name.iter().fold(0xcbf2_9ce4_8422_2325u64, |h, &b| {
        (h ^ b as u64).wrapping_mul(0x100_0000_01b3)
    });
    (h >> 32).is_multiple_of(BQ_EVERY)
}

/// What the header says.
#[derive(Clone, Debug, Default)]
pub struct HeaderInfo {
    pub sort_order: String,
    /// `@PG` lines: ID, program name, version, command line.
    pub programs: Vec<[String; 4]>,
    /// `SM` of the `@RG` lines.
    pub samples: Vec<String>,
}

/// Reads the `@HD`, `@PG`, and `@RG` lines of a SAM header text.
pub fn header_info(sam_text: &str) -> HeaderInfo {
    let mut h = HeaderInfo::default();
    for line in sam_text.lines() {
        let mut f = line.split('\t');
        let kind = f.next().unwrap_or("");
        let fields: Vec<(&str, &str)> = f.filter_map(|x| x.split_once(':')).collect();
        let get = |k: &str| {
            fields
                .iter()
                .find(|(t, _)| *t == k)
                .map(|(_, v)| v.to_string())
                .unwrap_or_default()
        };
        match kind {
            "@HD" => h.sort_order = get("SO"),
            "@PG" => h
                .programs
                .push([get("ID"), get("PN"), get("VN"), get("CL")]),
            "@RG" => {
                let sm = get("SM");
                if !sm.is_empty() && !h.samples.contains(&sm) {
                    h.samples.push(sm);
                }
            }
            _ => {}
        }
    }
    h
}

/// The value after option `opt` (`-q 20`, `-q20`, `--min-MQ 20`, `--min-MQ=20`) in a command.
fn option_value(words: &[&str], opts: &[&str]) -> Option<u32> {
    for (i, w) in words.iter().enumerate() {
        for o in opts {
            if w == o {
                if let Some(v) = words.get(i + 1).and_then(|v| v.parse().ok()) {
                    return Some(v);
                }
            } else if let Some(rest) = w.strip_prefix(o) {
                let rest = rest.strip_prefix('=').unwrap_or(rest);
                if let Ok(v) = rest.parse() {
                    return Some(v);
                }
            }
        }
    }
    None
}

/// MAPQ filter applied by `samtools view` according to the `@PG` command lines.
pub fn header_mapq_filter(h: &HeaderInfo) -> Option<(u32, String)> {
    for p in &h.programs {
        let cl = &p[3];
        let words: Vec<&str> = cl.split_whitespace().collect();
        let is_view = words
            .windows(2)
            .any(|w| w[0].ends_with("samtools") && w[1] == "view");
        if is_view {
            if let Some(q) = option_value(&words, &["-q", "--min-MQ"]) {
                if q > 0 {
                    return Some((q, cl.clone()));
                }
            }
        }
    }
    None
}

fn is_dedup(p: &[String; 4]) -> bool {
    let t = format!("{} {} {}", p[0], p[1], p[3]).to_ascii_lowercase();
    [
        "markduplicates",
        "markdup",
        "dedup",
        "rmdup",
        "umi_tools",
        "sambamba markdup",
    ]
    .iter()
    .any(|k| t.contains(k))
}

/// Summary of the checks for one file.
#[derive(Clone, Debug, Default)]
pub struct QcReport {
    pub counts: Option<ReadCounts>,
    pub header: HeaderInfo,
    /// Lowest MAPQ among primary mapped reads.
    pub lowest_mapq: Option<u32>,
    /// Distinct base-quality values seen (missing quality excluded).
    pub bq_values: Vec<u8>,
    /// The MAPQ and BQ thresholds that the data make effective (the lowest value seen that
    /// passes each filter).
    pub effective_mapq: Option<u32>,
    pub effective_bq: Option<u32>,
    pub warnings: Vec<String>,
}

fn pct(a: u64, b: u64) -> f64 {
    if b == 0 {
        0.0
    } else {
        100.0 * a as f64 / b as f64
    }
}

/// Checks a file's header and read counts against the filters in `opt`.
pub fn assess(header: HeaderInfo, c: ReadCounts, opt: &DepthOptions) -> QcReport {
    let mut w = Vec::new();
    if c.records == 0 {
        w.push("The file has no reads.".into());
    }
    if !header.sort_order.is_empty() && header.sort_order != "coordinate" {
        w.push(format!(
            "The header says the file is sorted by '{}', not by coordinate.",
            header.sort_order
        ));
    }
    // Duplicates.
    let dedup: Vec<String> = header
        .programs
        .iter()
        .filter(|p| is_dedup(p))
        .map(|p| {
            if p[1].is_empty() {
                p[0].clone()
            } else {
                p[1].clone()
            }
        })
        .collect();
    if c.primary_mapped > 0 && c.duplicate == 0 && opt.excl_flags & flag::DUP != 0 {
        if dedup.is_empty() {
            w.push(
                "No read is marked as a duplicate and the header lists no duplicate-marking \
                 program: duplicates are probably not marked, so the duplicate filter removes nothing."
                    .into(),
            );
        } else {
            w.push(format!(
                "No read is marked as a duplicate although the header lists {}: duplicates were \
                 probably removed from the file (depth is then already without duplicates).",
                dedup.join(", ")
            ));
        }
    }
    // MAPQ.
    let lowest_mapq = c.mapq.iter().position(|&n| n > 0).map(|q| q as u32);
    let from_header = header_mapq_filter(&header);
    if let Some((q, cl)) = &from_header {
        w.push(format!(
            "The header shows a MAPQ filter of {q} applied before GeneCov ('{cl}'): reads with \
             MAPQ below {q} are not in the file."
        ));
    }
    if let Some(m) = lowest_mapq {
        if m > 0 && c.primary_mapped >= 1000 {
            let mut msg = format!(
                "No mapped read has MAPQ 0; the lowest MAPQ is {m}. Reads with lower MAPQ were \
                 probably removed before GeneCov."
            );
            if opt.min_mapq > 0 && (opt.min_mapq as u32) <= m {
                msg.push_str(&format!(
                    " The MAPQ >= {} filter therefore removes nothing.",
                    opt.min_mapq
                ));
            }
            w.push(msg);
        }
    }
    let effective_mapq = (opt.min_mapq > 0)
        .then(|| {
            c.mapq
                .iter()
                .enumerate()
                .skip(opt.min_mapq as usize)
                .find(|(_, &n)| n > 0)
                .map(|(q, _)| q as u32)
        })
        .flatten();
    // Base qualities.
    let bq_values: Vec<u8> =
        c.bq.iter()
            .enumerate()
            .filter(|(q, &n)| n > 0 && *q < 255)
            .map(|(q, _)| q as u8)
            .collect();
    let effective_bq = (opt.min_bq > 0)
        .then(|| {
            bq_values
                .iter()
                .find(|&&q| q as i32 >= opt.min_bq)
                .map(|&q| q as u32)
        })
        .flatten();
    let list = |v: &[u8]| {
        v.iter()
            .map(|q| q.to_string())
            .collect::<Vec<_>>()
            .join(", ")
    };
    match bq_values.len() {
        0 => {}
        1 => w.push(format!(
            "Every base has quality {}: the file carries no real base qualities, so the BQ \
             filter either keeps or removes everything.",
            bq_values[0]
        )),
        n if n <= 8 => {
            let mut msg = format!(
                "Base qualities are binned into {n} values ({}), for example by lossy CRAM \
                 compression or the sequencer.",
                list(&bq_values)
            );
            if let Some(e) = effective_bq {
                if e as i32 != opt.min_bq {
                    msg.push_str(&format!(
                        " BQ >= {} therefore acts as BQ >= {e}.",
                        opt.min_bq
                    ));
                }
            }
            w.push(msg);
        }
        _ => {}
    }
    if let Some(&low) = bq_values.first() {
        if opt.min_bq > 0 && low as i32 >= opt.min_bq && bq_values.len() > 1 {
            w.push(format!(
                "The lowest base quality is {low}: the BQ >= {} filter removes nothing. \
                 Low-quality bases may have been masked or removed before GeneCov.",
                opt.min_bq
            ));
        }
    }
    if c.no_qual > 0 {
        w.push(format!(
            "{:.2}% of mapped reads have no base qualities ('*'): all their bases pass the BQ \
             filter, as in samtools.",
            pct(c.no_qual, c.primary_mapped)
        ));
    }
    if c.unnamed_paired > 0 && opt.remove_overlaps {
        w.push(format!(
            "{} paired reads have no name (lossy CRAM): their mates cannot be matched, so \
             overlapping mates of these reads are counted twice.",
            c.unnamed_paired
        ));
    }
    QcReport {
        lowest_mapq,
        bq_values,
        effective_mapq,
        effective_bq,
        warnings: w,
        header,
        counts: Some(c),
    }
}

impl QcReport {
    pub fn duplicate_pct(&self) -> Option<f64> {
        self.counts
            .as_ref()
            .map(|c| pct(c.duplicate, c.primary_mapped))
    }

    pub fn mapq0_pct(&self) -> Option<f64> {
        self.counts
            .as_ref()
            .map(|c| pct(c.mapq[0], c.primary_mapped))
    }

    pub fn no_qual_pct(&self) -> Option<f64> {
        self.counts
            .as_ref()
            .map(|c| pct(c.no_qual, c.primary_mapped))
    }

    pub fn mean_read_length(&self) -> Option<f64> {
        self.counts
            .as_ref()
            .filter(|c| c.primary_mapped > 0)
            .map(|c| c.bases as f64 / c.primary_mapped as f64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read<'a>(name: &'a [u8], flag: u16, mapq: u8, qual: &'a [u8]) -> Read<'a> {
        Read {
            tid: 0,
            pos: 0,
            flag,
            mapq,
            mtid: -1,
            mpos: -1,
            name,
            cigar: &[],
            qual,
            l_qseq: qual.len(),
        }
    }

    #[test]
    fn prefiltered_file_gives_warnings() {
        let mut c = ReadCounts::default();
        let q = [2u8, 12, 23, 37];
        for i in 0..2000 {
            let name = format!("r{i}");
            c.observe(&read(
                name.as_bytes(),
                0,
                if i % 2 == 0 { 30 } else { 60 },
                &q,
            ));
        }
        let h = header_info(
            "@HD\tVN:1.6\tSO:coordinate\n@PG\tID:samtools\tPN:samtools\tCL:samtools view -q 30 -b in.bam\n",
        );
        let opt = DepthOptions {
            min_mapq: 20,
            min_bq: 20,
            remove_overlaps: true,
            ..Default::default()
        };
        let r = assess(h, c, &opt);
        assert_eq!(r.lowest_mapq, Some(30));
        assert_eq!(r.effective_mapq, Some(30));
        assert_eq!(r.bq_values, vec![2, 12, 23, 37]);
        assert_eq!(r.effective_bq, Some(23));
        let all = r.warnings.join("\n");
        assert!(all.contains("MAPQ filter of 30"), "{all}");
        assert!(all.contains("removes nothing"), "{all}");
        assert!(all.contains("acts as BQ >= 23"), "{all}");
        assert!(all.contains("not marked"), "{all}");
    }

    #[test]
    fn plain_file_gives_no_warning() {
        let mut c = ReadCounts::default();
        let q: Vec<u8> = (2..42).collect();
        for i in 0..2000u32 {
            let f = if i % 10 == 0 { flag::DUP } else { 0 };
            let name = format!("r{i}");
            c.observe(&read(name.as_bytes(), f, (i % 61) as u8, &q));
        }
        let h = header_info("@HD\tSO:coordinate\n@PG\tID:MarkDuplicates\tPN:MarkDuplicates\n");
        let r = assess(h, c, &DepthOptions::default());
        assert!(r.warnings.is_empty(), "{:?}", r.warnings);
    }

    #[test]
    fn option_values_in_command_lines() {
        let w: Vec<&str> = "samtools view -q20 --min-MQ=5 x".split(' ').collect();
        assert_eq!(option_value(&w, &["-q"]), Some(20));
        assert_eq!(option_value(&w, &["--min-MQ"]), Some(5));
    }
}
