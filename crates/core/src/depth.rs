// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Per-base read depth with the rules of `samtools depth` 1.25 (`bam2depth.c`).
//!
//! The rules and the line numbers they come from are in `docs/depth_spec.md`. Records must be fed
//! in file order: with overlap removal the result depends on every earlier record.

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

use crate::targets::Targets;

/// SAM flag bits used here.
pub mod flag {
    pub const PAIRED: u16 = 0x1;
    pub const UNMAP: u16 = 0x4;
    pub const MUNMAP: u16 = 0x8;
    pub const SECONDARY: u16 = 0x100;
    pub const QCFAIL: u16 = 0x200;
    pub const DUP: u16 = 0x400;
    pub const SUPPLEMENTARY: u16 = 0x800;
}

/// CIGAR operation codes as stored in BAM.
pub mod op {
    pub const M: u8 = 0;
    pub const I: u8 = 1;
    pub const D: u8 = 2;
    pub const N: u8 = 3;
    pub const S: u8 = 4;
    pub const H: u8 = 5;
    pub const P: u8 = 6;
    pub const EQ: u8 = 7;
    pub const X: u8 = 8;
}

/// Read and base filters; `Default` gives the samtools defaults.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DepthOptions {
    /// Skip a record with any of these flags (`-G` adds, `-g` removes).
    pub excl_flags: u16,
    /// If non-zero, keep a record only with at least one of these flags (`--incl-flags`).
    pub incl_flags: u16,
    /// Keep a record only with all of these flags (`--require-flags`).
    pub require_flags: u16,
    /// Minimum mapping quality (`-Q`).
    pub min_mapq: i32,
    /// Minimum base quality (`-q`).
    pub min_bq: i32,
    /// Minimum used query length (`-l`).
    pub min_len: i64,
    /// Count the overlap of a read pair once (`-s`).
    pub remove_overlaps: bool,
    /// Count deletions as covered (`-J`).
    pub count_deletions: bool,
}

impl Default for DepthOptions {
    fn default() -> Self {
        DepthOptions {
            excl_flags: flag::UNMAP | flag::SECONDARY | flag::QCFAIL | flag::DUP,
            incl_flags: 0,
            require_flags: 0,
            min_mapq: 0,
            min_bq: 0,
            min_len: 0,
            remove_overlaps: false,
            count_deletions: false,
        }
    }
}

/// The fields of one alignment record that depth needs, with htslib conventions:
/// -1 for a missing reference, position, or mate; MAPQ 255 when missing.
#[derive(Clone, Copy, Debug)]
pub struct Read<'a> {
    pub tid: i32,
    /// 0-based leftmost position.
    pub pos: i64,
    pub flag: u16,
    pub mapq: u8,
    pub mtid: i32,
    pub mpos: i64,
    pub name: &'a [u8],
    /// (operation code, length) pairs.
    pub cigar: &'a [(u8, u32)],
    /// Base qualities; all 0xFF when QUAL is `*`; empty when SEQ is `*`.
    pub qual: &'a [u8],
    /// Number of bases in SEQ (0 when SEQ is `*`).
    pub l_qseq: usize,
}

/// `bam_endpos`: one past the last reference base; pos + 1 when nothing is aligned.
pub fn end_pos(r: &Read) -> i64 {
    let rlen: i64 = if r.flag & flag::UNMAP != 0 {
        0
    } else {
        r.cigar
            .iter()
            .filter(|(o, _)| matches!(*o, op::M | op::D | op::N | op::EQ | op::X))
            .map(|&(_, l)| l as i64)
            .sum()
    };
    r.pos + if rlen == 0 { 1 } else { rlen }
}

/// `qlen_used`: SEQ length without leading and trailing soft clips, or with SEQ `*` the sum of
/// M, I, =, and X lengths.
pub fn used_query_len(r: &Read) -> i64 {
    if r.l_qseq > 0 {
        let mut l = r.l_qseq as i64;
        let mut kl = 0;
        while kl < r.cigar.len() && r.cigar[kl].0 == op::S {
            l -= r.cigar[kl].1 as i64;
            kl += 1;
        }
        let mut kr = r.cigar.len();
        while kr > kl + 1 && r.cigar[kr - 1].0 == op::S {
            l -= r.cigar[kr - 1].1 as i64;
            kr -= 1;
        }
        l
    } else {
        r.cigar
            .iter()
            .filter(|(o, _)| matches!(*o, op::M | op::I | op::EQ | op::X))
            .map(|&(_, l)| l as i64)
            .sum()
    }
}

/// Fast hash for read names (FxHash-style multiply and rotate, 8 bytes at a time). The map still
/// compares whole names, so the hash only affects speed, never which entry matches.
#[derive(Default)]
struct NameHasher(u64);

impl Hasher for NameHasher {
    fn write(&mut self, bytes: &[u8]) {
        const K: u64 = 0x517c_c1b7_2722_0a95;
        let mut h = self.0;
        let (chunks, rest) = bytes.as_chunks::<8>();
        for c in chunks {
            let w = u64::from_le_bytes(*c);
            h = (h.rotate_left(5) ^ w).wrapping_mul(K);
        }
        for &b in rest {
            h = (h.rotate_left(5) ^ b as u64).wrapping_mul(K);
        }
        self.0 = h;
    }

    fn write_usize(&mut self, n: usize) {
        self.0 = (self.0.rotate_left(5) ^ n as u64).wrapping_mul(0x517c_c1b7_2722_0a95);
    }

    fn finish(&self) -> u64 {
        // Mix the high bits down: the table indexes with the low bits.
        let h = self.0;
        h ^ (h >> 29) ^ (h >> 47)
    }
}

type NameMap = HashMap<Box<[u8]>, i64, BuildHasherDefault<NameHasher>>;

/// Accumulates the depth of one input file over a set of target positions.
pub struct DepthCounter<'t> {
    targets: &'t Targets,
    opt: DepthOptions,
    depth: Vec<u32>,
    /// QNAME -> end position of the first-seen read of a pair (`-s`).
    overlaps: NameMap,
    last: (i32, i64),
    /// Records that passed the filters.
    pub n_used: u64,
    /// Records skipped by the filters.
    pub n_filtered: u64,
}

impl<'t> DepthCounter<'t> {
    pub fn new(targets: &'t Targets, opt: DepthOptions) -> Self {
        DepthCounter {
            depth: vec![0; targets.total_len()],
            targets,
            opt,
            overlaps: NameMap::default(),
            last: (-1, -1),
            n_used: 0,
            n_filtered: 0,
        }
    }

    /// Whether a record passes the record filters (spec section 2).
    pub fn passes(&self, r: &Read) -> bool {
        let o = &self.opt;
        // Unmapped reads are always skipped: samtools with `-g UNMAP` adds part of their CIGAR
        // depending on the reads around them (docs/depth_spec.md, section 4).
        if r.tid < 0 || r.flag & (o.excl_flags | flag::UNMAP) != 0 {
            return false;
        }
        if o.incl_flags != 0 && r.flag & o.incl_flags == 0 {
            return false;
        }
        if r.flag & o.require_flags != o.require_flags {
            return false;
        }
        if (r.mapq as i32) < o.min_mapq {
            return false;
        }
        !(o.min_len != 0 && used_query_len(r) < o.min_len)
    }

    /// Adds one record. Records must come in file order (sorted by reference and position).
    pub fn push(&mut self, r: &Read) -> Result<(), String> {
        if r.tid < 0 {
            return Ok(());
        }
        if !self.passes(r) {
            self.n_filtered += 1;
            return Ok(());
        }
        if (r.tid, r.pos) < self.last {
            return Err(format!(
                "The file is not sorted by position (read {} at reference {} position {}).",
                String::from_utf8_lossy(r.name),
                r.tid,
                r.pos + 1
            ));
        }
        self.last = (r.tid, r.pos);
        self.n_used += 1;

        let end = end_pos(r);
        let mut clip: i64 = 0;
        if self.opt.remove_overlaps && r.flag & flag::PAIRED != 0 && r.flag & flag::MUNMAP == 0 {
            if let Some(e) = self.overlaps.remove(r.name) {
                clip = e;
            } else if r.mpos == -1 || (r.tid == r.mtid && r.mpos <= end) {
                self.overlaps.insert(r.name.into(), end);
            }
        }
        self.add(r, clip)
    }

    fn add(&mut self, r: &Read, clip: i64) -> Result<(), String> {
        let ivs = self.targets.intervals(r.tid as usize);
        if ivs.is_empty() {
            return check_ops(r);
        }
        let min_bq = self.opt.min_bq;
        let mut i = r.pos;
        let mut spos: usize = 0;
        for &(o, len) in r.cigar {
            let len64 = len as i64;
            match o {
                op::M | op::EQ | op::X => {
                    let qual = r.qual;
                    let base = spos as i64 - i;
                    self.targets.for_each_overlap(
                        r.tid as usize,
                        i.max(clip),
                        i + len64,
                        |p, k| {
                            let q = (p + base) as usize;
                            if min_bq <= 0 || q >= qual.len() || qual[q] as i32 >= min_bq {
                                self.depth[k] += 1;
                            }
                        },
                    );
                    spos += len as usize;
                    i += len64;
                }
                op::D if self.opt.count_deletions => {
                    let pass = if spos < r.l_qseq {
                        min_bq <= 0 || spos >= r.qual.len() || r.qual[spos] as i32 >= min_bq
                    } else {
                        true
                    };
                    if pass {
                        self.targets.for_each_overlap(
                            r.tid as usize,
                            i.max(clip),
                            i + len64,
                            |_, k| self.depth[k] += 1,
                        );
                    }
                    i += len64;
                }
                op::D | op::N => i += len64,
                op::I | op::S => spos += len as usize,
                op::H | op::P => {}
                _ => return Err(unsupported(o)),
            }
        }
        Ok(())
    }

    /// Adds the counts of another counter over the same targets.
    pub fn merge(&mut self, other: &DepthCounter) {
        for (a, b) in self.depth.iter_mut().zip(&other.depth) {
            *a += b;
        }
        self.n_used += other.n_used;
        self.n_filtered += other.n_filtered;
    }

    /// Depth at every target position, in the order of [`Targets`].
    pub fn depth(&self) -> &[u32] {
        &self.depth
    }

    pub fn into_depth(self) -> Vec<u32> {
        self.depth
    }
}

/// Worker thread for a record. With overlap removal, every record of one name goes to the same
/// worker, in file order, so each worker sees exactly the name-table operations a single counter
/// would for those names; depth adds up across workers.
fn shard_of(i: usize, flag: u16, name: &[u8], by_name: bool, shards: usize) -> usize {
    if shards == 1 {
        0
    } else if by_name && flag & flag::PAIRED != 0 && flag & flag::MUNMAP == 0 {
        let mut h = NameHasher::default();
        h.write(name);
        (h.finish() % shards as u64) as usize
    } else {
        i % shards
    }
}

/// Number of depth workers for `threads`, keeping their depth arrays under about 512 MB.
pub fn shard_count(threads: usize, targets: &Targets, sets: usize) -> usize {
    let per = (targets.total_len() * 4 * sets.max(1)).max(1);
    (threads / 3).clamp(1, 8).min((512 << 20) / per).max(1)
}

/// Reads a whole file once and counts depth for each option set in `opts`, on `shards` worker
/// threads, together with the input-check counts (each worker counts its own records; the
/// base-quality sample takes every 8th read of each worker). `on_batch` runs on the reading thread
/// after each batch (progress, stop requests). Returns one counter per option set.
pub fn count_file<'t>(
    aln: &crate::input::Alignment,
    threads: usize,
    reference: Option<&noodles::fasta::Repository>,
    targets: &'t Targets,
    opts: &[DepthOptions],
    shards: usize,
    mut on_batch: impl FnMut(&crate::input::RecBatch) -> Result<(), String>,
) -> Result<Counted<'t>, String> {
    use crate::input::{RecBatch, Scratch, Skip, Span};
    use crate::qc::ReadCounts;
    use std::sync::mpsc::sync_channel;
    use std::sync::Arc;

    let shards = shards.max(1);
    let by_name = opts.iter().any(|o| o.remove_overlaps);
    std::thread::scope(|sc| {
        let mut txs = Vec::new();
        let mut workers = Vec::new();
        for me in 0..shards {
            let (tx, rx) = sync_channel::<Arc<RecBatch>>(8);
            txs.push(tx);
            workers.push(sc.spawn(
                move || -> Result<(Vec<DepthCounter<'t>>, ReadCounts, Vec<Skip>, i64), String> {
                    let mut cs: Vec<DepthCounter<'t>> = opts
                        .iter()
                        .map(|o| DepthCounter::new(targets, o.clone()))
                        .collect();
                    let mut qc = ReadCounts::default();
                    let mut s = Scratch::default();
                    let mut bad = Vec::new();
                    let mut longest = 0i64;
                    for b in rx {
                        b.for_each_selected(
                            &mut s,
                            |i, f, n| shard_of(i, f, n, by_name, shards) == me,
                            |r| {
                                qc.observe(r);
                                longest = longest.max(ref_len(r));
                                cs.iter_mut().try_for_each(|c| c.push(r))
                            },
                            |k| bad.push(k),
                        )?;
                    }
                    Ok((cs, qc, bad, longest))
                },
            ));
        }
        let mut last = (-1i32, -1i64);
        // Gap ranges are where skipped records start; `true` marks a range whose end still needs
        // the reach of the longest alignment, added once all records are read.
        let mut gaps: Vec<(Gap, bool)> = Vec::new();
        // Skips with no known span wait for the next record to bound them.
        let mut open: Vec<((i32, i64), String)> = Vec::new();
        let read = aln.for_each_batch(threads, reference, |b| {
            if !b.is_empty() {
                let (tid, pos) = b.position(0);
                for (from, reason) in open.drain(..) {
                    let to = if tid >= 0 { (tid, pos) } else { END };
                    let range = Some((from, to));
                    gaps.push((Gap { range, reason }, tid >= 0));
                }
            }
            for k in b.skips() {
                let reason = k.reason.clone();
                match k.span {
                    Span::At(t, s, e) => {
                        let range = Some(((t, s), (t, e)));
                        gaps.push((Gap { range, reason }, true))
                    }
                    Span::Unplaced => gaps.push((
                        Gap {
                            range: None,
                            reason,
                        },
                        false,
                    )),
                    Span::Unknown => open.push((last, reason)),
                }
            }
            for i in 0..b.len() {
                let (tid, pos) = b.position(i);
                if tid >= 0 {
                    if (tid, pos) < last {
                        return Err(format!(
                            "The file is not sorted by position (reference {tid}, position {}).",
                            pos + 1
                        ));
                    }
                    last = (tid, pos);
                }
            }
            on_batch(&b)?;
            for tx in &txs {
                tx.send(Arc::clone(&b)).map_err(|_| String::new())?;
            }
            Ok(())
        });
        drop(txs);
        // A worker error explains a failed send, so it comes first.
        let mut merged: Option<(Vec<DepthCounter<'t>>, ReadCounts)> = None;
        let mut first_err: Option<String> = None;
        let mut longest = 0i64;
        for w in workers {
            match w.join().map_err(|_| "A depth worker failed.".to_string())? {
                Ok((cs, qc, bad, long)) => {
                    longest = longest.max(long);
                    for k in bad {
                        let range = match k.span {
                            Span::At(t, s, e) => Some(((t, s), (t, e))),
                            _ => None,
                        };
                        let reach = range.is_some();
                        gaps.push((
                            Gap {
                                range,
                                reason: k.reason,
                            },
                            reach,
                        ));
                    }
                    match merged.as_mut() {
                        None => merged = Some((cs, qc)),
                        Some((m, mq)) => {
                            m.iter_mut().zip(&cs).for_each(|(a, b)| a.merge(b));
                            mq.merge(&qc);
                        }
                    }
                }
                Err(e) => {
                    first_err.get_or_insert(e);
                }
            }
        }
        if let Some(e) = first_err {
            return Err(e);
        }
        if let Some(why) = read? {
            open.push((
                last,
                format!("the file could not be read past this point: {why}"),
            ));
        }
        for (from, reason) in open {
            gaps.push((
                Gap {
                    range: Some((from, END)),
                    reason,
                },
                false,
            ));
        }
        // A skipped record can cover as many bases as the longest alignment read, at least 10 kb.
        let reach = longest.max(MIN_REACH);
        let gaps = gaps
            .into_iter()
            .map(|(mut g, extend)| {
                if let (true, Some((_, to))) = (extend, g.range.as_mut()) {
                    to.1 = to.1.saturating_add(reach);
                }
                g
            })
            .collect();
        let (counters, counts) = merged.ok_or_else(|| "No depth was counted.".to_string())?;
        Ok(Counted {
            counters,
            counts,
            gaps,
        })
    })
}

/// Least reach assumed for a skipped record past where it starts.
const MIN_REACH: i64 = 10_000;

/// Reference bases an alignment covers.
fn ref_len(r: &Read) -> i64 {
    r.cigar
        .iter()
        .filter(|c| matches!(c.0, op::M | op::D | op::N | op::EQ | op::X))
        .map(|c| c.1 as i64)
        .sum()
}
/// Past every contig.
const END: (i32, i64) = (i32::MAX, i64::MAX);

/// Part of the genome where records could not be read, so depth there is incomplete.
#[derive(Clone, Debug)]
pub struct Gap {
    /// `(reference ID, 0-based position)` from (inclusive) and to (exclusive); `None` for records
    /// not placed on the genome, which add no depth.
    pub range: Option<((i32, i64), (i32, i64))>,
    pub reason: String,
}

/// What [`count_file`] returns.
pub struct Counted<'t> {
    pub counters: Vec<DepthCounter<'t>>,
    pub counts: crate::qc::ReadCounts,
    pub gaps: Vec<Gap>,
}

/// Merged gap ranges, to test targets against.
#[derive(Default)]
pub struct GapSet(Vec<((i32, i64), (i32, i64))>);

impl GapSet {
    pub fn new(gaps: &[Gap]) -> GapSet {
        let mut v: Vec<_> = gaps.iter().filter_map(|g| g.range).collect();
        v.sort();
        let mut out: Vec<((i32, i64), (i32, i64))> = Vec::new();
        for (a, b) in v {
            match out.last_mut() {
                Some(l) if a <= l.1 => l.1 = l.1.max(b),
                _ => out.push((a, b)),
            }
        }
        GapSet(out)
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Whether bases `[s, e)` of reference `tid` touch a gap.
    pub fn hits(&self, tid: i32, s: i64, e: i64) -> bool {
        if e <= s {
            return false;
        }
        let i = self.0.partition_point(|r| r.1 <= (tid, s));
        self.0.get(i).is_some_and(|r| r.0 <= (tid, e - 1))
    }
}

fn check_ops(r: &Read) -> Result<(), String> {
    match r.cigar.iter().find(|(o, _)| *o > op::X) {
        Some(&(o, _)) => Err(unsupported(o)),
        None => Ok(()),
    }
}

fn unsupported(o: u8) -> String {
    format!("Unsupported CIGAR operation code {o}.")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaps_merge_and_hit_targets() {
        let g = |a, b, reason: &str| Gap {
            range: Some((a, b)),
            reason: reason.into(),
        };
        let set = GapSet::new(&[
            g((0, 100), (0, 200), "x"),
            g((0, 150), (0, 300), "x"),
            g((2, 50), END, "cut"),
            Gap {
                range: None,
                reason: "unplaced".into(),
            },
        ]);
        assert_eq!(set.0, vec![((0, 100), (0, 300)), ((2, 50), END)]);
        assert!(set.hits(0, 290, 400));
        assert!(!set.hits(0, 300, 400)); // `to` is exclusive
        assert!(!set.hits(0, 0, 100)); // ends just before
        assert!(set.hits(0, 0, 101));
        assert!(!set.hits(1, 0, 1_000_000)); // contig between the gaps
        assert!(set.hits(5, 0, 1)); // after a cut-short file
        assert!(!set.hits(0, 150, 150)); // empty interval
    }
    use crate::targets::Targets;

    fn read<'a>(pos: i64, cigar: &'a [(u8, u32)], qual: &'a [u8]) -> Read<'a> {
        Read {
            tid: 0,
            pos,
            flag: 0,
            mapq: 60,
            mtid: -1,
            mpos: -1,
            name: b"r",
            cigar,
            qual,
            l_qseq: qual.len(),
        }
    }

    fn targets() -> Targets {
        Targets::from_intervals(&[("c1".into(), 100)], &[("c1".into(), 0, 100)]).unwrap()
    }

    #[test]
    fn match_insert_deletion() {
        let t = targets();
        let mut c = DepthCounter::new(&t, DepthOptions::default());
        // 2M 1I 2M 2D 2M from position 10: covers 10,11,12,13,(14,15 deleted),16,17
        let cig = [(op::M, 2), (op::I, 1), (op::M, 2), (op::D, 2), (op::M, 2)];
        c.push(&read(10, &cig, &[30; 7])).unwrap();
        let d = c.depth();
        assert_eq!(&d[9..19], &[0, 1, 1, 1, 1, 0, 0, 1, 1, 0]);
    }

    #[test]
    fn deletion_counted_with_quality_of_next_base() {
        let t = targets();
        let opt = DepthOptions {
            count_deletions: true,
            min_bq: 20,
            ..Default::default()
        };
        let mut c = DepthCounter::new(&t, opt);
        let cig = [(op::M, 2), (op::D, 2), (op::M, 2)];
        // next query base after the deletion (index 2) has quality 10: deletion not counted
        c.push(&read(10, &cig, &[30, 30, 10, 30])).unwrap();
        assert_eq!(&c.depth()[10..16], &[1, 1, 0, 0, 0, 1]);
    }

    #[test]
    fn mapq_255_passes_and_missing_qual_passes() {
        let t = targets();
        let opt = DepthOptions {
            min_mapq: 60,
            min_bq: 30,
            ..Default::default()
        };
        let mut c = DepthCounter::new(&t, opt);
        let cig = [(op::M, 3)];
        let mut r = read(5, &cig, &[0xFF; 3]);
        r.mapq = 255;
        c.push(&r).unwrap();
        assert_eq!(&c.depth()[5..8], &[1, 1, 1]);
    }

    #[test]
    fn overlap_clip_is_keyed_by_name_only() {
        let t = targets();
        let opt = DepthOptions {
            remove_overlaps: true,
            ..Default::default()
        };
        let mut c = DepthCounter::new(&t, opt);
        let cig = [(op::M, 10)];
        let q = [30u8; 10];
        let mut a = read(10, &cig, &q);
        a.flag = flag::PAIRED;
        a.mtid = 0;
        a.mpos = 15;
        let mut b = read(15, &cig, &q);
        b.flag = flag::PAIRED | flag::SUPPLEMENTARY;
        b.mtid = 0;
        b.mpos = 10;
        let mut m = read(15, &cig, &q);
        m.flag = flag::PAIRED;
        m.mtid = 0;
        m.mpos = 10;
        c.push(&a).unwrap(); // inserted, end 20
        c.push(&b).unwrap(); // supplementary consumes the entry: clipped below 20
        c.push(&m).unwrap(); // real mate: not clipped, inserted again
        let d = c.depth();
        assert_eq!(&d[10..15], &[1; 5]);
        assert_eq!(&d[15..20], &[2; 5]);
        assert_eq!(&d[20..25], &[2; 5]);
    }

    #[test]
    fn unsorted_is_an_error() {
        let t = targets();
        let mut c = DepthCounter::new(&t, DepthOptions::default());
        let cig = [(op::M, 3)];
        c.push(&read(20, &cig, &[30; 3])).unwrap();
        assert!(c.push(&read(10, &cig, &[30; 3])).is_err());
    }

    #[test]
    fn used_length_ignores_end_soft_clips() {
        let cig = [(op::S, 3), (op::M, 5), (op::S, 2)];
        let q = [30u8; 10];
        assert_eq!(used_query_len(&read(0, &cig, &q)), 5);
        let only_clip = [(op::S, 4)];
        assert_eq!(used_query_len(&read(0, &only_clip, &[30u8; 4])), 0);
    }
}
