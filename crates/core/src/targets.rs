// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Target positions: BED intervals merged per contig, each base given one slot in a depth array.

use std::collections::HashMap;

/// Merged target intervals per contig of an alignment header.
#[derive(Clone, Debug, Default)]
pub struct Targets {
    names: Vec<String>,
    /// Per contig: sorted, non-overlapping, non-adjacent 0-based half-open intervals.
    ivs: Vec<Vec<(i64, i64)>>,
    /// Per contig: index in the depth array of each interval's first base.
    offsets: Vec<Vec<usize>>,
    total: usize,
    /// Intervals on contigs that are not in the header.
    pub missing: Vec<(String, i64, i64)>,
}

impl Targets {
    /// Builds targets for `contigs` (header order, with lengths) from 0-based half-open
    /// intervals. Overlapping or adjacent intervals are merged; empty ones are dropped. An
    /// interval past the contig end is an error.
    pub fn from_intervals(
        contigs: &[(String, u64)],
        intervals: &[(String, i64, i64)],
    ) -> Result<Targets, String> {
        let index: HashMap<&str, usize> = contigs
            .iter()
            .enumerate()
            .map(|(i, (n, _))| (n.as_str(), i))
            .collect();
        let mut per: Vec<Vec<(i64, i64)>> = vec![Vec::new(); contigs.len()];
        let mut missing = Vec::new();
        for (name, s, e) in intervals {
            let Some(&t) = index.get(name.as_str()) else {
                missing.push((name.clone(), *s, *e));
                continue;
            };
            if *s < 0 || e < s {
                return Err(format!("Invalid interval {name}:{s}-{e}."));
            }
            if *e as u64 > contigs[t].1 {
                return Err(format!(
                    "Interval {name}:{s}-{e} ends past the contig length {}.",
                    contigs[t].1
                ));
            }
            if s < e {
                per[t].push((*s, *e));
            }
        }
        let mut offsets = Vec::with_capacity(per.len());
        let mut total = 0usize;
        for v in per.iter_mut() {
            v.sort_unstable();
            let mut merged: Vec<(i64, i64)> = Vec::with_capacity(v.len());
            for &(s, e) in v.iter() {
                match merged.last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => merged.push((s, e)),
                }
            }
            let mut off = Vec::with_capacity(merged.len());
            for &(s, e) in &merged {
                off.push(total);
                total += (e - s) as usize;
            }
            *v = merged;
            offsets.push(off);
        }
        Ok(Targets {
            names: contigs.iter().map(|(n, _)| n.clone()).collect(),
            ivs: per,
            offsets,
            total,
            missing,
        })
    }

    /// Number of target bases.
    pub fn total_len(&self) -> usize {
        self.total
    }

    pub fn contig_names(&self) -> &[String] {
        &self.names
    }

    /// Merged intervals of contig `tid` (empty for an unknown `tid`).
    pub fn intervals(&self, tid: usize) -> &[(i64, i64)] {
        self.ivs.get(tid).map_or(&[], |v| v.as_slice())
    }

    /// Depth-array index of 0-based position `p` on contig `tid`, if it is a target.
    pub fn slot(&self, tid: usize, p: i64) -> Option<usize> {
        let ivs = self.intervals(tid);
        let j = ivs.partition_point(|&(_, e)| e <= p);
        match ivs.get(j) {
            Some(&(s, _)) if s <= p => Some(self.offsets[tid][j] + (p - s) as usize),
            _ => None,
        }
    }

    /// Calls `f(position, slot)` for each target position in `[start, end)` of contig `tid`.
    #[inline]
    pub fn for_each_overlap(
        &self,
        tid: usize,
        start: i64,
        end: i64,
        mut f: impl FnMut(i64, usize),
    ) {
        if start >= end {
            return;
        }
        let ivs = self.intervals(tid);
        let mut j = ivs.partition_point(|&(_, e)| e <= start);
        while j < ivs.len() && ivs[j].0 < end {
            let (s, e) = ivs[j];
            let (a, b) = (start.max(s), end.min(e));
            let off = self.offsets[tid][j] as i64 - s;
            for p in a..b {
                f(p, (off + p) as usize);
            }
            j += 1;
        }
    }

    /// Every target position in order: (contig index, 0-based position, slot).
    pub fn positions(&self) -> impl Iterator<Item = (usize, i64, usize)> + '_ {
        self.ivs.iter().enumerate().flat_map(move |(t, v)| {
            v.iter().enumerate().flat_map(move |(j, &(s, e))| {
                let off = self.offsets[t][j];
                (s..e).map(move |p| (t, p, off + (p - s) as usize))
            })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merge_and_slots() {
        let contigs = vec![("a".to_string(), 100), ("b".to_string(), 50)];
        let iv = vec![
            ("b".to_string(), 5, 10),
            ("a".to_string(), 20, 30),
            ("a".to_string(), 10, 20),
            ("a".to_string(), 25, 27),
            ("a".to_string(), 40, 40),
            ("z".to_string(), 1, 2),
        ];
        let t = Targets::from_intervals(&contigs, &iv).unwrap();
        assert_eq!(t.intervals(0), &[(10, 30)]);
        assert_eq!(t.total_len(), 25);
        assert_eq!(t.slot(0, 10), Some(0));
        assert_eq!(t.slot(0, 30), None);
        assert_eq!(t.slot(1, 5), Some(20));
        assert_eq!(t.missing.len(), 1);
        let mut seen = vec![];
        t.for_each_overlap(0, 28, 50, |p, k| seen.push((p, k)));
        assert_eq!(seen, vec![(28, 18), (29, 19)]);
        assert_eq!(t.positions().count(), 25);
    }

    #[test]
    fn past_contig_end_is_an_error() {
        let contigs = vec![("a".to_string(), 100)];
        assert!(Targets::from_intervals(&contigs, &[("a".into(), 90, 101)]).is_err());
    }
}
