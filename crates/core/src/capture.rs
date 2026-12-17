// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Capture design: how much of each target lies inside the regions of a capture BED.
//! Intervals are 0-based half-open. Contig names match across styles (`1`, `chr1`; `MT`, `chrM`).

use std::collections::HashMap;

use crate::run::Region;

#[derive(Clone, Debug, Default)]
pub struct Capture {
    /// File name, for the Settings sheet.
    pub name: String,
    /// Merged, sorted intervals per contig, keyed by [`contig_key`].
    by_contig: HashMap<String, Vec<(i64, i64)>>,
}

/// Contig name without `chr`; every mitochondrial spelling becomes `M`.
fn contig_key(c: &str) -> String {
    let bare = c.strip_prefix("chr").unwrap_or(c);
    match bare {
        "MT" | "M" => "M".into(),
        _ => bare.into(),
    }
}

impl Capture {
    pub fn new(name: &str, regions: &[Region]) -> Capture {
        let mut by_contig: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
        for r in regions.iter().filter(|r| r.end > r.start) {
            by_contig
                .entry(contig_key(&r.contig))
                .or_default()
                .push((r.start, r.end));
        }
        for v in by_contig.values_mut() {
            v.sort_unstable();
            let mut merged: Vec<(i64, i64)> = Vec::with_capacity(v.len());
            for &(s, e) in v.iter() {
                match merged.last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => merged.push((s, e)),
                }
            }
            *v = merged;
        }
        Capture {
            name: name.into(),
            by_contig,
        }
    }

    /// Bases of `ivs` (non-overlapping) inside the capture, and their total length.
    pub fn covered(&self, contig: &str, ivs: &[(i64, i64)]) -> (i64, i64) {
        let total: i64 = ivs.iter().map(|(s, e)| (e - s).max(0)).sum();
        let Some(cap) = self.by_contig.get(&contig_key(contig)) else {
            return (0, total);
        };
        let mut inside = 0;
        for &(s, e) in ivs {
            let first = cap.partition_point(|x| x.1 <= s);
            for &(cs, ce) in cap[first..].iter().take_while(|x| x.0 < e) {
                inside += ce.min(e) - cs.max(s);
            }
        }
        (inside, total)
    }

    /// Percent of `ivs` inside the capture; `None` for an empty target.
    pub fn pct(&self, contig: &str, ivs: &[(i64, i64)]) -> Option<f64> {
        let (inside, total) = self.covered(contig, ivs);
        (total > 0).then(|| 100.0 * inside as f64 / total as f64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn overlap_merging_and_contig_styles() {
        let r = |c: &str, s, e| Region {
            name: String::new(),
            contig: c.into(),
            start: s,
            end: e,
        };
        let cap = Capture::new(
            "c",
            &[
                r("chr1", 100, 200),
                r("chr1", 150, 250),
                r("chr1", 300, 310),
                r("chrM", 0, 50),
            ],
        );
        // [100,250) and [300,310) after merging.
        assert_eq!(cap.covered("1", &[(90, 110), (240, 305)]), (25, 85));
        assert_eq!(cap.covered("chr1", &[(250, 300)]), (0, 50));
        assert_eq!(cap.pct("MT", &[(0, 100)]), Some(50.0));
        assert_eq!(cap.pct("2", &[(0, 10)]), Some(0.0));
        assert_eq!(cap.pct("1", &[]), None);
    }
}
