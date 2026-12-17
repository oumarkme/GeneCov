// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Depth summaries of a set of target bases, and runs of low depth.

/// A region passes when at least `pct` percent of its bases have depth >= `depth`.
#[derive(Clone, Copy, Debug)]
pub struct PassRule {
    pub depth: u32,
    pub pct: f64,
}

#[derive(Clone, Debug, Default)]
pub struct Stats {
    pub bases: usize,
    pub mean: f64,
    /// Middle value; the mean of the two middle values for an even count.
    pub median: f64,
    pub min: u32,
    pub max: u32,
    /// Percent of bases with depth >= each threshold, in the order given.
    pub pct: Vec<f64>,
    /// Percent of bases with depth >= the pass depth.
    pub pct_pass: f64,
    /// Bases below the pass depth.
    pub low_bases: usize,
    pub pass: bool,
}

/// Summarizes `depths` (reordered in place). An empty slice gives `None`.
pub fn summarize(depths: &mut [u32], thresholds: &[u32], rule: PassRule) -> Option<Stats> {
    let n = depths.len();
    if n == 0 {
        return None;
    }
    let sum: u64 = depths.iter().map(|&d| d as u64).sum();
    let at_least = |t: u32| depths.iter().filter(|&&d| d >= t).count();
    let pct = thresholds
        .iter()
        .map(|&t| 100.0 * at_least(t) as f64 / n as f64)
        .collect();
    let ok = at_least(rule.depth);
    let pct_pass = 100.0 * ok as f64 / n as f64;
    let min = *depths.iter().min().unwrap();
    let max = *depths.iter().max().unwrap();
    let mid = n / 2;
    let (_, &mut hi, _) = depths.select_nth_unstable(mid);
    let median = if n % 2 == 1 {
        hi as f64
    } else {
        let lo = *depths[..mid].iter().max().unwrap();
        (lo as f64 + hi as f64) / 2.0
    };
    Some(Stats {
        bases: n,
        mean: sum as f64 / n as f64,
        median,
        min,
        max,
        pct,
        pct_pass,
        low_bases: n - ok,
        // A tiny tolerance keeps 95% from failing on rounding (e.g. 19/20 bases).
        pass: pct_pass + 1e-9 >= rule.pct,
    })
}

/// A run of consecutive bases below the pass depth, 0-based half-open.
#[derive(Clone, Debug, PartialEq)]
pub struct Run {
    pub start: i64,
    pub end: i64,
    pub min: u32,
    pub mean: f64,
}

/// Runs of depth below `below` in `(position, depth)` pairs given in increasing position.
/// A gap in positions ends a run.
pub fn low_runs(points: impl IntoIterator<Item = (i64, u32)>, below: u32) -> Vec<Run> {
    let mut out = Vec::new();
    let mut cur: Option<(i64, i64, u32, u64)> = None;
    for (p, d) in points {
        let low = d < below;
        cur = match cur {
            Some((s, e, mn, sum)) if low && p == e => Some((s, p + 1, mn.min(d), sum + d as u64)),
            Some(c) => {
                out.push(finish(c));
                low.then_some((p, p + 1, d, d as u64))
            }
            None => low.then_some((p, p + 1, d, d as u64)),
        };
    }
    if let Some(c) = cur {
        out.push(finish(c));
    }
    out
}

fn finish((s, e, min, sum): (i64, i64, u32, u64)) -> Run {
    Run {
        start: s,
        end: e,
        min,
        mean: sum as f64 / (e - s) as f64,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn summary_values() {
        let rule = PassRule {
            depth: 20,
            pct: 75.0,
        };
        let mut d = vec![30, 10, 20, 40];
        let s = summarize(&mut d, &[1, 30], rule).unwrap();
        assert_eq!((s.bases, s.min, s.max), (4, 10, 40));
        assert_eq!(s.mean, 25.0);
        assert_eq!(s.median, 25.0);
        assert_eq!(s.pct, vec![100.0, 50.0]);
        assert_eq!((s.pct_pass, s.low_bases, s.pass), (75.0, 1, true));
        let mut odd = vec![5, 1, 9];
        assert_eq!(summarize(&mut odd, &[], rule).unwrap().median, 5.0);
        assert!(summarize(&mut [], &[], rule).is_none());
    }

    #[test]
    fn runs_break_at_good_bases_and_gaps() {
        let pts = vec![(10, 5), (11, 0), (12, 25), (13, 3), (20, 2), (21, 30)];
        let r = low_runs(pts, 20);
        let spans: Vec<_> = r.iter().map(|x| (x.start, x.end, x.min)).collect();
        assert_eq!(spans, vec![(10, 12, 0), (13, 14, 3), (20, 21, 2)]);
        assert_eq!(r[0].mean, 2.5);
    }
}
