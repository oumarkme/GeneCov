// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! BED reading with the rules of samtools `bedidx.c` 1.25 (`bed_read`).
//!
//! * Blank lines and lines starting with `#` (after leading white space) are skipped.
//! * Fields are split on any white space; columns after the third are kept as the name
//!   (fourth column) or ignored.
//! * A line with one number is a 1-based position (VCF style): `chr 100` is `[99, 100)`.
//! * `browser` and `track` lines are skipped only when they do not parse as intervals.
//! * An end before the start is an error.

/// One BED line: contig, 0-based start, end, and the fourth column if any.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BedRecord {
    pub contig: String,
    pub start: i64,
    pub end: i64,
    pub name: Option<String>,
}

/// Leading unsigned decimal like `sscanf("%" SCNu64)`: optional `+`, then digits.
fn leading_u64(s: &str) -> Option<u64> {
    let s = s.strip_prefix('+').unwrap_or(s);
    let n = s.bytes().take_while(u8::is_ascii_digit).count();
    s[..n].parse().ok()
}

/// Parses BED text.
pub fn parse(text: &str) -> Result<Vec<BedRecord>, String> {
    let mut out = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.trim_end_matches('\r');
        let t = line.trim_start();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let mut f = t.split_ascii_whitespace();
        let contig = f.next().unwrap_or_default();
        let a = f.next().and_then(leading_u64);
        let b = a.and(f.next()).and_then(leading_u64);
        let (start, end) = match (a, b) {
            (Some(p), None) if p > 0 => (p - 1, p),
            (Some(s), Some(e)) if e >= s => (s, e),
            _ => {
                if contig == "browser" || contig == "track" {
                    continue;
                }
                return Err(format!(
                    "BED line {}: cannot read an interval: {line}",
                    i + 1
                ));
            }
        };
        let name = f.next().map(str::to_string);
        out.push(BedRecord {
            contig: contig.to_string(),
            start: start as i64,
            end: end as i64,
            name,
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rules() {
        let t = "# c\n\ntrack name=x\nchr1\t10\t20\tG1|e1\nchr2 100\n  chr3 5 5\n";
        let r = parse(t).unwrap();
        assert_eq!(r.len(), 3);
        assert_eq!(
            (r[0].start, r[0].end, r[0].name.as_deref()),
            (10, 20, Some("G1|e1"))
        );
        assert_eq!((r[1].start, r[1].end), (99, 100));
        assert_eq!((r[2].start, r[2].end), (5, 5));
        assert!(parse("chr1\t20\t10\n").is_err());
    }
}
