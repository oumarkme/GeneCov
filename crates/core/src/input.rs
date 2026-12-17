// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Streams every record of a BAM or CRAM file, in file order, as [`Read`] values.

use std::fs::File;
use std::io::{self, BufRead as _, Read as _};
use std::num::NonZero;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use noodles::fasta::repository::adapters::IndexedReader as FastaAdapter;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::{bam, bgzf, cram, fasta, sam};

use crate::depth::{op, Read};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Bam,
    Cram,
}

/// Format from the first bytes of the file.
pub fn sniff(path: &Path) -> Result<Format, String> {
    let mut magic = [0u8; 4];
    File::open(path)
        .and_then(|mut f| f.read_exact(&mut magic))
        .map_err(|e| format!("Cannot read {}: {e}", path.display()))?;
    match &magic {
        b"CRAM" => Ok(Format::Cram),
        [0x1f, 0x8b, ..] => Ok(Format::Bam),
        _ => Err(format!("{} is neither BAM nor CRAM.", path.display())),
    }
}

/// Reference FASTA for CRAM decoding. Without a `.fai` next to it the FASTA is indexed in
/// memory first (reads the whole file once).
pub fn reference_repository(path: &Path) -> Result<fasta::Repository, String> {
    let ctx = |e: io::Error| format!("Cannot open the reference {}: {e}", path.display());
    let mut fai = path.as_os_str().to_owned();
    fai.push(".fai");
    if Path::new(&fai).is_file() {
        let reader = fasta::io::indexed_reader::Builder::default()
            .build_from_path(path)
            .map_err(ctx)?;
        return Ok(fasta::Repository::new(FastaAdapter::new(reader)));
    }
    let index = fasta::fs::index(path).map_err(ctx)?;
    let file = std::io::BufReader::new(File::open(path).map_err(ctx)?);
    let reader = fasta::io::IndexedReader::new(file, index);
    Ok(fasta::Repository::new(FastaAdapter::new(reader)))
}

/// An opened alignment file.
pub struct Alignment {
    pub path: PathBuf,
    pub format: Format,
    pub header: sam::Header,
}

impl Alignment {
    pub fn open(path: &Path) -> Result<Alignment, String> {
        let format = sniff(path)?;
        let header = match format {
            Format::Bam => bam::io::reader::Builder
                .build_from_path(path)
                .and_then(|mut r| r.read_header()),
            Format::Cram => cram::io::reader::Builder::default()
                .build_from_path(path)
                .and_then(|mut r| r.read_header()),
        }
        .map_err(|e| format!("Cannot read the header of {}: {e}", path.display()))?;
        Ok(Alignment {
            path: path.to_path_buf(),
            format,
            header,
        })
    }

    /// The header as SAM text.
    pub fn header_text(&self) -> String {
        let mut w = sam::io::Writer::new(Vec::new());
        let _ = w.write_header(&self.header);
        String::from_utf8_lossy(w.get_ref()).into_owned()
    }

    /// Contig names and lengths in header order.
    pub fn contigs(&self) -> Vec<(String, u64)> {
        self.header
            .reference_sequences()
            .iter()
            .map(|(n, rs)| (n.to_string(), usize::from(rs.length()) as u64))
            .collect()
    }

    /// Calls `f` on every record in file order. `threads` decompress BAM blocks or decode CRAM
    /// containers.
    pub fn for_each(
        &self,
        threads: usize,
        reference: Option<&fasta::Repository>,
        mut f: impl FnMut(&Read) -> Result<(), String>,
    ) -> Result<(), String> {
        let mut s = Scratch::default();
        let stop = self.for_each_batch(threads, reference, |b| {
            if let Some(k) = b.skips().first() {
                return Err(k.reason.clone());
            }
            b.for_each(&mut s, |_, r| f(r))
        })?;
        stop.map_or(Ok(()), Err)
    }

    /// Calls `f` on batches of records in file order. A batch can be shared with other threads.
    /// Returns `Some(reason)` when the file cannot be read past some point (damaged or cut short):
    /// every record before that point has reached `f`. An error from `f` ends the reading.
    pub fn for_each_batch(
        &self,
        threads: usize,
        reference: Option<&fasta::Repository>,
        mut f: impl FnMut(Arc<RecBatch>) -> Result<(), String>,
    ) -> Result<Option<String>, String> {
        let ctx = |e: io::Error| format!("Error reading {}: {e}", self.path.display());
        match self.format {
            Format::Bam => {
                let file = File::open(&self.path).map_err(ctx)?;
                let n = NonZero::new(threads.max(1)).unwrap();
                let inner = bgzf::io::MultithreadedReader::with_worker_count(n, file);
                let mut reader = bam::io::Reader::from(inner);
                reader.read_header().map_err(ctx)?;
                let mut src = reader.into_inner();
                let pool: BufferPool = Arc::default();
                let mut carry: Vec<u8> = Vec::new();
                let mut want = BAM_CHUNK;
                loop {
                    let (mut buf, mut offs) = pool.lock().unwrap().pop().unwrap_or_default();
                    buf.clear();
                    offs.clear();
                    buf.append(&mut carry);
                    // Copy straight from the decompressed blocks (no zero-filled buffer).
                    let mut eof = false;
                    let mut stop: Option<String> = None;
                    buf.reserve(want.saturating_sub(buf.len()));
                    while buf.len() < want {
                        let data = match src.fill_buf() {
                            Ok(d) => d,
                            Err(e) => {
                                stop = Some(ctx(e));
                                break;
                            }
                        };
                        if data.is_empty() {
                            eof = true;
                            break;
                        }
                        let take = data.len().min(want - buf.len());
                        buf.extend_from_slice(&data[..take]);
                        src.consume(take);
                    }
                    // Whole records only; the rest starts the next chunk.
                    let mut at = 0;
                    while at + 4 <= buf.len() {
                        let size = u32::from_le_bytes(buf[at..at + 4].try_into().unwrap()) as usize;
                        if !(32..=i32::MAX as usize).contains(&size) {
                            stop = Some(format!(
                                "Error reading {}: a BAM record has an invalid length.",
                                self.path.display()
                            ));
                            break;
                        }
                        if at + 4 + size > buf.len() {
                            break;
                        }
                        offs.push(at);
                        at += 4 + size;
                    }
                    carry.extend_from_slice(&buf[at..]);
                    buf.truncate(at);
                    if stop.is_some() {
                        // Hand over the whole records read so far, then stop.
                        if !offs.is_empty() {
                            f(Arc::new(RecBatch::Bam {
                                buf,
                                offs,
                                pool: Arc::clone(&pool),
                            }))?;
                        }
                        return Ok(stop);
                    }
                    if offs.is_empty() {
                        if eof {
                            if carry.is_empty() {
                                return Ok(None);
                            }
                            return Ok(Some(format!(
                                "Error reading {}: the file ends inside a record.",
                                self.path.display()
                            )));
                        }
                        // One record longer than the chunk: read until it is whole.
                        want = carry.len().max(want) * 2;
                        continue;
                    }
                    want = BAM_CHUNK;
                    f(Arc::new(RecBatch::Bam {
                        buf,
                        offs,
                        pool: Arc::clone(&pool),
                    }))?;
                    if eof && carry.is_empty() {
                        return Ok(None);
                    }
                }
            }
            Format::Cram => {
                let repo = reference.cloned().unwrap_or_default();
                self.cram_parallel(threads.max(1), &repo, &mut |b| {
                    f(Arc::new(RecBatch::Cram(b)))
                })
            }
        }
    }
}

/// Returned BAM batch buffers (bytes, record offsets), reused by the reader.
type BufferPool = Arc<Mutex<Vec<(Vec<u8>, Vec<usize>)>>>;

/// Bytes of decompressed BAM per batch.
const BAM_CHUNK: usize = 2 << 20;

/// Records in file order, shared between threads. BAM record buffers go back to a pool when the
/// last thread drops the batch.
pub enum RecBatch {
    /// Raw BAM records (each with its 4-byte length) and their start offsets.
    Bam {
        buf: Vec<u8>,
        offs: Vec<usize>,
        pool: BufferPool,
    },
    Cram(Batch),
}

impl Drop for RecBatch {
    fn drop(&mut self) {
        if let RecBatch::Bam { buf, offs, pool } = self {
            if let Ok(mut p) = pool.lock() {
                p.push((std::mem::take(buf), std::mem::take(offs)));
            }
        }
    }
}

impl RecBatch {
    pub fn len(&self) -> usize {
        match self {
            RecBatch::Bam { offs, .. } => offs.len(),
            RecBatch::Cram(b) => b.reads.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Records of this batch that could not be read (CRAM slices).
    pub fn skips(&self) -> &[Skip] {
        match self {
            RecBatch::Bam { .. } => &[],
            RecBatch::Cram(b) => &b.skips,
        }
    }

    /// Reference ID and 0-based position of record `i` (-1 when unmapped).
    pub fn position(&self, i: usize) -> (i32, i64) {
        match self {
            RecBatch::Bam { buf, offs, .. } => {
                let r = &buf[offs[i] + 4..];
                (i32_at(r, 0), i32_at(r, 4) as i64)
            }
            RecBatch::Cram(b) => (b.reads[i].tid, b.reads[i].pos),
        }
    }

    /// As [`RecBatch::for_each`], but decodes only the records for which `select(index, flag,
    /// name)` is true. A damaged BAM record goes to `bad` instead.
    pub fn for_each_selected(
        &self,
        s: &mut Scratch,
        select: impl Fn(usize, u16, &[u8]) -> bool,
        mut f: impl FnMut(&Read) -> Result<(), String>,
        mut bad: impl FnMut(Skip),
    ) -> Result<(), String> {
        match self {
            RecBatch::Bam { buf, offs, .. } => {
                for (i, &o) in offs.iter().enumerate() {
                    let rec = record_bytes(buf, o);
                    if !select(i, u16_at(rec, 14), raw_name(rec).unwrap_or(b"")) {
                        continue;
                    }
                    match s.raw_view(rec) {
                        Ok(r) => f(&r)?,
                        Err(e) => {
                            let (tid, pos) = (i32_at(rec, 0), i32_at(rec, 4) as i64);
                            let span = if tid >= 0 && pos >= 0 {
                                Span::At(tid, pos, pos)
                            } else {
                                Span::Unplaced
                            };
                            bad(Skip::new(span, &e));
                        }
                    }
                }
            }
            RecBatch::Cram(b) => {
                for (i, r) in b.reads.iter().enumerate() {
                    if select(i, r.flag, &b.names[r.name.0..r.name.1]) {
                        f(&b.view(r))?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Calls `f` with the index in the batch and each record, in order.
    pub fn for_each(
        &self,
        s: &mut Scratch,
        mut f: impl FnMut(usize, &Read) -> Result<(), String>,
    ) -> Result<(), String> {
        match self {
            RecBatch::Bam { buf, offs, .. } => {
                for (i, &o) in offs.iter().enumerate() {
                    f(i, &s.raw_view(record_bytes(buf, o))?)?;
                }
            }
            RecBatch::Cram(b) => {
                for (i, r) in b.reads.iter().enumerate() {
                    f(i, &b.view(r))?;
                }
            }
        }
        Ok(())
    }
}

impl Alignment {
    /// CRAM with containers decoded on `threads` workers; records still reach `f` in file order.
    fn cram_parallel(
        &self,
        threads: usize,
        repo: &fasta::Repository,
        f: &mut impl FnMut(Batch) -> Result<(), String>,
    ) -> Result<Option<String>, String> {
        use std::collections::BTreeMap;
        use std::sync::mpsc::sync_channel;

        let ctx = |e: io::Error| format!("Error reading {}: {e}", self.path.display());
        let mut reader = cram::io::reader::Builder::default()
            .build_from_path(&self.path)
            .map_err(ctx)?;
        reader.read_header().map_err(ctx)?;
        let (work_tx, work_rx) = sync_channel::<(usize, cram::io::reader::Container)>(threads * 2);
        let work_rx = Arc::new(Mutex::new(work_rx));
        let (res_tx, res_rx) = sync_channel::<(usize, Batch)>(threads * 2);
        let header = &self.header;
        quiet_decoder_panics();
        std::thread::scope(move |sc| -> Result<Option<String>, String> {
            let producer = sc.spawn(move || -> io::Result<usize> {
                let mut n = 0;
                loop {
                    let mut c = cram::io::reader::Container::default();
                    if reader.read_container(&mut c)? == 0 {
                        return Ok(n);
                    }
                    if work_tx.send((n, c)).is_err() {
                        return Ok(n);
                    }
                    n += 1;
                }
            });
            for _ in 0..threads {
                let (rx, tx) = (Arc::clone(&work_rx), res_tx.clone());
                let repo = repo.clone();
                sc.spawn(move || loop {
                    let job = rx.lock().unwrap().recv();
                    let Ok((i, c)) = job else { break };
                    if tx.send((i, decode_container(&c, header, &repo))).is_err() {
                        break;
                    }
                });
            }
            // Only the decoders hold the queue now: if they stop early, the producer's send
            // fails instead of blocking the scope forever.
            drop(work_rx);
            drop(res_tx);
            let res_rx = res_rx;
            let mut pending: BTreeMap<usize, Batch> = BTreeMap::new();
            let mut next = 0usize;
            for (i, b) in res_rx.iter() {
                pending.insert(i, b);
                while let Some(b) = pending.remove(&next) {
                    f(b)?;
                    next += 1;
                }
            }
            let n = match producer.join() {
                Ok(Ok(n)) => n,
                Ok(Err(e)) => return Ok(Some(ctx(e))),
                Err(_) => return Ok(Some("The CRAM reader thread failed.".into())),
            };
            if next != n || !pending.is_empty() {
                return Ok(Some(format!(
                    "Error reading {}: {} of {n} containers decoded.",
                    self.path.display(),
                    next
                )));
            }
            Ok(None)
        })
    }
}

/// Decoded records of one container, packed into flat buffers.
#[derive(Default)]
pub struct Batch {
    reads: Vec<Packed>,
    names: Vec<u8>,
    cigars: Vec<(u8, u32)>,
    quals: Vec<u8>,
    skips: Vec<Skip>,
}

/// Where records that could not be read lie on the genome.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Span {
    /// Reference ID, 0-based start, end (exclusive) of where the skipped records start; their
    /// alignments can reach further (see `depth::count_file`).
    At(i32, i64, i64),
    /// Not placed on the genome: the records add no depth.
    Unplaced,
    /// Somewhere between the records before and after them in the file.
    Unknown,
}

/// Records that could not be read and were left out.
#[derive(Clone, Debug)]
pub struct Skip {
    pub span: Span,
    pub reason: String,
}

impl Skip {
    fn new(span: Span, why: &str) -> Skip {
        let reason = if why.contains("reference sequence checksum mismatch") {
            "the reference FASTA does not match the reference this CRAM was made with \
             (sequence checksum differs)"
                .to_string()
        } else if why.contains("invalid slice reference sequence name")
            || why.contains("invalid reference sequence name")
        {
            "the reference FASTA lacks sequences this CRAM needs (such as HLA or decoy contigs)"
                .to_string()
        } else {
            why.to_string()
        };
        Skip { span, reason }
    }
}

thread_local! {
    /// Set while a CRAM slice is decoded: a panic there is caught and reported as a skip.
    static QUIET: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Silences the panic message of a decoder panic that [`decode_container`] catches; other
/// panics print as before.
fn quiet_decoder_panics() {
    static ONCE: std::sync::Once = std::sync::Once::new();
    ONCE.call_once(|| {
        let prev = std::panic::take_hook();
        std::panic::set_hook(Box::new(move |info| {
            if !QUIET.with(|q| q.get()) {
                prev(info)
            }
        }));
    });
}

struct Packed {
    tid: i32,
    pos: i64,
    flag: u16,
    mapq: u8,
    mtid: i32,
    mpos: i64,
    name: (usize, usize),
    cigar: (usize, usize),
    qual: (usize, usize),
    l_qseq: usize,
}

impl Batch {
    fn view<'a>(&'a self, r: &Packed) -> Read<'a> {
        Read {
            tid: r.tid,
            pos: r.pos,
            flag: r.flag,
            mapq: r.mapq,
            mtid: r.mtid,
            mpos: r.mpos,
            name: &self.names[r.name.0..r.name.1],
            cigar: &self.cigars[r.cigar.0..r.cigar.1],
            qual: &self.quals[r.qual.0..r.qual.1],
            l_qseq: r.l_qseq,
        }
    }
}

/// Decodes one container. A slice that fails (for example, a reference that does not match the
/// one the CRAM was made with) is left out and listed in `skips`; the other slices are kept.
fn decode_container(
    c: &cram::io::reader::Container,
    header: &sam::Header,
    repo: &fasta::Repository,
) -> Batch {
    let mut b = Batch::default();
    // noodles keeps the container's span private: a failed slice is placed between the readable
    // records around it (see `depth::count_file`), or nowhere if the container is unmapped.
    let span = if c.header().reference_sequence_context() == Default::default() {
        Span::Unplaced
    } else {
        Span::Unknown
    };
    let ch = match c.compression_header() {
        Ok(ch) => ch,
        Err(e) => {
            b.skips.push(Skip::new(span, &e.to_string()));
            return b;
        }
    };
    for slice in c.slices() {
        let slice = match slice {
            Ok(x) => x,
            Err(e) => {
                b.skips.push(Skip::new(span, &e.to_string()));
                break;
            }
        };
        let mark = (b.reads.len(), b.names.len(), b.cigars.len(), b.quals.len());
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| -> io::Result<()> {
            QUIET.with(|q| q.set(true));
            use noodles::sam::alignment::Record as _;
            let (core, ext) = slice.decode_blocks()?;
            let records = slice.records(repo.clone(), header, &ch, &core, &ext)?;
            for rec in &records {
                let n0 = b.names.len();
                b.names
                    .extend_from_slice(rec.name().map_or(b"*".as_slice(), |n| n.as_ref()));
                let c0 = b.cigars.len();
                for o in rec.cigar().iter() {
                    let o = o?;
                    b.cigars.push((code(o.kind()), o.len() as u32));
                }
                let l_qseq = rec.sequence().len();
                let q0 = b.quals.len();
                for q in rec.quality_scores().iter() {
                    b.quals.push(q?);
                }
                // Qualities not stored are QUAL `*`: htslib fills 0xFF.
                if b.quals.len() == q0 {
                    b.quals.resize(q0 + l_qseq, 0xFF);
                }
                let pos = |p: Option<io::Result<noodles::core::Position>>| -> io::Result<i64> {
                    Ok(p.transpose()?.map_or(-1, |p| usize::from(p) as i64 - 1))
                };
                b.reads.push(Packed {
                    tid: opt_id(rec.reference_sequence_id(header))?,
                    pos: pos(rec.alignment_start())?,
                    flag: rec.flags()?.bits(),
                    mapq: rec.mapping_quality().transpose()?.map_or(255, u8::from),
                    mtid: opt_id(rec.mate_reference_sequence_id(header))?,
                    mpos: pos(rec.mate_alignment_start())?,
                    name: (n0, b.names.len()),
                    cigar: (c0, b.cigars.len()),
                    qual: (q0, b.quals.len()),
                    l_qseq,
                });
            }
            Ok(())
        }));
        QUIET.with(|q| q.set(false));
        let why = match r {
            Ok(Ok(())) => continue,
            Ok(Err(e)) => e.to_string(),
            Err(p) => p
                .downcast_ref::<&str>()
                .map(|s| s.to_string())
                .or_else(|| p.downcast_ref::<String>().cloned())
                .unwrap_or_else(|| "the decoder failed".into()),
        };
        b.reads.truncate(mark.0);
        b.names.truncate(mark.1);
        b.cigars.truncate(mark.2);
        b.quals.truncate(mark.3);
        b.skips.push(Skip::new(span, &why));
    }
    b
}

/// Bytes of the record at `o` (after its 4-byte length).
fn record_bytes(buf: &[u8], o: usize) -> &[u8] {
    let size = u32::from_le_bytes(buf[o..o + 4].try_into().unwrap()) as usize;
    &buf[o + 4..o + 4 + size]
}

fn i32_at(b: &[u8], at: usize) -> i32 {
    i32::from_le_bytes(b[at..at + 4].try_into().unwrap())
}

fn u16_at(b: &[u8], at: usize) -> u16 {
    u16::from_le_bytes(b[at..at + 2].try_into().unwrap())
}

/// Read name up to its first NUL, as htslib's `bam_get_qname` gives it to samtools.
fn raw_name(r: &[u8]) -> Result<&[u8], String> {
    let l = r[8] as usize;
    if l == 0 || 32 + l > r.len() {
        return Err("A BAM record is damaged (bad read name length).".into());
    }
    let name = &r[32..32 + l];
    Ok(&name[..name.iter().position(|&c| c == 0).unwrap_or(l)])
}

/// The `CG` tag (the real CIGAR of reads with more than 65,535 operations), with the checks of
/// htslib's `bam_tag2cigar`: the first `CG` key only, type `B:I` or `B:i`, and at least as many
/// operations as the stored CIGAR.
fn cg_tag(mut t: &[u8], n_cigar: usize) -> Result<Option<impl Iterator<Item = u32> + '_>, String> {
    let bad = || "A BAM record has a damaged tag.".to_string();
    let size = |c: u8| match c {
        b'A' | b'c' | b'C' => Some(1),
        b's' | b'S' => Some(2),
        b'i' | b'I' | b'f' => Some(4),
        b'd' => Some(8),
        _ => None,
    };
    while t.len() >= 3 {
        let (key, ty) = (&t[..2], t[2]);
        t = &t[3..];
        let len = match ty {
            b'Z' | b'H' => t.iter().position(|&c| c == 0).ok_or_else(bad)? + 1,
            b'B' => {
                if t.len() < 5 {
                    return Err(bad());
                }
                let n = u32::from_le_bytes(t[1..5].try_into().unwrap()) as usize;
                let len = 5 + n * size(t[0]).ok_or_else(bad)?;
                if key == b"CG" {
                    if !matches!(t[0], b'I' | b'i') || n < n_cigar || n >= 1 << 29 || t.len() < len
                    {
                        return Ok(None);
                    }
                    let v = &t[5..len];
                    return Ok(Some(
                        v.as_chunks::<4>().0.iter().map(|c| u32::from_le_bytes(*c)),
                    ));
                }
                len
            }
            _ if key == b"CG" => return Ok(None),
            c => size(c).ok_or_else(bad)?,
        };
        if len > t.len() {
            return Err(bad());
        }
        t = &t[len..];
    }
    Ok(None)
}

fn code(k: Kind) -> u8 {
    match k {
        Kind::Match => op::M,
        Kind::Insertion => op::I,
        Kind::Deletion => op::D,
        Kind::Skip => op::N,
        Kind::SoftClip => op::S,
        Kind::HardClip => op::H,
        Kind::Pad => op::P,
        Kind::SequenceMatch => op::EQ,
        Kind::SequenceMismatch => op::X,
    }
}

fn opt_id(v: Option<io::Result<usize>>) -> io::Result<i32> {
    Ok(match v.transpose()? {
        Some(i) => i as i32,
        None => -1,
    })
}

/// Reused buffers for one record.
#[derive(Default)]
pub struct Scratch {
    cigar: Vec<(u8, u32)>,
}

impl Scratch {
    /// A record from its BAM bytes (after the length), as htslib reads it: a CIGAR stored in
    /// the `CG` tag (more than 65,535 operations) replaces the placeholder `<l_seq>S<n>N`.
    fn raw_view<'a>(&'a mut self, r: &'a [u8]) -> Result<Read<'a>, String> {
        let bad = || "A BAM record is damaged (its fields run past its end).".to_string();
        let l_name = r[8] as usize;
        let n_cigar = u16_at(r, 12) as usize;
        let l_seq = i32_at(r, 16);
        if l_seq < 0 {
            return Err(bad());
        }
        let l_seq = l_seq as usize;
        let c0 = 32 + l_name;
        let q0 = c0 + 4 * n_cigar + l_seq.div_ceil(2);
        let tags = q0 + l_seq;
        if tags > r.len() || l_name == 0 {
            return Err(bad());
        }
        self.cigar.clear();
        for k in 0..n_cigar {
            let v = u32::from_le_bytes(r[c0 + 4 * k..c0 + 4 * k + 4].try_into().unwrap());
            let o = (v & 0xf) as u8;
            if o > op::X {
                return Err(format!("Unsupported CIGAR operation code {o}."));
            }
            self.cigar.push((o, v >> 4));
        }
        let (tid, pos) = (i32_at(r, 0), i32_at(r, 4) as i64);
        let flag = u16_at(r, 14);
        // htslib bam_tag2cigar.
        if n_cigar > 0 && tid >= 0 && pos >= 0 && self.cigar[0] == (op::S, l_seq as u32) {
            if let Some(cg) = cg_tag(&r[tags..], n_cigar)? {
                self.cigar.clear();
                for v in cg {
                    let o = (v & 0xf) as u8;
                    if o > op::X {
                        return Err(format!("Unsupported CIGAR operation code {o}."));
                    }
                    self.cigar.push((o, v >> 4));
                }
            }
        }
        // htslib bam_read1: a mapped read with a sequence must match its CIGAR length.
        if n_cigar > 0 && l_seq > 0 && flag & 0x4 == 0 {
            let qlen: u64 = self
                .cigar
                .iter()
                .filter(|c| matches!(c.0, op::M | op::I | op::S | op::EQ | op::X))
                .map(|c| c.1 as u64)
                .sum();
            if qlen != l_seq as u64 {
                return Err("A BAM record has CIGAR and sequence lengths that differ.".into());
            }
        }
        Ok(Read {
            tid,
            pos,
            flag,
            mapq: r[9],
            mtid: i32_at(r, 20),
            mpos: i32_at(r, 24) as i64,
            name: raw_name(r)?,
            cigar: &self.cigar,
            qual: &r[q0..tags],
            l_qseq: l_seq,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// BAM record bytes (after the length) with the given fields and tags.
    fn record(
        pos: i32,
        flag: u16,
        name: &[u8],
        cigar: &[u32],
        l_seq: usize,
        tags: &[u8],
    ) -> Vec<u8> {
        let mut r = Vec::new();
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(&pos.to_le_bytes());
        r.push(name.len() as u8 + 1);
        r.push(255);
        r.extend_from_slice(&0u16.to_le_bytes());
        r.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        r.extend_from_slice(&flag.to_le_bytes());
        r.extend_from_slice(&(l_seq as i32).to_le_bytes());
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(&(pos + 50).to_le_bytes());
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(name);
        r.push(0);
        for c in cigar {
            r.extend_from_slice(&c.to_le_bytes());
        }
        r.extend(std::iter::repeat_n(0x11, l_seq.div_ceil(2)));
        r.extend((0..l_seq).map(|i| i as u8));
        r.extend_from_slice(tags);
        r
    }

    #[test]
    fn raw_record_fields() {
        // 3M1I2M with an NM:i tag.
        let r = record(
            99,
            0x63,
            b"read1",
            &[3 << 4, 1 << 4 | 1, 2 << 4],
            6,
            b"NMi\x01\0\0\0",
        );
        let mut s = Scratch::default();
        let v = s.raw_view(&r).unwrap();
        assert_eq!(
            (v.tid, v.pos, v.flag, v.mapq, v.mtid, v.mpos),
            (0, 99, 0x63, 255, 0, 149)
        );
        assert_eq!(v.name, b"read1");
        assert_eq!(v.cigar, &[(op::M, 3), (op::I, 1), (op::M, 2)]);
        assert_eq!(v.qual, &[0, 1, 2, 3, 4, 5]);
        assert_eq!(v.l_qseq, 6);
        assert_eq!(raw_name(&r).unwrap(), b"read1");
    }

    #[test]
    fn long_cigar_from_cg_tag() {
        // Placeholder 4S10N; the CG tag holds 2M2D2M; a Z tag comes first.
        let mut tags = b"RGZab\0CGBI".to_vec();
        tags.extend_from_slice(&3u32.to_le_bytes());
        for v in [2u32 << 4, 2 << 4 | 2, 2 << 4] {
            tags.extend_from_slice(&v.to_le_bytes());
        }
        let r = record(10, 0, b"r", &[4 << 4 | 4, 10 << 4 | 3], 4, &tags);
        let mut s = Scratch::default();
        let v = s.raw_view(&r).unwrap();
        assert_eq!(v.cigar, &[(op::M, 2), (op::D, 2), (op::M, 2)]);
        // Without the tag the CIGAR stays as stored.
        let r = record(10, 0, b"r", &[4 << 4 | 4, 10 << 4 | 3], 4, b"");
        assert_eq!(s.raw_view(&r).unwrap().cigar, &[(op::S, 4), (op::N, 10)]);
        // A record cut short is an error, not a panic.
        let r = record(10, 0, b"r", &[4 << 4], 4, b"");
        assert!(s.raw_view(&r[..r.len() - 3]).is_err());
        // SEQ `*` (l_seq 0): htslib writes 0S<n>N and still substitutes.
        let r = record(10, 0x100, b"r", &[4, 10 << 4 | 3], 0, &tags);
        assert_eq!(
            s.raw_view(&r).unwrap().cigar,
            &[(op::M, 2), (op::D, 2), (op::M, 2)]
        );
        // CIGAR and sequence lengths differ: htslib rejects the record.
        let r = record(10, 0, b"r", &[5 << 4], 4, b"");
        assert!(s.raw_view(&r).is_err());
    }

    #[test]
    fn name_stops_at_first_nul() {
        let r = record(10, 0, b"ab\0c", &[4 << 4], 4, b"");
        assert_eq!(raw_name(&r).unwrap(), b"ab");
        // No trailing NUL: htslib keeps every byte.
        let mut r = record(10, 0, b"abc", &[4 << 4], 4, b"");
        r[32 + 3] = b'd';
        assert_eq!(raw_name(&r).unwrap(), b"abcd");
    }
}
