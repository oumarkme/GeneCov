// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

// On Windows the app is a GUI program: no console window opens.
#![cfg_attr(windows, windows_subsystem = "windows")]
//! GeneCov: local server (127.0.0.1 only) with a one-page UI. Exits when the page is closed.

use std::collections::HashMap;
use std::io::Cursor;
use std::panic::AssertUnwindSafe;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicI64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use genecov_core::input::Alignment;
use genecov_core::qc;
use genecov_core::regions::{resolve_contig, Choice, Mode, RegionOptions};
use genecov_core::report::{self, OutFormat};
use genecov_core::run::{self, label_from_path, parse_sample_list, Job, Sample, SampleResult};
use genecov_core::stats::PassRule;
use serde_json::{json, Value};
use tiny_http::{Header, Method, Request, Response, Server};

mod cli;
mod setup;

use setup::Settings;

const INDEX: &str = include_str!("../index.html");
const VERSION: &str = env!("CARGO_PKG_VERSION");
/// Requests that change anything must carry this header; a page from another site cannot add
/// it without a CORS preflight, which this server never answers.
const GUARD: &str = "X-GeneCov";

/// Held while a report is named and written.
static WRITING: Mutex<()> = Mutex::new(());

type Resp = Response<Cursor<Vec<u8>>>;

#[derive(Default)]
struct JobState {
    log: Vec<String>,
    /// 0 to 1 over the whole run.
    progress: f64,
    done: bool,
    error: Option<String>,
    outputs: Vec<PathBuf>,
    preview: Value,
}

struct State {
    home: PathBuf,
    jobs: Mutex<HashMap<usize, Arc<Mutex<JobState>>>>,
    cancel: Mutex<HashMap<usize, Arc<AtomicBool>>>,
    counter: AtomicUsize,
    busy: AtomicUsize,
    /// Files written by this session; only these may be opened from the page.
    outputs: Mutex<Vec<PathBuf>>,
    start: Instant,
    last_ping: AtomicI64,
    bye_at: AtomicI64,
    seen: AtomicBool,
}

impl State {
    fn now_ms(&self) -> i64 {
        self.start.elapsed().as_millis() as i64
    }

    fn cache_dir(&self) -> PathBuf {
        self.home.join("cache")
    }
}

/// Folder for settings and the GTF cache: `%LOCALAPPDATA%\GeneCov`,
/// `~/Library/Application Support/GeneCov`, or `$XDG_DATA_HOME/GeneCov`; `GENECOV_HOME`
/// overrides.
fn data_home() -> PathBuf {
    if let Ok(p) = std::env::var("GENECOV_HOME") {
        return PathBuf::from(p);
    }
    let var = |v: &str| std::env::var(v).map(PathBuf::from).ok();
    if cfg!(windows) {
        var("LOCALAPPDATA")
            .or_else(|| var("USERPROFILE"))
            .unwrap_or_else(|| PathBuf::from("."))
            .join("GeneCov")
    } else if cfg!(target_os = "macos") {
        var("HOME")
            .unwrap_or_else(|| PathBuf::from("."))
            .join("Library/Application Support/GeneCov")
    } else {
        var("XDG_DATA_HOME")
            .or_else(|| var("HOME").map(|h| h.join(".local/share")))
            .unwrap_or_else(|| PathBuf::from("."))
            .join("GeneCov")
    }
}

/// Default output folder: Downloads, else Documents, else the home folder.
fn default_out_dir() -> PathBuf {
    let home = std::env::var("USERPROFILE")
        .or_else(|_| std::env::var("HOME"))
        .map(PathBuf::from)
        .unwrap_or_else(|_| PathBuf::from("."));
    ["Downloads", "Documents"]
        .iter()
        .map(|d| home.join(d))
        .find(|d| d.is_dir())
        .unwrap_or(home)
}

fn json_resp(code: u16, v: Value) -> Resp {
    Response::from_string(v.to_string())
        .with_status_code(code)
        .with_header(Header::from_bytes("Content-Type", "application/json").unwrap())
}

fn err(code: u16, m: &str) -> Resp {
    json_resp(code, json!({ "error": m }))
}

fn s(v: &Value, k: &str) -> String {
    v.get(k)
        .and_then(Value::as_str)
        .unwrap_or("")
        .trim()
        .to_string()
}

fn b(v: &Value, k: &str) -> bool {
    v.get(k).and_then(Value::as_bool).unwrap_or(false)
}

/// A typed path with surrounding quotes (Windows "Copy as path") removed; empty is `None`.
fn path(v: &Value, k: &str) -> Option<PathBuf> {
    let t = s(v, k);
    let t = t.trim_matches('"').trim();
    (!t.is_empty()).then(|| PathBuf::from(t))
}

/// Samples from the files box: one path per line, or `label<TAB>path`.
fn samples(v: &Value) -> Result<Vec<Sample>, String> {
    let text = s(v, "files");
    let cleaned: String = text
        .lines()
        .map(|l| l.trim().trim_matches('"'))
        .collect::<Vec<_>>()
        .join("\n");
    parse_sample_list(&cleaned, None)
}

fn int<T: std::str::FromStr>(v: &Value, k: &str, what: &str, default: T) -> Result<T, String> {
    let t = s(v, k);
    if t.is_empty() {
        return Ok(default);
    }
    t.parse()
        .map_err(|_| format!("{what} must be a whole number; got '{t}'."))
}

fn region_options(v: &Value) -> Result<RegionOptions, String> {
    let mut r = setup::default_region();
    if let Some(m) = Mode::parse(&s(v, "mode")) {
        r.mode = m;
    }
    if let Some(c) = Choice::parse(&s(v, "transcripts")) {
        r.choice = c;
    }
    r.pad = int(v, "pad", "Padding", 10i64)?;
    if r.pad < 0 {
        return Err("Padding cannot be negative.".into());
    }
    Ok(r)
}

fn settings(v: &Value) -> Result<Settings, String> {
    let mut depth = setup::default_depth();
    depth.min_mapq = int(v, "min_mapq", "Minimum MAPQ", 20)?;
    depth.min_bq = int(v, "min_bq", "Minimum base quality", 20)?;
    depth.remove_overlaps = b(v, "overlap");
    depth.count_deletions = b(v, "deletions");
    setup::set_exclusions(&mut depth, b(v, "exclude_dup"), b(v, "exclude_supp"));
    let pct: f64 = {
        let t = s(v, "pass_pct");
        if t.is_empty() {
            95.0
        } else {
            t.parse()
                .ok()
                .filter(|p| (0.0..=100.0).contains(p))
                .ok_or("The pass percent must be a number from 0 to 100.")?
        }
    };
    let gtf = if s(v, "annotation") == "gtf" {
        Some(path(v, "gtf").ok_or("Choose the GTF or GFF3 file, or use the built-in annotation.")?)
    } else {
        None
    };
    Ok(Settings {
        samples: samples(v)?,
        reference: path(v, "reference"),
        genes: v.get("genes").and_then(Value::as_str).unwrap_or("").into(),
        gtf,
        bed: if b(v, "use_bed") {
            path(v, "bed")
        } else {
            None
        },
        region: region_options(v)?,
        depth,
        thresholds: setup::parse_thresholds(&s(v, "thresholds"))?,
        pass: PassRule {
            depth: int(v, "pass_depth", "Pass depth", 20)?,
            pct,
        },
        matrices: b(v, "matrices"),
        per_sample: b(v, "per_sample"),
        capture: if b(v, "use_capture") {
            Some(path(v, "capture").ok_or("Choose the capture BED file, or untick it.")?)
        } else {
            None
        },
        any_mapq: b(v, "any_mapq"),
        threads: int(v, "threads", "Threads", run::default_threads())?.max(1),
    })
}

/// Quick checks while the user types: files, reference, genes, BED.
fn check(st: &State, v: &Value) -> Value {
    let mut files = Vec::new();
    let reference = path(v, "reference");
    let ref_contigs: Option<Result<Vec<(String, u64)>, String>> = reference.as_ref().map(|p| {
        let mut fai = p.as_os_str().to_owned();
        fai.push(".fai");
        let text = std::fs::read_to_string(PathBuf::from(&fai));
        match text {
            Ok(t) => Ok(t
                .lines()
                .filter_map(|l| {
                    let mut f = l.split('\t');
                    Some((f.next()?.to_string(), f.next()?.parse().ok()?))
                })
                .collect()),
            Err(_) if p.is_file() => Err("no .fai index next to it: it is indexed in memory at the start of the run (slower)".into()),
            Err(_) => Err("file not found".into()),
        }
    });
    let mut any_cram = false;
    match samples(v) {
        Err(e) => files.push(json!({ "error": e })),
        Ok(list) => {
            for smp in list.iter().take(200) {
                let mut e = json!({ "label": smp.label, "path": smp.path.display().to_string() });
                match Alignment::open(&smp.path) {
                    Err(x) => e["error"] = json!(x),
                    Ok(a) => {
                        let cram = a.format == genecov_core::input::Format::Cram;
                        any_cram |= cram;
                        e["format"] = json!(if cram { "CRAM" } else { "BAM" });
                        let contigs = a.contigs();
                        e["contigs"] = json!(contigs.len());
                        let h = qc::header_info(&a.header_text());
                        let mut notes = Vec::new();
                        if !h.sort_order.is_empty() && h.sort_order != "coordinate" {
                            notes.push(format!("sorted by {}, not by coordinate", h.sort_order));
                        }
                        if let Some((q, _)) = qc::header_mapq_filter(&h) {
                            notes
                                .push(format!("header shows a MAPQ >= {q} filter already applied"));
                        }
                        if let Some(Ok(rc)) = &ref_contigs {
                            let differ = contigs.iter().any(|(n, l)| {
                                rc.iter().find(|(m, _)| m == n).is_some_and(|(_, k)| k != l)
                            });
                            let none = !contigs.iter().any(|(n, _)| rc.iter().any(|(m, _)| m == n));
                            if differ || none {
                                e["error"] = json!("the reference does not match this file (contig names or lengths differ)");
                            }
                        }
                        e["notes"] = json!(notes);
                        e["chr"] = json!(resolve_contig("1", &contigs).map(|c| c.0.clone()));
                    }
                }
                files.push(e);
            }
            if list.len() > 200 {
                files.push(
                    json!({ "note": format!("{} more files not checked here", list.len() - 200) }),
                );
            }
        }
    }
    let reference_json = match (&ref_contigs, any_cram) {
        (None, true) => {
            json!({ "error": "CRAM files need the reference genome they were made with." })
        }
        (None, false) => Value::Null,
        (Some(Ok(c)), _) => json!({ "ok": true, "contigs": c.len() }),
        (Some(Err(e)), _) if e.starts_with("no .fai") => json!({ "note": e }),
        (Some(Err(e)), _) => json!({ "error": e }),
    };
    let gtf = (s(v, "annotation") == "gtf")
        .then(|| path(v, "gtf"))
        .flatten();
    let genes = if s(v, "genes").is_empty() {
        Value::Null
    } else if gtf.is_some() && !b(v, "load_gtf") {
        json!({ "note": "The gene list is checked when the GTF is loaded (press Check genes)." })
    } else {
        match setup::annotation(gtf.as_deref(), Some(&st.cache_dir()))
            .and_then(|a| setup::check_genes(&a, &s(v, "genes")))
        {
            Ok(x) => x,
            Err(e) => json!({ "error": e }),
        }
    };
    let bed = if b(v, "use_bed") {
        match path(v, "bed").map(|p| setup::read_bed(&p)) {
            None => Value::Null,
            Some(Ok(r)) => json!({
                "regions": r.len(),
                "bases": r.iter().map(|x| x.end - x.start).sum::<i64>(),
            }),
            Some(Err(e)) => json!({ "error": e }),
        }
    } else {
        Value::Null
    };
    let capture = if b(v, "use_capture") {
        match path(v, "capture").map(|p| setup::read_bed(&p)) {
            None => Value::Null,
            Some(Ok(r)) => json!({
                "regions": r.len(),
                "bases": r.iter().map(|x| x.end - x.start).sum::<i64>(),
            }),
            Some(Err(e)) => json!({ "error": e }),
        }
    } else {
        Value::Null
    };
    json!({ "files": files, "reference": reference_json, "genes": genes, "bed": bed, "capture": capture })
}

/// Main numbers of the run for the page.
fn preview(job: &Job, results: &[SampleResult]) -> Value {
    let samples: Vec<Value> = results
        .iter()
        .map(|r| {
            let o = r.overall.as_ref();
            let passing = r.genes.iter().flatten().filter(|g| g.pass).count();
            json!({
                "label": r.label,
                "error": r.error,
                "mean": o.map(|x| x.mean),
                "pct_pass": o.map(|x| x.pct_pass),
                "genes_pass": passing,
                "genes": r.genes.iter().flatten().count(),
                "warnings": r.qc.warnings,
                "seconds": r.seconds,
            })
        })
        .collect();
    // Genes failing in at least one sample, worst first by the lowest % at the pass depth.
    let mut failing: Vec<(f64, Value)> = Vec::new();
    for (gi, g) in job.genes.iter().enumerate() {
        let v: Vec<f64> = results
            .iter()
            .filter_map(|r| r.genes.get(gi).and_then(|x| x.as_ref()))
            .map(|x| x.pct_pass)
            .collect();
        let fails = results
            .iter()
            .filter_map(|r| r.genes.get(gi).and_then(|x| x.as_ref()))
            .filter(|x| !x.pass)
            .count();
        if fails > 0 {
            let low = v.iter().cloned().fold(f64::INFINITY, f64::min);
            let mean = v.iter().sum::<f64>() / v.len().max(1) as f64;
            failing.push((
                low,
                json!({ "gene": g.gene().symbol, "lowest": low, "mean": mean, "fails": fails, "n": v.len() }),
            ));
        }
    }
    failing.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_fail = failing.len();
    json!({
        "samples": samples,
        "failing": failing.into_iter().take(100).map(|x| x.1).collect::<Vec<_>>(),
        "n_failing": n_fail,
        "n_genes": job.genes.len(),
        "not_found": job.not_found.iter().map(|m| m.query.clone()).collect::<Vec<_>>(),
        "pass_depth": job.pass.depth,
        "pass_pct": job.pass.pct,
    })
}

fn start_run(st: &Arc<State>, v: &Value) -> Resp {
    let set = match settings(v) {
        Ok(x) => x,
        Err(e) => return err(400, &e),
    };
    let out_dir = path(v, "out_dir").unwrap_or_else(default_out_dir);
    if !out_dir.is_dir() {
        return err(
            400,
            &format!("The output folder does not exist: {}", out_dir.display()),
        );
    }
    let name = s(v, "out_name");
    if name.contains(['/', '\\', ':']) {
        return err(400, "The file name may not contain / \\ or :.");
    }
    let format = OutFormat::parse(&s(v, "format")).unwrap_or(OutFormat::Xlsx);
    // One run at a time: a second one would double the cores in use.
    if st
        .busy
        .compare_exchange(0, 1, Ordering::SeqCst, Ordering::SeqCst)
        .is_err()
    {
        return err(
            409,
            "A run is already in progress. Wait for it or press Stop.",
        );
    }
    let id = st.counter.fetch_add(1, Ordering::SeqCst);
    let js = Arc::new(Mutex::new(JobState::default()));
    let cancel = Arc::new(AtomicBool::new(false));
    st.jobs.lock().unwrap().insert(id, Arc::clone(&js));
    st.cancel.lock().unwrap().insert(id, Arc::clone(&cancel));
    let st2 = Arc::clone(st);
    std::thread::spawn(move || {
        let t0 = Instant::now();
        let log = |m: String| js.lock().unwrap().log.push(m);
        // A panic must still end the job, or the page would wait and the app never quit.
        let outcome = std::panic::catch_unwind(AssertUnwindSafe(|| {
            log("Looking up genes ...".into());
            let job = setup::build_job(&set, Some(&st2.cache_dir()))?;
            log(format!(
                "{} sample(s), {} gene(s), {} BED region(s){}, {} thread(s)",
                job.samples.len(),
                job.genes.len(),
                job.regions.len(),
                if job.not_found.is_empty() {
                    String::new()
                } else {
                    format!(", {} name(s) not found", job.not_found.len())
                },
                job.threads
            ));
            let n = job.samples.len() as f64;
            let results = run::run(
                &job,
                &log,
                &|i, f| js.lock().unwrap().progress = (i as f64 + f) / n,
                &cancel,
            )?;
            if results.iter().all(|r| r.error.is_some()) {
                return Err(results
                    .iter()
                    .filter_map(|r| r.error.clone())
                    .next()
                    .unwrap_or_else(|| "No sample could be read.".into()));
            }
            log("Writing the report ...".into());
            let stem = if name.is_empty() {
                format!(
                    "genecov-{}",
                    report::now_utc()
                        .get(..10)
                        .unwrap_or("run")
                        .replace('-', "")
                )
            } else {
                name.trim_end_matches(".xlsx").to_string()
            };
            let tables = report::tables(&job, &results, VERSION);
            let _w = WRITING.lock().unwrap_or_else(|e| e.into_inner());
            let files = report::write(&out_dir, &stem, format, &tables)?;
            Ok((files, preview(&job, &results)))
        }))
        .unwrap_or_else(|_| Err("Internal error while reading the files.".into()));
        {
            let mut j = js.lock().unwrap();
            match outcome {
                Ok((files, pv)) => {
                    for f in &files {
                        j.log.push(format!("Saved {}", f.display()));
                        st2.outputs.lock().unwrap().push(f.clone());
                    }
                    j.log
                        .push(format!("Done in {:.0} s", t0.elapsed().as_secs_f64()));
                    j.outputs = files;
                    j.preview = pv;
                    j.progress = 1.0;
                }
                Err(e) => j.error = Some(e),
            }
            j.done = true;
        }
        st2.busy.fetch_sub(1, Ordering::SeqCst);
    });
    json_resp(200, json!({ "id": id }))
}

/// Saves the user's defaults as one file in the settings folder. Only plain JSON values are
/// accepted; nothing in it is ever run.
fn save_defaults(st: &State, v: &Value) -> Resp {
    if !v.is_object() {
        return err(400, "The defaults must be an object.");
    }
    let text = serde_json::to_string_pretty(v).unwrap_or_default();
    let p = st.home.join("defaults.json");
    let tmp = st.home.join("defaults.json.part");
    let saved = std::fs::create_dir_all(&st.home)
        .and_then(|_| std::fs::write(&tmp, text))
        .and_then(|_| std::fs::rename(&tmp, &p));
    match saved {
        Ok(()) => json_resp(200, json!({ "ok": true })),
        Err(e) => err(
            500,
            &format!("Cannot save the defaults to {}: {e}", p.display()),
        ),
    }
}

fn status(st: &State, q: &str) -> Resp {
    let id: usize = q
        .split('&')
        .find_map(|kv| kv.strip_prefix("id="))
        .and_then(|v| v.parse().ok())
        .unwrap_or(usize::MAX);
    let Some(js) = st.jobs.lock().unwrap().get(&id).cloned() else {
        return err(404, "No such run.");
    };
    let j = js.lock().unwrap();
    json_resp(
        200,
        json!({
            "log": j.log, "done": j.done, "error": j.error, "progress": j.progress,
            "outputs": j.outputs.iter().map(|p| p.display().to_string()).collect::<Vec<_>>(),
            "preview": j.preview,
        }),
    )
}

/// Native file dialog (Windows and macOS). Elsewhere the page asks for typed paths.
#[cfg(any(windows, target_os = "macos"))]
fn pick(v: &Value) -> Resp {
    let start = PathBuf::from(s(v, "start"));
    let mut d = rfd::FileDialog::new();
    let dir = if start.is_dir() {
        Some(start.clone())
    } else {
        start.parent().map(Path::to_path_buf)
    };
    if let Some(dir) = dir.filter(|d| d.is_dir()) {
        d = d.set_directory(dir);
    }
    let one = |d: rfd::FileDialog| d.pick_file().into_iter().collect::<Vec<_>>();
    let picked: Vec<PathBuf> = match s(v, "kind").as_str() {
        "alignments" => d
            .set_title("Choose CRAM or BAM files")
            .add_filter("CRAM or BAM", &["cram", "bam"])
            .add_filter("All files", &["*"])
            .pick_files()
            .unwrap_or_default(),
        "list" => one(d
            .set_title("Choose a sample list (one file per line)")
            .add_filter("Text", &["txt", "tsv", "csv", "list"])
            .add_filter("All files", &["*"])),
        "reference" => one(d
            .set_title("Choose the reference genome (FASTA)")
            .add_filter("FASTA", &["fa", "fasta", "fna", "gz"])
            .add_filter("All files", &["*"])),
        "genes" => one(d
            .set_title("Choose a gene list")
            .add_filter("Text", &["txt", "tsv", "csv", "list"])
            .add_filter("All files", &["*"])),
        "gtf" => one(d
            .set_title("Choose a GTF or GFF3 file")
            .add_filter("GTF or GFF3", &["gtf", "gff3", "gff", "gz", "bgz"])
            .add_filter("All files", &["*"])),
        "capture" => one(d
            .set_title("Choose the capture design BED")
            .add_filter("BED", &["bed", "txt"])
            .add_filter("All files", &["*"])),
        "bed" => one(d
            .set_title("Choose a BED file")
            .add_filter("BED", &["bed", "txt"])
            .add_filter("All files", &["*"])),
        _ => d
            .set_title("Choose the output folder")
            .pick_folder()
            .into_iter()
            .collect(),
    };
    json_resp(
        200,
        json!({ "paths": picked.iter().map(|p| p.display().to_string()).collect::<Vec<_>>() }),
    )
}

#[cfg(not(any(windows, target_os = "macos")))]
fn pick(_: &Value) -> Resp {
    err(
        501,
        "File windows are not available here; type or paste the path.",
    )
}

/// Reads a sample list or gene list chosen on this computer.
fn read_list(v: &Value) -> Resp {
    let Some(p) = path(v, "path") else {
        return err(400, "No file given.");
    };
    let text = match std::fs::read_to_string(&p) {
        Ok(t) => t,
        Err(e) => return err(400, &format!("Cannot read {}: {e}", p.display())),
    };
    if s(v, "kind") == "genes" {
        return json_resp(200, json!({ "text": text }));
    }
    match parse_sample_list(&text, p.parent()) {
        Ok(list) => json_resp(
            200,
            json!({ "lines": list.iter().map(|x| {
                if label_from_path(&x.path) == x.label {
                    x.path.display().to_string()
                } else {
                    format!("{}\t{}", x.label, x.path.display())
                }
            }).collect::<Vec<_>>() }),
        ),
        Err(e) => err(400, &e),
    }
}

/// `127.0.0.1` or `localhost`, with or without a port, and nothing longer.
fn is_local_host(host: &str) -> bool {
    let name = match host.rsplit_once(':') {
        Some((name, port)) if port.parse::<u16>().is_ok() => name,
        _ => host,
    };
    name == "127.0.0.1" || name.eq_ignore_ascii_case("localhost")
}

fn handle(st: &Arc<State>, mut req: Request) {
    let full = req.url().to_string();
    let (url, query) = full.split_once('?').unwrap_or((full.as_str(), ""));
    let method = req.method().clone();
    let guarded = req
        .headers()
        .iter()
        .any(|h| h.field.as_str().as_str().eq_ignore_ascii_case(GUARD));
    let mut body = String::new();
    if method == Method::Post {
        use std::io::Read as _;
        // Gene lists of a whole exome are a few hundred kB.
        let _ = req.as_reader().take(16 << 20).read_to_string(&mut body);
    }
    let v: Value = serde_json::from_str(&body).unwrap_or(Value::Null);
    // Only this computer's own address: stops another site that points its name at 127.0.0.1.
    let local = req
        .headers()
        .iter()
        .any(|h| h.field.equiv("Host") && is_local_host(h.value.as_str()));
    if !local {
        let _ = req.respond(err(403, "Forbidden."));
        return;
    }
    // Ping and bye change nothing and come from sendBeacon, which cannot add headers.
    let open_post = url == "/api/ping" || url == "/api/bye";
    if method == Method::Post && !guarded && !open_post {
        let _ = req.respond(err(403, "Forbidden."));
        return;
    }
    let resp = match (method, url) {
        (Method::Get, "/") => Response::from_string(INDEX)
            .with_header(Header::from_bytes("Content-Type", "text/html; charset=utf-8").unwrap())
            .with_header(Header::from_bytes("Cache-Control", "no-store").unwrap()),
        (Method::Get, "/api/info") => {
            let saved = std::fs::read_to_string(st.home.join("defaults.json"))
                .ok()
                .and_then(|t| serde_json::from_str::<Value>(&t).ok())
                .filter(Value::is_object);
            let ann = setup::builtin().map(|a| a.source.clone());
            json_resp(
                200,
                json!({
                    "version": VERSION,
                    "out_dir": default_out_dir().display().to_string(),
                    "dialogs": cfg!(any(windows, target_os = "macos")),
                    "defaults": saved,
                    "threads": run::default_threads(),
                    "cpus": std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1),
                    "annotation": ann.unwrap_or_else(|e| format!("error: {e}")),
                }),
            )
        }
        (Method::Get, "/api/status") => status(st, query),
        (Method::Post, "/api/ping") => {
            st.seen.store(true, Ordering::SeqCst);
            st.last_ping.store(st.now_ms(), Ordering::SeqCst);
            st.bye_at.store(0, Ordering::SeqCst);
            json_resp(200, json!({ "ok": true }))
        }
        (Method::Post, "/api/bye") => {
            st.bye_at.store(st.now_ms() + 5000, Ordering::SeqCst);
            json_resp(200, json!({ "ok": true }))
        }
        (Method::Post, "/api/defaults") => save_defaults(st, &v),
        (Method::Post, "/api/pick") => pick(&v),
        (Method::Post, "/api/read_list") => read_list(&v),
        (Method::Post, "/api/check") => json_resp(200, check(st, &v)),
        (Method::Post, "/api/gene") => {
            let gtf = (s(&v, "annotation") == "gtf")
                .then(|| path(&v, "gtf"))
                .flatten();
            let r = region_options(&v).and_then(|r| {
                let a = setup::annotation(gtf.as_deref(), Some(&st.cache_dir()))?;
                setup::describe_gene(&a, &s(&v, "query"), &r)
            });
            match r {
                Ok(x) => json_resp(200, x),
                Err(e) => err(400, &e),
            }
        }
        (Method::Post, "/api/run") => start_run(st, &v),
        (Method::Post, "/api/stop") => {
            let id = v.get("id").and_then(Value::as_u64).unwrap_or(u64::MAX) as usize;
            if let Some(c) = st.cancel.lock().unwrap().get(&id) {
                c.store(true, Ordering::SeqCst);
            }
            json_resp(200, json!({ "ok": true }))
        }
        (Method::Post, "/api/open") => {
            let p = PathBuf::from(s(&v, "path"));
            let known = st.outputs.lock().unwrap().contains(&p);
            if !known {
                err(403, "Only files made in this session can be opened.")
            } else {
                let target = if b(&v, "folder") {
                    p.parent().map(Path::to_path_buf).unwrap_or(p)
                } else {
                    p
                };
                match open::that_detached(&target) {
                    Ok(()) => json_resp(200, json!({ "ok": true })),
                    Err(e) => err(500, &format!("Cannot open {}: {e}", target.display())),
                }
            }
        }
        _ => err(404, "Not found."),
    };
    let _ = req.respond(resp);
}

/// tiny_http 0.12 can leave a new connection waiting while another stays open; a connection
/// made twice a second makes a free thread take what is waiting.
fn keep_serving(mut own: std::net::SocketAddr) {
    if own.ip().is_unspecified() {
        own.set_ip(std::net::Ipv4Addr::LOCALHOST.into());
    }
    loop {
        std::thread::sleep(Duration::from_millis(500));
        let _ = std::net::TcpStream::connect_timeout(&own, Duration::from_secs(1));
    }
}

/// Returns when the page has gone: closed (bye without a later ping), never opened within 60 s,
/// or silent for 120 s. Never while a run is going.
fn watchdog(st: &State) {
    loop {
        std::thread::sleep(Duration::from_millis(500));
        if st.busy.load(Ordering::SeqCst) > 0 {
            continue;
        }
        let now = st.now_ms();
        let bye = st.bye_at.load(Ordering::SeqCst);
        let seen = st.seen.load(Ordering::SeqCst);
        if (bye > 0 && now > bye)
            || (!seen && now > 60_000)
            || (seen && now - st.last_ping.load(Ordering::SeqCst) > 120_000)
        {
            break;
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args
        .first()
        .is_some_and(|a| a == "run" || a == "lookup" || a == "targets")
    {
        std::process::exit(cli::main(&args));
    }
    if args.iter().any(|a| a == "-h" || a == "--help") {
        println!(
            "GeneCov {VERSION}\n\nNo arguments: open the page in your browser.\n  --no-browser  do not open a browser\n  --port N      use this port\n\nCommand line, no browser:\n  GeneCov run --help\n  GeneCov lookup --help\n  GeneCov targets --help"
        );
        return;
    }
    if args.iter().any(|a| a == "--version") {
        println!("GeneCov {VERSION}");
        return;
    }
    let no_browser = args.iter().any(|a| a == "--no-browser");
    let port: u16 = args
        .iter()
        .position(|a| a == "--port")
        .and_then(|i| args.get(i + 1))
        .and_then(|p| p.parse().ok())
        .unwrap_or(0);
    let st = Arc::new(State {
        home: data_home(),
        jobs: Mutex::new(HashMap::new()),
        cancel: Mutex::new(HashMap::new()),
        counter: AtomicUsize::new(0),
        busy: AtomicUsize::new(0),
        outputs: Mutex::new(Vec::new()),
        start: Instant::now(),
        last_ping: AtomicI64::new(0),
        bye_at: AtomicI64::new(0),
        seen: AtomicBool::new(false),
    });
    // The built-in annotation loads while the browser opens.
    std::thread::spawn(|| {
        let _ = setup::builtin();
    });
    let server = Arc::new(
        Server::http(format!("127.0.0.1:{port}")).unwrap_or_else(|e| {
            eprintln!("Cannot start the local server: {e}");
            std::process::exit(1);
        }),
    );
    let addr = server.server_addr().to_ip();
    let url = addr.map(|a| format!("http://{a}/")).unwrap_or_default();
    println!("GeneCov {VERSION} is running at {url}\nClose the browser tab to quit.");
    for _ in 0..4 {
        let (srv, st) = (Arc::clone(&server), Arc::clone(&st));
        std::thread::spawn(move || {
            while let Ok(req) = srv.recv() {
                let st = Arc::clone(&st);
                std::thread::spawn(move || handle(&st, req));
            }
        });
    }
    if let Some(own) = addr {
        std::thread::spawn(move || keep_serving(own));
    }
    if !no_browser && open::that(&url).is_err() {
        println!("Open this address in a web browser: {url}");
    }
    watchdog(&st);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_local_hosts() {
        for ok in ["127.0.0.1:8793", "localhost:1", "localhost", "127.0.0.1"] {
            assert!(is_local_host(ok), "{ok}");
        }
        for bad in [
            "localhost.evil.example:80",
            "127.0.0.1.evil.example",
            "evil.example",
        ] {
            assert!(!is_local_host(bad), "{bad}");
        }
    }
}
