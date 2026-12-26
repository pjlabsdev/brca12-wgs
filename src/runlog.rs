//! Run log, schema genome.log.v1: one event stream per run, written line by line at once as
//! PREFIX.log.jsonl (for programs) and PREFIX.log.txt (for people), so that an interrupted run stays
//! readable. Header with version, commit, platform, all parameters and the inputs with size and
//! checksum; every step with start, end, time, memory and counts; every automatic decision with its
//! reason and the measured value; progress with an estimate of the time left; errors with their code.
//! The log never holds read sequences or base qualities. Taken over from kir-wgs (src/runlog.rs).

use serde_json::{Value, json};
use std::io::Write;
use std::sync::Mutex;
use std::time::Instant;

pub const SCHEMA: &str = "genome.log.v1";

struct Sink {
    json: std::fs::File,
    txt: std::fs::File,
    seq: u64,
}

static SINK: Mutex<Option<Sink>> = Mutex::new(None);
static T0: std::sync::OnceLock<Instant> = std::sync::OnceLock::new();
/// elements followed in detail (BRCA12_TRACE=chr17:43064827,BRCA2 or --trace chr17:43064827): a
/// position chrom:pos (a variant site within 10 bp), a gene or an exon name such as BRCA2_ex11
static TRACE: std::sync::OnceLock<Vec<String>> = std::sync::OnceLock::new();

pub fn secs() -> f64 {
    T0.get_or_init(Instant::now).elapsed().as_secs_f64()
}

/// open PREFIX.log.jsonl and PREFIX.log.txt (replacing older ones)
pub fn start(prefix: &str) -> std::io::Result<()> {
    secs();
    let json = std::fs::File::create(format!("{prefix}.log.jsonl"))?;
    let txt = std::fs::File::create(format!("{prefix}.log.txt"))?;
    *SINK.lock().unwrap() = Some(Sink { json, txt, seq: 0 });
    Ok(())
}

pub fn active() -> bool {
    SINK.lock().map(|s| s.is_some()).unwrap_or(false)
}

pub fn set_trace(genes: Vec<String>) {
    let _ = TRACE.set(genes);
}

pub fn traced(g: &str) -> bool {
    TRACE.get().map_or(false, |v| v.iter().any(|x| x == g))
}

/// is a traced position within 10 bp of chrom:pos?
pub fn traced_pos(chrom: &str, pos: u64) -> bool {
    TRACE.get().map_or(false, |v| {
        v.iter().any(|x| {
            x.rsplit_once(':').is_some_and(|(c, p)| c == chrom && p.replace(',', "").parse::<u64>().is_ok_and(|p| p.abs_diff(pos) <= 10))
        })
    })
}

pub fn tracing() -> bool {
    TRACE.get().is_some_and(|v| !v.is_empty())
}

/// one event: `kind` plus the fields of `v` (an object) in the JSON line, `text` in the text line
pub fn emit(kind: &str, v: Value, text: &str) {
    let Ok(mut guard) = SINK.lock() else { return };
    let Some(s) = guard.as_mut() else { return };
    s.seq += 1;
    let t = secs();
    let mut o = json!({"schema": SCHEMA, "seq": s.seq, "t": (t * 1000.0).round() / 1000.0, "kind": kind});
    if let (Some(m), Value::Object(add)) = (o.as_object_mut(), v) {
        for (k, x) in add {
            m.insert(k, x);
        }
    }
    let _ = s.json.write_all(format!("{o}\n").as_bytes());
    let _ = s.txt.write_all(format!("[{t:8.1}s] {kind:<8} {text}\n").as_bytes());
}

/// free text of a step (what the program also prints on stderr)
pub fn note(step: &str, text: &str) {
    emit("note", json!({"step": step, "text": text}), &format!("{step}: {text}"));
}

pub fn warn(step: &str, text: &str) {
    emit("warn", json!({"step": step, "text": text}), &format!("{step}: {text}"));
}

pub fn error(code: &str, msg: &str) {
    let c = crate::errors::find(code);
    emit(
        "error",
        json!({"code": code, "message": msg, "what": c.map(|c| c.what), "cause": c.map(|c| c.cause), "fix": c.map(|c| c.fix)}),
        &format!("{code} {msg}{}", c.map(|c| format!(" | what to do: {}", c.fix)).unwrap_or_default()),
    );
}

/// a decision the program took on its own: what, the reason and the measured values
pub fn decision(step: &str, subject: &str, what: &str, reason: &str, values: Value) {
    emit("decision", json!({"step": step, "subject": subject, "decision": what, "reason": reason, "values": values}), &format!("{step} {subject}: {what} ({reason})"));
}

/// detail for a traced element only (the caller checks traced()/traced_pos() first)
pub fn trace(element: &str, what: &str, values: Value) {
    emit("trace", json!({"element": element, "what": what, "values": values}), &format!("{element} {what} {values}"));
}

/// `since`: start of the step in seconds of the run (secs()), for the estimate of the time left
pub fn progress(step: &str, done: usize, total: usize, since: f64) {
    let t = secs() - since;
    let left = if done > 0 && done < total { Some(((t / done as f64) * (total - done) as f64 * 10.0).round() / 10.0) } else { None };
    emit(
        "progress",
        json!({"step": step, "done": done, "total": total, "eta_s": left}),
        &format!("{step} {done}/{total}{}", left.map(|l| format!(", about {l:.0}s left")).unwrap_or_default()),
    );
}

/// peak resident memory in MB where the system tells it without extra libraries (Linux)
pub fn peak_mb() -> Option<f64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    let l = s.lines().find(|l| l.starts_with("VmHWM:"))?;
    let kb: f64 = l.split_whitespace().nth(1)?.parse().ok()?;
    Some((kb / 1024.0).round())
}

/// a step: `begin` writes its start, `end` its duration, peak memory and counts
pub struct Step {
    name: String,
    t: f64,
}

pub fn begin(name: &str) -> Step {
    emit("begin", json!({"step": name}), name);
    Step { name: name.to_string(), t: secs() }
}

impl Step {
    pub fn end(self, counts: Value) {
        let d = secs() - self.t;
        let mem = peak_mb();
        let txt = match &counts {
            Value::Object(m) if !m.is_empty() => format!("{} {:.1}s {}", self.name, d, m.iter().map(|(k, v)| format!("{k}={v}")).collect::<Vec<_>>().join(" ")),
            _ => format!("{} {:.1}s", self.name, d),
        };
        emit("end", json!({"step": self.name, "seconds": (d * 1000.0).round() / 1000.0, "peak_mb": mem, "counts": counts}), &txt);
    }
}

/// CRC-32 of a file; above 2 GiB only of the first and last 64 MiB (named in `scope`), so that a
/// whole-genome BAM is not read twice
pub fn checksum(p: &str) -> Option<(u64, String, &'static str)> {
    use std::io::{Read, Seek, SeekFrom};
    let mut f = std::fs::File::open(p).ok()?;
    let size = f.metadata().ok()?.len();
    let mut c = flate2::Crc::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut feed = |f: &mut std::fs::File, mut n: u64| -> Option<()> {
        while n > 0 {
            let k = f.read(&mut buf[..(n.min(1 << 20)) as usize]).ok()?;
            if k == 0 {
                break;
            }
            c.update(&buf[..k]);
            n -= k as u64;
        }
        Some(())
    };
    let part: u64 = 64 << 20;
    let scope = if size > (2u64 << 30) {
        feed(&mut f, part)?;
        f.seek(SeekFrom::Start(size - part)).ok()?;
        feed(&mut f, part)?;
        "first and last 64 MiB"
    } else {
        feed(&mut f, size)?;
        "whole file"
    };
    Some((size, format!("{:08x}", c.sum()), scope))
}

/// description of a file for the header: name without folders, size, CRC-32
pub fn file_info(p: &str) -> Value {
    let name = std::path::Path::new(p).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    match checksum(p) {
        Some((size, crc, scope)) => json!({"name": name, "bytes": size, "crc32": crc, "crc32_scope": scope}),
        None => json!({"name": name, "bytes": Value::Null}),
    }
}

/// every switch the program reads, with its default; the header lists them all and which are set.
/// The BRCA12_* switches restore the behaviour before a measured change (pjtools: removed in the
/// release after the change is confirmed on unseen data).
pub const KNOBS: &[(&str, &str)] = &[
    ("BRCA12_LANG", "system language (de or en: language shown first on the result page; BRCA12_WGS_LANG is read as well)"),
    ("BRCA12_IO_RETRIES", "6 (retries after an I/O error on the input)"),
    ("BRCA12_TRACE", "none (elements followed in detail, as --trace)"),
    ("BRCA12_SUBC", "on (0: MAPQ without competing chains, before 0b04dcb)"),
    ("BRCA12_RESCUE", "on (0: no mate rescue; old: rescue of every mate)"),
    ("BRCA12_MAPQ", "new (old: MAPQ before d2e9a09)"),
    ("BRCA12_PARTIAL", "0.5 (share of bases below which a single-piece mate counts as partly aligned)"),
    ("BRCA12_PARTIAL_MATE", "rule (1: partner always MAPQ 0; 0: never)"),
    ("BRCA12_PARTIAL_KEEP", "0.45 (a partly aligned mate in a proper pair covering this share keeps its partner)"),
    ("BRCA12_DIAG", "on (0: no single-diagonal alignment in tandem repeats)"),
    ("BRCA12_SNV_SB", "on (0: no SB filter for heterozygous SNVs with SOR > 3 and alt reads < 30 %)"),
    ("BRCA12_TRACT", "on (0: indels in homopolymer runs from the pair-HMM only)"),
    ("BRCA12_PHASE", "on (0: read pairs in homopolymer runs are not assigned to one of the two chromosomes)"),
    ("BRCA12_RUN_PRIOR", "on (0: homopolymer runs without the known lengths and read errors of each run)"),
    ("BRCA12_RUN_FILE", "none (other table of known run lengths)"),
    ("BRCA12_PANEL", "on (0: BRCA1 repeat region chr17:43100501-43100710 without known sequences)"),
    ("BRCA12_PANEL_FILE", "none (other list of known sequences for the repeat region)"),
    ("BRCA12_CLIP", "on (0: no candidates from read ends the aligner cut off)"),
    ("BRCA12_LOW_GQ", "on (0: uncertain genotypes and repeats are not marked)"),
    ("BRCA12_MISMAP", "5.0 (log10 a read can argue for one allele over another; 0 turns the cap off)"),
    ("BRCA12_STUTTER_CAP", "2.0 (log10 a read can argue against an indel allele in a repeat tract of 10 bp or more; 0 turns it off)"),
    ("BRCA12_SV_FLANK", "250000 (bp around each gene searched for deletions and inversions from read pairs and split reads, and aligned from FASTQ; 0: only the gene region, gene +/- 2 kb from FASTQ)"),
    ("BRCA12_CNV_GATE", "on (0: exon copy number without the GC gate)"),
    ("BRCA12_LIFT37", "on (GRCh37 BAM/CRAM lifted to GRCh38 while read; 0: refused)"),
    ("BRCA12_DEBUG_POS", "none (debugging)"),
    ("BRCA12_DEBUG_ALL", "none (debugging)"),
    ("BRCA12_TEST_IO_FAULT", "none (test hook)"),
];

/// header of a run: tool, version, commit, platform, command, parameters, inputs, reference
pub fn header(mode: &str, args: &[String], params: Value, inputs: Vec<Value>, reference: Value) {
    let set: serde_json::Map<String, Value> = std::env::vars().filter(|(k, _)| k.starts_with("BRCA12_")).map(|(k, v)| (k, json!(v))).collect();
    let defaults: serde_json::Map<String, Value> = KNOBS.iter().map(|(k, d)| (k.to_string(), json!(d))).collect();
    let v = json!({
        "tool": "brca12-wgs", "version": env!("CARGO_PKG_VERSION"), "commit": option_env!("BRCA12_WGS_COMMIT").unwrap_or("unknown"),
        "platform": {"os": std::env::consts::OS, "arch": std::env::consts::ARCH, "cpus": std::thread::available_parallelism().map(|n| n.get()).unwrap_or(0)},
        "mode": mode,
        // file names only, no folders
        "command": args.iter().enumerate().map(|(i, a)| if i == 0 { "brca12-wgs".to_string() } else { a.rsplit(['/', '\\']).next().unwrap_or(a).to_string() }).collect::<Vec<_>>(),
        "parameters": params, "environment_set": set, "defaults": defaults,
        "inputs": inputs, "reference": reference,
    });
    let text = format!(
        "brca12-wgs {} ({}) {} {}/{}, inputs: {}",
        env!("CARGO_PKG_VERSION"),
        option_env!("BRCA12_WGS_COMMIT").unwrap_or("unknown"),
        mode,
        std::env::consts::OS,
        std::env::consts::ARCH,
        v["inputs"].as_array().map(|a| a.iter().map(|x| format!("{} {} B crc32 {}", x["name"].as_str().unwrap_or("?"), x["bytes"], x["crc32"].as_str().unwrap_or("-"))).collect::<Vec<_>>().join(", ")).unwrap_or_default()
    );
    emit("header", v, &text);
}

pub fn finish(ok: bool, outputs: Vec<String>) {
    emit("end_run", json!({"ok": ok, "seconds": (secs() * 1000.0).round() / 1000.0, "peak_mb": peak_mb(), "outputs": outputs}), &format!("run {} after {:.1}s", if ok { "finished" } else { "failed" }, secs()));
}

/// `brca12-wgs diag PREFIX`: PREFIX.diag.tar with the run log and the program version, no results and
/// no reads, for a bug report
pub fn diag(args: &[String]) {
    let Some(prefix) = args.first() else { crate::errors::fail("BW-E001", "usage: brca12-wgs diag PREFIX") };
    let prefix = prefix.trim_end_matches(".json").trim_end_matches(".log.jsonl");
    let mut files: Vec<(String, Vec<u8>)> = vec![];
    for ext in ["log.jsonl", "log.txt"] {
        let p = format!("{prefix}.{ext}");
        match std::fs::read(&p) {
            Ok(b) => files.push((format!("diag.{ext}"), b)),
            Err(e) => crate::errors::fail("BW-E021", &format!("{p}: {e}")),
        }
    }
    let ver = format!("brca12-wgs {}\ncommit {}\nos {} {}\n", env!("CARGO_PKG_VERSION"), option_env!("BRCA12_WGS_COMMIT").unwrap_or("unknown"), std::env::consts::OS, std::env::consts::ARCH);
    files.push(("version.txt".into(), ver.into_bytes()));
    let out = format!("{prefix}.diag.tar");
    std::fs::write(&out, tar(&files)).unwrap_or_else(|e| crate::errors::fail("BW-E020", &format!("{out}: {e}")));
    println!("{out}");
}

/// a plain ustar archive (readable by tar, 7-Zip, Windows Explorer)
pub fn tar(files: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut o = vec![];
    for (name, data) in files {
        let mut h = [0u8; 512];
        h[..name.len().min(100)].copy_from_slice(&name.as_bytes()[..name.len().min(100)]);
        let put = |h: &mut [u8; 512], at: usize, len: usize, s: &str| h[at..at + s.len().min(len)].copy_from_slice(&s.as_bytes()[..s.len().min(len)]);
        put(&mut h, 100, 8, "0000644\0");
        put(&mut h, 108, 8, "0000000\0");
        put(&mut h, 116, 8, "0000000\0");
        put(&mut h, 124, 12, &format!("{:011o}\0", data.len()));
        put(&mut h, 136, 12, &format!("{:011o}\0", std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0)));
        h[148..156].copy_from_slice(b"        ");
        h[156] = b'0';
        put(&mut h, 257, 6, "ustar\0");
        put(&mut h, 263, 2, "00");
        let sum: u32 = h.iter().map(|&b| b as u32).sum();
        put(&mut h, 148, 8, &format!("{sum:06o}\0 "));
        o.extend_from_slice(&h);
        o.extend_from_slice(data);
        o.resize(o.len().div_ceil(512) * 512, 0);
    }
    o.resize(o.len() + 1024, 0);
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn log_lines_and_tar() {
        let d = std::env::temp_dir().join(format!("brca12wgs_log_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let pre = d.join("s").to_string_lossy().into_owned();
        start(&pre).unwrap();
        header("test", &["x".into()], json!({"threads": 1}), vec![file_info(&format!("{pre}.log.txt"))], json!({}));
        let s = begin("align");
        s.end(json!({"pairs_in": 3, "kept": 2, "dropped_no_kmer": 1}));
        decision("result", "BRCA1", "none", "no pathogenic variant, coding depth 30x", json!({"coding_depth": 30.0}));
        error("BW-E099", "test");
        finish(true, vec![]);
        let j = std::fs::read_to_string(format!("{pre}.log.jsonl")).unwrap();
        let lines: Vec<Value> = j.lines().map(|l| serde_json::from_str(l).unwrap()).collect();
        assert_eq!(lines.len(), 6);
        assert!(lines.iter().all(|l| l["schema"] == SCHEMA));
        assert_eq!(lines[0]["kind"], "header");
        assert_eq!(lines[2]["counts"]["kept"], 2);
        assert_eq!(lines[4]["fix"], crate::errors::find("BW-E099").unwrap().fix);
        let t = std::fs::read_to_string(format!("{pre}.log.txt")).unwrap();
        assert_eq!(t.lines().count(), 6);
        let a = tar(&[("a.txt".into(), b"hello".to_vec())]);
        assert_eq!(a.len() % 512, 0);
        assert_eq!(&a[257..262], b"ustar");
        let _ = std::fs::remove_dir_all(&d);
    }
}
