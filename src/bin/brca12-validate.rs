//! brca12-validate: source of every validation number of brca12-wgs.
//!
//! `compare` measures a call VCF against a truth VCF (GIAB v4.2.1, HPRC assemblies) inside
//! BRCA1/BRCA2. Matching is haplotype-aware like RTG vcfeval: variants that lie close together
//! are grouped, and a group of calls matches a group of truth records when both produce the same
//! pair of haplotype sequences; the genotype must agree. Within a group the largest matching
//! subset wins, the rest are false positives (calls) or false negatives (truth).
//! Writes summary.tsv and summary.json in the layout of the former giab_benchmark.py.
//!
//! `collect` turns many summary.json files (plus exon tables and run times) into one result
//! table under validation/results, which README, docs/ablauf.html and the paper read.

use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

const USAGE: &str = "brca12-validate: validation numbers for brca12-wgs (research use only)

usage:
  brca12-validate compare --sample S --calls CALLS.vcf[.gz] --truth TRUTH.vcf[.gz]
      --truth-bed CONFIDENT.bed --regions assets/brca12_regions.bed
      --exons assets/brca12_exons.bed --reference GRCh38.fa --outdir DIR
      [--targets TARGETS.bed] [--hp-strata N] [--repeats REPEATS.tsv]
  brca12-validate collect --out TABLE.tsv [--region gene_loci] [--runtimes TIMES.tsv]
      SAMPLE=DIR [SAMPLE=DIR ...]
      (DIR holds benchmark/summary.json and optionally SAMPLE.exons.tsv; TIMES.tsv has
       columns sample and runtime_s)
";

/// Gap (bp) below which neighbouring variants are evaluated together. Indels in short repeats
/// can be written at different positions; 50 bp covers every repeat difference seen in the
/// GIAB/HPRC BRCA1/BRCA2 calls (largest observed shift: 26 bp).
const CLUSTER_GAP: i64 = 50;
/// Largest group size evaluated exhaustively; larger groups fall back to exact allele matching.
const MAX_EXHAUSTIVE: usize = 10;

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let res = match args.first().map(String::as_str) {
        Some("compare") => compare_cmd(&args[1..]),
        Some("collect") => collect_cmd(&args[1..]),
        Some("-h") | Some("--help") => {
            print!("{USAGE}");
            return ExitCode::SUCCESS;
        }
        Some("--version") => {
            println!("brca12-validate {}", env!("CARGO_PKG_VERSION"));
            return ExitCode::SUCCESS;
        }
        _ => {
            eprint!("{USAGE}");
            return ExitCode::from(2);
        }
    };
    match res {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("brca12-validate: {e}");
            ExitCode::FAILURE
        }
    }
}

fn opts(args: &[String]) -> Result<(HashMap<String, String>, Vec<String>), String> {
    let mut m = HashMap::new();
    let mut rest = Vec::new();
    let mut i = 0;
    while i < args.len() {
        if let Some(k) = args[i].strip_prefix("--") {
            let v = args.get(i + 1).ok_or(format!("--{k} needs a value"))?;
            m.insert(k.to_string(), v.clone());
            i += 2;
        } else {
            rest.push(args[i].clone());
            i += 1;
        }
    }
    Ok((m, rest))
}

fn need<'a>(m: &'a HashMap<String, String>, k: &str) -> Result<&'a str, String> {
    m.get(k).map(String::as_str).ok_or(format!("missing --{k}"))
}

// ---------------------------------------------------------------- regions

type Region = (String, i64, i64);

fn read_bed(path: &str, names: Option<&[&str]>) -> Result<Vec<Region>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let mut out = Vec::new();
    for line in text.lines() {
        if line.trim().is_empty() || line.starts_with('#') || line.starts_with("track") || line.starts_with("browser") {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 3 {
            return Err(format!("{path}: short BED line"));
        }
        if let Some(n) = names {
            if f.len() < 4 || !n.iter().any(|p| f[3].starts_with(p)) {
                continue;
            }
        }
        let s: i64 = f[1].trim().parse().map_err(|_| format!("{path}: bad start"))?;
        let e: i64 = f[2].trim().parse().map_err(|_| format!("{path}: bad end"))?;
        out.push((f[0].to_string(), s, e));
    }
    Ok(out)
}

fn merge(mut r: Vec<Region>) -> Vec<Region> {
    r.sort();
    let mut out: Vec<Region> = Vec::new();
    for (c, s, e) in r {
        if let Some(last) = out.last_mut() {
            if last.0 == c && s <= last.2 {
                last.2 = last.2.max(e);
                continue;
            }
        }
        out.push((c, s, e));
    }
    out
}

fn intersect(a: &[Region], b: &[Region]) -> Vec<Region> {
    let (a, b) = (merge(a.to_vec()), merge(b.to_vec()));
    let mut out = Vec::new();
    for (c, s, e) in &a {
        for (c2, s2, e2) in &b {
            if c == c2 && s2 < e && s < e2 {
                out.push((c.clone(), *s.max(s2), *e.min(e2)));
            }
        }
    }
    merge(out)
}

// a minus b
fn subtract(a: &[Region], b: &[Region]) -> Vec<Region> {
    let b = merge(b.to_vec());
    let mut out = Vec::new();
    for (c, s, e) in merge(a.to_vec()) {
        let mut cur = s;
        for (c2, s2, e2) in &b {
            if *c2 != c || *e2 <= cur || *s2 >= e {
                continue;
            }
            if *s2 > cur {
                out.push((c.clone(), cur, *s2));
            }
            cur = cur.max(*e2);
        }
        if cur < e {
            out.push((c, cur, e));
        }
    }
    out
}

// runs of one base of at least `min` bp in the reference inside `reg`, one base wider on each
// side (a left-aligned insertion into a run counts by its padding base just before the run)
fn homopolymer_tracts(reg: &[Region], fa: &mut Fasta, min: i64) -> Result<Vec<Region>, String> {
    let mut out = Vec::new();
    for (c, s, e) in merge(reg.to_vec()) {
        let (ws, we) = ((s - min).max(0), e + min);
        let sq = fa.fetch(&c, ws, we)?;
        let mut i = 0;
        while i < sq.len() {
            let mut j = i + 1;
            while j < sq.len() && sq[j].to_ascii_uppercase() == sq[i].to_ascii_uppercase() {
                j += 1;
            }
            if (j - i) as i64 >= min && sq[i].to_ascii_uppercase() != b'N' {
                out.push((c.clone(), ws + i as i64 - 1, ws + j as i64 + 1));
            }
            i = j;
        }
    }
    Ok(intersect(&merge(out), reg))
}

fn bases(r: &[Region]) -> i64 {
    r.iter().map(|(_, s, e)| e - s).sum()
}

// ---------------------------------------------------------------- reference

struct Fasta {
    file: File,
    index: HashMap<String, (u64, u64, u64, u64)>, // len, offset, line bases, line width
}

impl Fasta {
    fn open(path: &str) -> Result<Fasta, String> {
        let fai = format!("{path}.fai");
        let text = std::fs::read_to_string(&fai).map_err(|e| format!("{fai}: {e} (index with samtools faidx)"))?;
        let mut index = HashMap::new();
        for line in text.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 5 {
                continue;
            }
            let n = |i: usize| f[i].parse::<u64>().map_err(|_| format!("{fai}: bad line"));
            index.insert(f[0].to_string(), (n(1)?, n(2)?, n(3)?, n(4)?));
        }
        Ok(Fasta { file: File::open(path).map_err(|e| format!("{path}: {e}"))?, index })
    }

    /// Upper-case reference bases [start, end), 0-based.
    fn fetch(&mut self, chrom: &str, start: i64, end: i64) -> Result<Vec<u8>, String> {
        let &(len, off, lb, lw) = self.index.get(chrom).ok_or(format!("{chrom} not in reference"))?;
        let start = start.max(0) as u64;
        let end = (end.max(0) as u64).min(len);
        if start >= end {
            return Ok(Vec::new());
        }
        let pos = |p: u64| off + p / lb * lw + p % lb;
        let (a, b) = (pos(start), pos(end - 1) + 1);
        self.file.seek(SeekFrom::Start(a)).map_err(|e| e.to_string())?;
        let mut buf = vec![0u8; (b - a) as usize];
        self.file.read_exact(&mut buf).map_err(|e| e.to_string())?;
        Ok(buf.into_iter().filter(|c| !c.is_ascii_whitespace()).map(|c| c.to_ascii_uppercase()).collect())
    }
}

// ---------------------------------------------------------------- VCF

#[derive(Clone, Debug)]
struct Allele {
    start: i64, // 0-based, after trimming the shared prefix/suffix
    end: i64,
    seq: Vec<u8>,
}

#[derive(Clone, Debug)]
struct Record {
    chrom: String,
    span: (i64, i64), // untrimmed REF span, 0-based
    haps: [Option<usize>; 2], // allele index (into alleles) on each haplotype, None = reference
    alleles: Vec<Allele>,
    snv: bool,
    indel: bool,
    text: String, // CHROM POS REF ALT GT as in the VCF, for records.tsv
    uncertain: bool, // FILTER GQ, read only with --repeats
}

fn trim(pos0: i64, r: &[u8], a: &[u8]) -> Allele {
    let (mut s, mut re, mut ae) = (0usize, r.len(), a.len());
    while re > s && ae > s && r[re - 1] == a[ae - 1] {
        re -= 1;
        ae -= 1;
    }
    while s < re && s < ae && r[s] == a[s] {
        s += 1;
    }
    Allele { start: pos0 + s as i64, end: pos0 + re as i64, seq: a[s..ae].to_vec() }
}

fn open_text(path: &str) -> Result<Box<dyn BufRead>, String> {
    let f = File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let mut head = [0u8; 2];
    let mut probe = BufReader::new(f);
    let gz = {
        let b = probe.fill_buf().map_err(|e| e.to_string())?;
        b.len() >= 2 && {
            head.copy_from_slice(&b[..2]);
            head == [0x1f, 0x8b]
        }
    };
    Ok(if gz { Box::new(BufReader::new(MultiGzDecoder::new(probe))) } else { Box::new(probe) })
}

/// Reads genotyped, non-filtered records on the chromosomes in `chroms`; with `keep_gq` also those
/// whose only filter is GQ (stated, but marked as uncertain).
fn read_vcf(path: &str, chroms: &[String], pass_only: bool, keep_gq: bool) -> Result<Vec<Record>, String> {
    let mut out = Vec::new();
    for line in open_text(path)?.lines() {
        let line = line.map_err(|e| format!("{path}: {e}"))?;
        if line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.splitn(11, '\t').collect();
        if f.len() < 10 || !chroms.iter().any(|c| c == f[0]) {
            continue;
        }
        if pass_only && !(f[6] == "PASS" || f[6] == "." || (keep_gq && f[6] == "GQ")) {
            continue;
        }
        let pos: i64 = f[1].parse().map_err(|_| format!("{path}: bad POS"))?;
        let r = f[3].to_ascii_uppercase();
        let alts: Vec<String> = f[4].split(',').map(|s| s.to_ascii_uppercase()).collect();
        let gi = f[8].split(':').position(|k| k == "GT").ok_or(format!("{path}: no GT at {}:{pos}", f[0]))?;
        let sample = f[9].split('\t').next().unwrap_or("");
        let gt = sample.split(':').nth(gi).unwrap_or(".");
        let calls: Vec<Option<usize>> = gt.split(['/', '|']).map(|a| a.parse::<usize>().ok()).collect();
        let calls: Vec<Option<usize>> = if calls.len() == 1 { vec![calls[0], calls[0]] } else { calls };
        if calls.len() != 2 || calls.iter().all(|c| c.unwrap_or(0) == 0) {
            continue;
        }
        let pos0 = pos - 1;
        let mut alleles = Vec::new();
        let mut idx = HashMap::new();
        let mut haps = [None, None];
        let (mut snv, mut indel) = (false, false);
        for (h, c) in calls.iter().enumerate() {
            let Some(a) = c.filter(|&a| a > 0) else { continue };
            let alt = alts.get(a - 1).ok_or(format!("{path}: GT allele out of range at {}:{pos}", f[0]))?;
            if alt.starts_with('<') || alt == "*" || alt.contains('[') || alt.contains(']') {
                continue;
            }
            let k = *idx.entry(a).or_insert_with(|| {
                let t = trim(pos0, r.as_bytes(), alt.as_bytes());
                let (rl, al) = (t.end - t.start, t.seq.len() as i64);
                if rl == 1 && al == 1 {
                    snv = true;
                } else if rl != al {
                    indel = true;
                }
                alleles.push(t);
                alleles.len() - 1
            });
            haps[h] = Some(k);
        }
        if haps.iter().all(Option::is_none) {
            continue;
        }
        let text = format!("{}\t{}\t{}\t{}\t{}", f[0], pos, f[3], f[4], gt);
        out.push(Record { chrom: f[0].to_string(), span: (pos0, pos0 + r.len() as i64), haps, alleles, snv, indel, text, uncertain: keep_gq && f[6] == "GQ" });
    }
    Ok(out)
}

fn in_regions(r: &Record, reg: &[Region]) -> bool {
    // a record counts when the reference bases it changes overlap a region (without the VCF
    // padding base, as vcfeval: a deletion whose padding base is the last base of the region lies
    // outside); a pure insertion counts by its padding base
    let s0 = r.alleles.iter().map(|a| a.start).min().unwrap_or(r.span.0);
    let e0 = r.alleles.iter().map(|a| a.end).max().unwrap_or(r.span.1);
    let (s, e) = if e0 > s0 { (s0, e0) } else { (r.span.0, r.span.0 + 1) };
    reg.iter().any(|(c, rs, re)| *c == r.chrom && s < *re && *rs < e)
}

// ---------------------------------------------------------------- matching

/// The two haplotype sequences of `recs` over the window [ws, we) for every phasing,
/// or nothing when alleles collide on one haplotype.
fn haplotype_pairs(recs: &[&Record], refseq: &[u8], ws: i64) -> Vec<(Vec<u8>, Vec<u8>)> {
    let hets: Vec<usize> = (0..recs.len()).filter(|&i| recs[i].haps[0] != recs[i].haps[1]).collect();
    // the first het's phase is fixed, the pair is unordered
    let combos = if hets.is_empty() { 1 } else { 1usize << (hets.len() - 1) };
    let mut out = Vec::with_capacity(combos);
    'phase: for m in 0..combos {
        let mut per_hap: [Vec<&Allele>; 2] = [Vec::new(), Vec::new()];
        for (i, r) in recs.iter().enumerate() {
            let flip = hets.iter().position(|&h| h == i).map(|k| k > 0 && (m >> (k - 1)) & 1 == 1).unwrap_or(false);
            for h in 0..2 {
                let src = if flip { 1 - h } else { h };
                if let Some(a) = r.haps[src] {
                    per_hap[h].push(&r.alleles[a]);
                }
            }
        }
        let mut seqs: [Vec<u8>; 2] = [Vec::new(), Vec::new()];
        for h in 0..2 {
            per_hap[h].sort_by_key(|a| (a.start, a.end));
            let mut cur = ws;
            let mut last_ins = i64::MIN;
            for a in &per_hap[h] {
                if a.start < cur || (a.start == a.end && a.start == last_ins) {
                    continue 'phase;
                }
                seqs[h].extend_from_slice(&refseq[(cur - ws) as usize..(a.start - ws) as usize]);
                seqs[h].extend_from_slice(&a.seq);
                if a.start == a.end {
                    last_ins = a.start;
                }
                cur = a.end;
            }
            seqs[h].extend_from_slice(&refseq[(cur - ws) as usize..]);
        }
        let [a, b] = seqs;
        out.push(if a <= b { (a, b) } else { (b, a) });
    }
    out
}

/// For each subset (bit mask) of `recs`, the haplotype pairs it can produce: key -> the largest
/// subset that contains no smaller subset with the same key. Records that cancel each other (a truth
/// deletion plus the same insertion) therefore add nothing, while two different ways to reach the
/// same haplotypes (e.g. one insertion against a substitution plus an insertion in a TG repeat)
/// keep the larger one, as vcfeval does.
fn subset_keys(recs: &[&Record], refseq: &[u8], ws: i64) -> HashMap<(Vec<u8>, Vec<u8>), u32> {
    let mut all: HashMap<(Vec<u8>, Vec<u8>), Vec<u32>> = HashMap::new();
    for m in 0u32..(1u32 << recs.len()) {
        let sub: Vec<&Record> = (0..recs.len()).filter(|i| m >> i & 1 == 1).map(|i| recs[i]).collect();
        for key in haplotype_pairs(&sub, refseq, ws) {
            let v = all.entry(key).or_default();
            if !v.contains(&m) {
                v.push(m);
            }
        }
    }
    all.into_iter()
        .map(|(k, masks)| {
            let best = masks
                .iter()
                .copied()
                .filter(|&m| !masks.iter().any(|&o| o != m && o & m == o))
                .max_by_key(|m| (m.count_ones(), u32::MAX - m))
                .unwrap();
            (k, best)
        })
        .collect()
}

/// The alleles of `recs` (index into the record's haplotypes: 0 or 1) that give the sequence `target`
/// on one chromosome, every way of doing so (at most 1000). A homozygous record is always on it.
fn ways_to(recs: &[&Record], refseq: &[u8], ws: i64, target: &[u8]) -> Vec<Vec<Option<usize>>> {
    struct Walk<'a> {
        recs: &'a [&'a Record],
        order: Vec<usize>,
        refseq: &'a [u8],
        ws: i64,
        target: &'a [u8],
        out: Vec<Vec<Option<usize>>>,
    }
    impl Walk<'_> {
        /// `cur`: next reference base, `at`: next base of the target, `ins`: place of the last insertion
        fn step(&mut self, k: usize, cur: i64, at: usize, ins: i64, pick: &mut Vec<Option<usize>>) {
            if self.out.len() >= 1000 {
                return;
            }
            if k == self.order.len() {
                if self.target[at..] == self.refseq[(cur - self.ws) as usize..] {
                    self.out.push(pick.clone());
                }
                return;
            }
            let i = self.order[k];
            let r = self.recs[i];
            for h in 0..2 {
                if h == 1 && r.haps[0] == r.haps[1] {
                    break;
                }
                let Some(a) = r.haps[h].map(|x| &r.alleles[x]) else {
                    self.step(k + 1, cur, at, ins, pick);
                    continue;
                };
                if a.start < cur || (a.start == a.end && a.start == ins) {
                    continue;
                }
                let before = &self.refseq[(cur - self.ws) as usize..(a.start - self.ws) as usize];
                let rest = &self.target[at..];
                if !rest.starts_with(before) || !rest[before.len()..].starts_with(&a.seq) {
                    continue;
                }
                pick[i] = Some(h);
                self.step(k + 1, a.end, at + before.len() + a.seq.len(), if a.start == a.end { a.start } else { ins }, pick);
                pick[i] = None;
            }
        }
    }
    let mut order: Vec<usize> = (0..recs.len()).collect();
    order.sort_by_key(|&i| recs[i].alleles.iter().map(|a| (a.start, a.end)).min());
    let mut w = Walk { recs, order, refseq, ws, target, out: vec![] };
    w.step(0, ws, 0, i64::MIN, &mut vec![None; recs.len()]);
    w.out
}

/// Groups too large for every subset: the truth is phased, so its two chromosomes are known. When
/// the calls give both sequences, everything matches; when they give one of them, its heterozygous
/// records do.
fn match_chromosomes(tr: &[&Record], cr: &[&Record], refseq: &[u8], ws: i64) -> (Vec<bool>, Vec<bool>) {
    let (mut tm, mut cm) = (vec![false; tr.len()], vec![false; cr.len()]);
    let seqs: Vec<Option<Vec<u8>>> = (0..2)
        .map(|h| {
            // one chromosome of the truth, written as homozygous records
            let one: Vec<Record> = tr.iter().filter(|r| r.haps[h].is_some()).map(|r| Record { haps: [r.haps[h]; 2], ..(*r).clone() }).collect();
            haplotype_pairs(&one.iter().collect::<Vec<_>>(), refseq, ws).pop().map(|x| x.0)
        })
        .collect();
    let [Some(s0), Some(s1)] = &seqs[..] else { return (tm, cm) };
    for pick in ways_to(cr, refseq, ws, s0) {
        let rest: Vec<Record> = cr
            .iter()
            .zip(&pick)
            .map(|(r, p)| {
                let other = if r.haps[0] == r.haps[1] { r.haps[0] } else { r.haps[if *p == Some(0) || (p.is_none() && r.haps[0].is_none()) { 1 } else { 0 }] };
                Record { haps: [other; 2], ..(*r).clone() }
            })
            .collect();
        let rest: Vec<&Record> = rest.iter().filter(|r| r.haps[0].is_some()).collect();
        if haplotype_pairs(&rest, refseq, ws).pop().is_some_and(|x| x.0 == *s1) {
            return (vec![true; tr.len()], vec![true; cr.len()]);
        }
    }
    for (h, s) in [(0, s0), (1, s1)] {
        if *s == refseq {
            continue;
        }
        let free = |r: &Record, used: bool| r.haps[0] != r.haps[1] && !used;
        if let Some(pick) = ways_to(cr, refseq, ws, s).into_iter().find(|p| cr.iter().zip(p).zip(&cm).all(|((r, p), &used)| p.is_none() || r.haps[0] == r.haps[1] || free(r, used))) {
            for (i, r) in tr.iter().enumerate() {
                tm[i] |= r.haps[h].is_some() && r.haps[0] != r.haps[1];
            }
            for (i, r) in cr.iter().enumerate() {
                cm[i] |= pick[i].is_some() && r.haps[0] != r.haps[1];
            }
        }
    }
    (tm, cm)
}

fn exact_key(r: &Record) -> (i64, i64, Vec<u8>, Vec<u8>) {
    let s = |h: usize| r.haps[h].map(|a| {
        let x = &r.alleles[a];
        let mut v = format!("{}:{}:", x.start, x.end).into_bytes();
        v.extend_from_slice(&x.seq);
        v
    }).unwrap_or_default();
    let (a, b) = (s(0), s(1));
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    (r.span.0, r.span.1, a, b)
}

/// Marks matched truth and call records (true = TP) group by group.
/// Also returns the group number of every record.
fn match_records(truth: &[Record], calls: &[Record], fa: &mut Fasta) -> Result<Matches, String> {
    let mut tm = vec![false; truth.len()];
    let mut cm = vec![false; calls.len()];
    let mut tg = vec![0usize; truth.len()];
    let mut cg = vec![0usize; calls.len()];
    let mut all: Vec<(String, i64, i64, bool, usize)> = Vec::new();
    for (i, r) in truth.iter().enumerate() {
        all.push((r.chrom.clone(), r.span.0, r.span.1, true, i));
    }
    for (i, r) in calls.iter().enumerate() {
        all.push((r.chrom.clone(), r.span.0, r.span.1, false, i));
    }
    all.sort_by(|a, b| (&a.0, a.1, a.2).cmp(&(&b.0, b.1, b.2)));
    let mut i = 0;
    while i < all.len() {
        let mut j = i + 1;
        let mut end = all[i].2;
        while j < all.len() && all[j].0 == all[i].0 && all[j].1 <= end + CLUSTER_GAP {
            end = end.max(all[j].2);
            j += 1;
        }
        let group = &all[i..j];
        for g in group {
            if g.3 { tg[g.4] = i } else { cg[g.4] = i }
        }
        let ti: Vec<usize> = group.iter().filter(|g| g.3).map(|g| g.4).collect();
        let ci: Vec<usize> = group.iter().filter(|g| !g.3).map(|g| g.4).collect();
        if !ti.is_empty() && !ci.is_empty() {
            if ti.len() <= MAX_EXHAUSTIVE && ci.len() <= MAX_EXHAUSTIVE {
                let ws = group.iter().map(|g| g.1).min().unwrap() - 1;
                let we = end + 1;
                let refseq = fa.fetch(&all[i].0, ws, we)?;
                if refseq.len() as i64 != we - ws {
                    return Err(format!("reference too short at {}:{ws}", all[i].0));
                }
                let tr: Vec<&Record> = ti.iter().map(|&k| &truth[k]).collect();
                let cr: Vec<&Record> = ci.iter().map(|&k| &calls[k]).collect();
                let tk = subset_keys(&tr, &refseq, ws);
                let ck = subset_keys(&cr, &refseq, ws);
                // largest joint match; ties prefer more calls matched (as vcfeval: a truth deletion plus an
                // insertion that cancel it is matched by the call deletion, the insertion stays FN)
                let mut best: Option<(u32, u32)> = None;
                // records that together give back the reference (HPRC truth writes some repeat
                // differences as a deletion plus an insertion that cancel) match nothing
                let plain = (refseq.clone(), refseq.clone());
                for (k, &tmask) in &tk {
                    if *k == plain {
                        continue;
                    }
                    if let Some(&cmask) = ck.get(k) {
                        let score = (tmask.count_ones() + cmask.count_ones(), cmask.count_ones(), u32::MAX - tmask, u32::MAX - cmask);
                        let cur = best.map(|(t, c)| (t.count_ones() + c.count_ones(), c.count_ones(), u32::MAX - t, u32::MAX - c));
                        if cur.is_none_or(|c| score > c) {
                            best = Some((tmask, cmask));
                        }
                    }
                }
                if let Some((tmask, cmask)) = best {
                    for (b, &k) in ti.iter().enumerate() {
                        tm[k] = tmask >> b & 1 == 1;
                    }
                    for (b, &k) in ci.iter().enumerate() {
                        cm[k] = cmask >> b & 1 == 1;
                    }
                }
            } else {
                let keys: Vec<_> = ti.iter().map(|&k| exact_key(&truth[k])).collect();
                for &k in &ci {
                    if let Some(p) = keys.iter().position(|x| *x == exact_key(&calls[k])) {
                        tm[ti[p]] = true;
                        cm[k] = true;
                    }
                }
                let ws = group.iter().map(|g| g.1).min().unwrap() - 1;
                let refseq = fa.fetch(&all[i].0, ws, end + 1)?;
                let tr: Vec<&Record> = ti.iter().map(|&k| &truth[k]).collect();
                let cr: Vec<&Record> = ci.iter().map(|&k| &calls[k]).collect();
                let (a, b) = match_chromosomes(&tr, &cr, &refseq, ws);
                for (k, m) in ti.iter().zip(a) {
                    tm[*k] |= m;
                }
                for (k, m) in ci.iter().zip(b) {
                    cm[*k] |= m;
                }
            }
        }
        i = j;
    }
    Ok(Matches { tm, cm, tg, cg })
}

struct Matches {
    tm: Vec<bool>,
    cm: Vec<bool>,
    tg: Vec<usize>,
    cg: Vec<usize>,
}

// ---------------------------------------------------------------- compare

fn wilson(k: u64, n: u64) -> Option<(f64, f64)> {
    if n == 0 {
        return None;
    }
    let (k, n, z) = (k as f64, n as f64, 1.96f64);
    let p = k / n;
    let d = 1.0 + z * z / n;
    let c = (p + z * z / (2.0 * n)) / d;
    let h = z * (p * (1.0 - p) / n + z * z / (4.0 * n * n)).sqrt() / d;
    Some((round4(c - h), round4(c + h)))
}

fn round4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}

fn num(x: Option<f64>) -> String {
    match x {
        None => String::new(),
        Some(v) if v == v.trunc() => format!("{v:.1}"),
        Some(v) => format!("{v}"),
    }
}

struct Row {
    region: String,
    kind: &'static str,
    bases: i64,
    tp: u64,
    tp_call: u64,
    fp: u64,
    fn_: u64,
}

/// Counts inside `reg`. Matching ran on all records near the genes (like vcfeval's
/// --evaluation-regions, which allows matches across the region border). A truth record counts
/// when it lies in the region. A call counts when it lies there, or when it is matched in a group
/// with more matched truth than matched calls in the region (vcfeval reports such calls as TP).
fn evaluate(label: &str, reg: &[Region], truth: &[Record], calls: &[Record], mt: &Matches) -> Vec<Row> {
    // per group: matched truth inside the region minus matched calls inside; that many matched calls
    // just outside the region count too (a shifted indel), no more
    let mut credit: HashMap<usize, i64> = HashMap::new();
    for (i, r) in truth.iter().enumerate() {
        if mt.tm[i] && in_regions(r, reg) {
            *credit.entry(mt.tg[i]).or_default() += 1;
        }
    }
    for (i, r) in calls.iter().enumerate() {
        if mt.cm[i] && in_regions(r, reg) {
            *credit.entry(mt.cg[i]).or_default() -= 1;
        }
    }
    let ti: Vec<usize> = (0..truth.len()).filter(|&i| in_regions(&truth[i], reg)).collect();
    let mut ci = Vec::new();
    for i in 0..calls.len() {
        if in_regions(&calls[i], reg) {
            ci.push(i);
        } else if mt.cm[i] {
            if let Some(c) = credit.get_mut(&mt.cg[i]).filter(|c| **c > 0) {
                *c -= 1;
                ci.push(i);
            }
        }
    }
    let mut rows = Vec::new();
    for (kind, pick) in [("SNV", 0), ("INDEL", 1)] {
        let is = |r: &Record| if pick == 0 { r.snv } else { r.indel };
        let cnt = |idx: &[usize], v: &[Record], m: &[bool], want: bool| idx.iter().filter(|&&i| is(&v[i]) && m[i] == want).count() as u64;
        rows.push(Row {
            region: label.to_string(),
            kind,
            bases: bases(reg),
            tp: cnt(&ti, truth, &mt.tm, true),
            fn_: cnt(&ti, truth, &mt.tm, false),
            tp_call: cnt(&ci, calls, &mt.cm, true),
            fp: cnt(&ci, calls, &mt.cm, false),
        });
    }
    rows
}

/// places a caller lists as uncertain (`brca12-wgs call --repeats`): 0-based spans per chromosome
fn uncertain_repeats(path: &str) -> Result<Vec<(String, i64, i64)>, String> {
    let mut out = vec![];
    for line in open_text(path)?.lines() {
        let line = line.map_err(|e| format!("{path}: {e}"))?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() > 10 && f[0] != "chrom" && f[10] != "certain" {
            let n = |k: usize| f[k].parse::<i64>().map_err(|_| format!("{path}: bad number {}", f[k]));
            out.push((f[0].to_string(), n(1)? - 1, n(2)?));
        }
    }
    Ok(out)
}

/// A truth record counts as marked when it lies in a repeat listed as uncertain or under a call with
/// FILTER GQ.
fn marked(r: &Record, calls: &[Record], open: &[(String, i64, i64)]) -> bool {
    // an insertion at the border of a span touches it
    let touches = |c: &str, s: i64, e: i64| r.chrom == c && r.alleles.iter().any(|a| a.start <= e && a.end >= s && (a.start == a.end || (a.start < e && a.end > s)));
    open.iter().any(|(c, s, e)| touches(c, *s, *e)) || calls.iter().any(|c| c.uncertain && touches(&c.chrom, c.span.0, c.span.1))
}

/// How often a statement that passes as certain is wrong: calls and truth records, right or wrong,
/// each split by whether the caller marked it.
fn certainty(sets: &[(&str, Vec<Region>)], truth: &[Record], calls: &[Record], mt: &Matches, open: &[(String, i64, i64)]) -> String {
    let mut out = String::from("region\ttype\tstated\tright_calls\twrong_calls\tfound\tmissed\n");
    for (label, reg) in sets {
        for (kind, snv) in [("SNV", true), ("INDEL", false)] {
            let mut n = [[0u32; 4]; 2];
            for (k, r) in calls.iter().enumerate().filter(|(_, r)| r.snv == snv && in_regions(r, reg)) {
                n[r.uncertain as usize][!mt.cm[k] as usize] += 1;
            }
            for (k, r) in truth.iter().enumerate().filter(|(_, r)| r.snv == snv && in_regions(r, reg)) {
                n[marked(r, calls, open) as usize][2 + !mt.tm[k] as usize] += 1;
            }
            for (name, v) in ["certain", "uncertain"].iter().zip(n) {
                out += &format!("{label}\t{kind}\t{name}\t{}\t{}\t{}\t{}\n", v[0], v[1], v[2], v[3]);
            }
        }
    }
    out
}

fn compare_cmd(args: &[String]) -> Result<(), String> {
    let (m, _) = opts(args)?;
    let sample = need(&m, "sample")?;
    let outdir = PathBuf::from(need(&m, "outdir")?);
    std::fs::create_dir_all(&outdir).map_err(|e| e.to_string())?;
    let conf = read_bed(need(&m, "truth-bed")?, None)?;
    let genes = read_bed(need(&m, "regions")?, Some(&["BRCA1", "BRCA2"]))?;
    let exons: Vec<Region> = read_bed(need(&m, "exons")?, Some(&["BRCA1", "BRCA2"]))?
        .into_iter()
        .map(|(c, s, e)| (c, (s - 20).max(0), e + 20))
        .collect();
    let chroms: Vec<String> = merge(genes.clone()).into_iter().map(|r| r.0).collect();
    // matching sees every record within 2 kb of the genes, inside and outside the confident regions
    let near: Vec<Region> = genes.iter().map(|(c, s, e)| (c.clone(), s - 2000, e + 2000)).collect();
    let truth: Vec<Record> = read_vcf(need(&m, "truth")?, &chroms, true, false)?.into_iter().filter(|r| in_regions(r, &near)).collect();
    let calls: Vec<Record> = read_vcf(need(&m, "calls")?, &chroms, true, m.contains_key("repeats"))?.into_iter().filter(|r| in_regions(r, &near)).collect();
    let mut fa = Fasta::open(need(&m, "reference")?)?;
    let mt = match_records(&truth, &calls, &mut fa)?;
    let gene_reg = intersect(&conf, &genes);
    let mut sets = vec![("gene_loci", gene_reg.clone()), ("exons_pm20", intersect(&conf, &exons))];
    if let Some(t) = m.get("targets") {
        let targets = intersect(&merge(read_bed(t, None)?), &genes);
        sets.push(("targets", intersect(&conf, &targets)));
    }
    // --hp-strata N: the gene region split into homopolymer runs of at least N bp and the rest
    // (as the GIAB stratifications); on 39 HPRC genomes most indel differences lie in runs of
    // 15 bp and more, where the short reads mostly disagree with the assembly truth by one base
    if let Some(n) = m.get("hp-strata") {
        let min: i64 = n.parse().map_err(|_| format!("--hp-strata: not a number: {n}"))?;
        let hp = homopolymer_tracts(&gene_reg, &mut fa, min)?;
        sets.push(("gene_loci_hp", hp.clone()));
        sets.push(("gene_loci_not_hp", subtract(&gene_reg, &hp)));
    }
    let mut rows = Vec::new();
    for (label, reg) in &sets {
        rows.extend(evaluate(label, reg, &truth, &calls, &mt));
    }
    // every record with its verdict, so each count can be traced to the variants behind it
    let mut rec = String::from("set\tchrom\tpos\tref\talt\tgt\tmatched\tgroup\tgene_loci\texons_pm20\n");
    for (set, v, mm, gg) in [("truth", &truth, &mt.tm, &mt.tg), ("call", &calls, &mt.cm, &mt.cg)] {
        for (i, r) in v.iter().enumerate() {
            let inr = |k: usize| if in_regions(r, &sets[k].1) { "1" } else { "0" };
            rec += &format!("{set}\t{}\t{}\t{}\t{}\t{}\n", r.text, if mm[i] { "yes" } else { "no" }, gg[i], inr(0), inr(1));
        }
    }
    std::fs::write(outdir.join("records.tsv"), &rec).map_err(|e| e.to_string())?;
    if let Some(p) = m.get("repeats") {
        let open = uncertain_repeats(p)?;
        // the verdict of every record with one more column
        let stated = |r: &Record, call: bool| if call && r.uncertain || !call && marked(r, &calls, &open) { "uncertain" } else { "certain" };
        let state: Vec<&str> = truth.iter().map(|r| stated(r, false)).chain(calls.iter().map(|r| stated(r, true))).collect();
        let more: String = rec.lines().zip(std::iter::once("stated").chain(state)).map(|(l, s)| format!("{l}\t{s}\n")).collect();
        std::fs::write(outdir.join("records.tsv"), more).map_err(|e| e.to_string())?;
        std::fs::write(outdir.join("certainty.tsv"), certainty(&sets[..2], &truth, &calls, &mt, &open)).map_err(|e| e.to_string())?;
    }
    let keys = ["sample", "region", "type", "evaluatedBases", "truthTotal", "TP", "FP", "FN", "recall", "precision", "F1"];
    let mut tsv = keys.join("\t") + "\n";
    let mut results = Vec::new();
    for r in &rows {
        let recall = (r.tp + r.fn_ > 0).then(|| r.tp as f64 / (r.tp + r.fn_) as f64);
        let precision = (r.tp_call + r.fp > 0).then(|| r.tp_call as f64 / (r.tp_call + r.fp) as f64);
        let f1 = match (precision, recall) {
            (Some(p), Some(rc)) if p > 0.0 && rc > 0.0 => Some(2.0 * p * rc / (p + rc)),
            _ => None,
        };
        let line = [
            sample.to_string(),
            r.region.clone(),
            r.kind.to_string(),
            r.bases.to_string(),
            (r.tp + r.fn_).to_string(),
            r.tp.to_string(),
            r.fp.to_string(),
            r.fn_.to_string(),
            num(recall.map(round4)),
            num(precision.map(round4)),
            num(f1.map(round4)),
        ]
        .join("\t");
        let _ = writeln!(std::io::stdout(), "{line}");
        tsv += &line;
        tsv.push('\n');
        results.push(serde_json::json!({
            "sample": sample, "region": r.region, "type": r.kind, "evaluatedBases": r.bases,
            "truthTotal": r.tp + r.fn_, "TP": r.tp, "TPcall": r.tp_call, "FP": r.fp, "FN": r.fn_,
            "recall": recall.map(round4), "recall95CI": wilson(r.tp, r.tp + r.fn_),
            "precision": precision.map(round4), "precision95CI": wilson(r.tp_call, r.tp_call + r.fp),
            "F1": f1.map(round4),
        }));
    }
    let summary = serde_json::json!({
        "tool": "brca12-validate", "version": env!("CARGO_PKG_VERSION"), "sample": sample,
        "geneBases": bases(&merge(genes)), "geneBasesInGiabConfident": bases(&gene_reg),
        "results": results,
    });
    std::fs::write(outdir.join("summary.tsv"), tsv).map_err(|e| e.to_string())?;
    std::fs::write(outdir.join("summary.json"), serde_json::to_string_pretty(&summary).unwrap() + "\n").map_err(|e| e.to_string())?;
    Ok(())
}

// ---------------------------------------------------------------- collect

/// Exons whose copy-number call (rounded) is not the expected two copies (the GIAB/HPRC genomes carry
/// no BRCA1/BRCA2 exon deletion or duplication), counted from PREFIX.exons.tsv.
fn exon_errors(path: &Path) -> Result<Option<u64>, String> {
    if !path.exists() {
        return Ok(None);
    }
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let col = head.iter().position(|h| *h == "cnv_copy_number").ok_or(format!("{}: no cnv_copy_number column", path.display()))?;
    let mut called = 0;
    let n = lines
        .filter(|l| !l.trim().is_empty())
        .filter(|l| {
            let v = l.split('\t').nth(col).unwrap_or("-");
            match v.parse::<f64>() {
                Ok(cn) => {
                    called += 1;
                    cn.round() != 2.0
                }
                Err(_) => false, // "-": no copy-number call (no panel or GC gate)
            }
        })
        .count();
    if called == 0 {
        return Ok(None);
    }
    Ok(Some(n as u64))
}

fn collect_cmd(args: &[String]) -> Result<(), String> {
    let (m, rest) = opts(args)?;
    let out = need(&m, "out")?;
    let region = m.get("region").map(String::as_str).unwrap_or("gene_loci");
    let mut times = HashMap::new();
    if let Some(t) = m.get("runtimes") {
        let text = std::fs::read_to_string(t).map_err(|e| format!("{t}: {e}"))?;
        for l in text.lines().skip(1) {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() >= 2 {
                times.insert(f[0].to_string(), f[1].to_string());
            }
        }
    }
    let mut table = String::from("# written by brca12-validate collect; region ");
    table += region;
    table += "\nsample\tsnv_tp\tsnv_fn\tsnv_fp\tindel_tp\tindel_fn\tindel_fp\texon_errors\truntime_s\n";
    let mut total = [0u64; 7];
    let mut have_exons = true;
    for item in &rest {
        let (sample, dir) = item.split_once('=').ok_or(format!("expected SAMPLE=DIR, got {item}"))?;
        let dir = Path::new(dir);
        let js = dir.join("benchmark").join("summary.json");
        let text = std::fs::read_to_string(&js).map_err(|e| format!("{}: {e}", js.display()))?;
        let v: serde_json::Value = serde_json::from_str(&text).map_err(|e| format!("{}: {e}", js.display()))?;
        let mut c = [0u64; 6];
        for r in v["results"].as_array().ok_or("summary.json without results")? {
            if r["region"] != region {
                continue;
            }
            let o = if r["type"] == "SNV" { 0 } else { 3 };
            let g = |k: &str| r[k].as_u64().unwrap_or(0);
            c[o] = g("TP");
            c[o + 1] = g("FN");
            c[o + 2] = g("FP");
        }
        let ex = exon_errors(&dir.join(format!("{sample}.exons.tsv")))?;
        have_exons &= ex.is_some();
        for k in 0..6 {
            total[k] += c[k];
        }
        total[6] += ex.unwrap_or(0);
        let cells: Vec<String> = c.iter().map(u64::to_string).collect();
        table += &format!(
            "{sample}\t{}\t{}\t{}\n",
            cells.join("\t"),
            ex.map(|x| x.to_string()).unwrap_or_default(),
            times.get(sample).cloned().unwrap_or_default()
        );
    }
    let cells: Vec<String> = total[..6].iter().map(u64::to_string).collect();
    table += &format!("all\t{}\t{}\t\n", cells.join("\t"), if have_exons { total[6].to_string() } else { String::new() });
    let mut f = File::create(out).map_err(|e| format!("{out}: {e}"))?;
    f.write_all(table.as_bytes()).map_err(|e| e.to_string())?;
    let _ = std::io::stdout().write_all(table.as_bytes());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// chr1 of 120 bp: ACGT filler, a T homopolymer at 40..60 and an ATA repeat at 80..95 (0-based)
    fn reference() -> (PathBuf, Fasta) {
        let mut seq = String::new();
        for i in 0..40 {
            seq.push(['A', 'C', 'G', 'G'][i % 4]);
        }
        seq += &"T".repeat(20);
        seq += "GCGCCGCGCCGCGCCGCGCC";
        seq += "ATAATAATAATAATA";
        while seq.len() < 120 {
            seq.push('C');
        }
        let dir = std::env::temp_dir().join(format!("brca12-validate-{}-{:?}", std::process::id(), std::thread::current().id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("ref.fa");
        std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
        std::fs::write(dir.join("ref.fa.fai"), format!("chr1\t{}\t6\t{}\t{}\n", seq.len(), seq.len(), seq.len() + 1)).unwrap();
        let f = Fasta::open(fa.to_str().unwrap()).unwrap();
        (dir, f)
    }

    fn vcf(dir: &Path, name: &str, rows: &[&str]) -> Vec<Record> {
        let p = dir.join(name);
        let mut t = String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n");
        for r in rows {
            let f: Vec<&str> = r.split(' ').collect();
            t += &format!("chr1\t{}\t.\t{}\t{}\t50\t{}\t.\tGT\t{}\n", f[0], f[1], f[2], f.get(4).unwrap_or(&"PASS"), f[3]);
        }
        std::fs::write(&p, t).unwrap();
        read_vcf(p.to_str().unwrap(), &["chr1".to_string()], true, false).unwrap()
    }

    /// (truth matched, calls matched)
    fn run(truth: &[&str], calls: &[&str]) -> (Vec<bool>, Vec<bool>) {
        let (dir, mut fa) = reference();
        let t = vcf(&dir, "t.vcf", truth);
        let c = vcf(&dir, "c.vcf", calls);
        let m = match_records(&t, &c, &mut fa).unwrap();
        (m.tm, m.cm)
    }

    #[test]
    fn homopolymer_strata_split_the_region() {
        let (_dir, mut fa) = reference();
        let reg = vec![("chr1".to_string(), 10, 110)];
        // the T run at 40..60 and the C fill from 95 on, one base wider on each side (cut to the
        // region); the ATA repeat is no homopolymer
        let hp = homopolymer_tracts(&reg, &mut fa, 10).unwrap();
        assert_eq!(hp, vec![("chr1".to_string(), 39, 61), ("chr1".to_string(), 94, 110)]);
        assert_eq!(subtract(&reg, &hp), vec![("chr1".to_string(), 10, 39), ("chr1".to_string(), 61, 94)]);
        assert_eq!(homopolymer_tracts(&reg, &mut fa, 21).unwrap(), vec![("chr1".to_string(), 94, 110)]);
    }

    #[test]
    fn marked_statements_are_counted_apart() {
        let (dir, mut fa) = reference();
        // a T run at 40..60: missed by the caller, who lists the run as uncertain; one SNV right, one
        // wrong but marked, one wrong and stated as certain
        let truth = vcf(&dir, "t.vcf", &["40 A AT 0|1", "3 G T 0|1"]);
        let calls = dir.join("c.vcf");
        std::fs::write(&calls, "chr1\t3\t.\tG\tT\t50\tPASS\t.\tGT\t0/1\nchr1\t120\t.\tC\tT\t50\tGQ\t.\tGT\t0/1\nchr1\t190\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\nchr1\t195\t.\tC\tT\t50\tQD;GQ\t.\tGT\t0/1\n").unwrap();
        let read = |keep| read_vcf(calls.to_str().unwrap(), &["chr1".to_string()], true, keep).unwrap();
        assert_eq!((read(false).len(), read(true).len()), (2, 3));
        let calls = read(true);
        let mt = match_records(&truth, &calls, &mut fa).unwrap();
        let list = dir.join("r.tsv");
        std::fs::write(&list, "chrom\tstart\tend\trepeat\treference_length\tlength_1\tlength_2\treads_1\treads_2\tgq\tstatus\nchr1\t41\t60\tT\t20\t20\t20\t9\t0\t4\tuncertain\nchr1\t3\t9\tA\t7\t7\t7\t9\t0\t90\tcertain\n").unwrap();
        let open = uncertain_repeats(list.to_str().unwrap()).unwrap();
        let t = certainty(&[("all", vec![("chr1".to_string(), 0, 200)])], &truth, &calls, &mt, &open);
        assert_eq!(t.lines().skip(1).collect::<Vec<_>>(), ["all\tSNV\tcertain\t1\t1\t1\t0", "all\tSNV\tuncertain\t0\t1\t0\t0", "all\tINDEL\tcertain\t0\t0\t0\t0", "all\tINDEL\tuncertain\t0\t0\t0\t1"]);
    }

    #[test]
    fn large_groups_are_compared_by_chromosome() {
        // 11 heterozygous substitutions on one chromosome, the last two called as one record
        let truth: Vec<String> = (0..11).map(|i| format!("{} {} T 0|1", 2 + i, ["C", "G", "G", "A"][i % 4])).collect();
        let mut calls: Vec<String> = truth[..9].iter().map(|x| x.replace('|', "/")).collect();
        calls.push("11 GG TT 0/1".into());
        let (t, c): (Vec<&str>, Vec<&str>) = (truth.iter().map(|x| &x[..]).collect(), calls.iter().map(|x| &x[..]).collect());
        let (a, b) = run(&t, &c);
        assert!(a.iter().all(|x| *x) && b.iter().all(|x| *x), "{a:?} {b:?}");
        // a second chromosome that is not called does not cost the first one
        let mut two = truth.clone();
        two.push("14 C A 1|0".into());
        let (a, b) = run(&two.iter().map(|x| &x[..]).collect::<Vec<_>>(), &c);
        assert_eq!((a.iter().filter(|x| **x).count(), b.iter().all(|x| *x)), (11, true));
        // a missing record breaks it, the others still match one by one
        let (a, b) = run(&t, &c[..9]);
        assert_eq!((a.iter().filter(|x| **x).count(), b.iter().filter(|x| **x).count()), (9, 9));
    }

    #[test]
    fn same_snv_matches() {
        assert_eq!(run(&["2 C T 0/1"], &["2 C T 0|1"]), (vec![true], vec![true]));
    }

    #[test]
    fn genotype_must_agree() {
        assert_eq!(run(&["2 C T 0/1"], &["2 C T 1/1"]), (vec![false], vec![false]));
    }

    #[test]
    fn filtered_call_is_ignored() {
        assert_eq!(run(&["2 C T 0/1"], &["2 C T 0/1 lowq"]), (vec![false], vec![]));
    }

    /// one T deleted, written at the start or at the end of the homopolymer
    #[test]
    fn shifted_deletion_matches() {
        assert_eq!(run(&["40 GT G 0/1"], &["58 TT T 0/1"]), (vec![true], vec![true]));
    }

    /// HPRC writes a two-allele deletion as two overlapping records on different haplotypes
    #[test]
    fn overlapping_truth_records_match_one_multiallelic_call() {
        assert_eq!(run(&["55 TTT T 1|0", "56 TT T 0|1"], &["40 GTT G,GT 1/2"]), (vec![true, true], vec![true]));
    }

    /// a deletion plus the same insertion on one haplotype is the reference: it matches nothing
    #[test]
    fn cancelling_truth_pair_matches_nothing() {
        let (t, c) = run(&["10 G A 0|1", "84 ATAA A 0|1", "87 A AATA 0|1"], &["10 G A 0/1"]);
        assert_eq!(c, vec![true]);
        assert_eq!(t, vec![true, false, false]);
    }

    #[test]
    fn different_indel_is_fp_and_fn() {
        assert_eq!(run(&["40 GT G 0/1"], &["40 GTT G 0/1"]), (vec![false], vec![false]));
    }

    /// a matched call outside the region counts only for a matched truth inside without its own call
    #[test]
    fn border_credit_only_for_unpaired_truth() {
        let (dir, mut fa) = reference();
        let t = vcf(&dir, "t.vcf", &["2 C G 0/1", "12 G A 0/1"]);
        let c = vcf(&dir, "c.vcf", &["2 C G 0/1", "3 G A 0/1", "12 G A 0/1"]);
        let mt = match_records(&t, &c, &mut fa).unwrap();
        let reg = vec![("chr1".to_string(), 1, 3)];
        let rows = evaluate("r", &reg, &t, &c, &mt);
        assert_eq!((rows[0].tp, rows[0].tp_call, rows[0].fp, rows[0].fn_), (1, 1, 1, 0));
    }

    #[test]
    fn wilson_interval() {
        assert_eq!(wilson(10, 10), Some((0.7225, 1.0)));
        assert_eq!(wilson(0, 0), None);
    }
}
