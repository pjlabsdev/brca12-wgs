//! GRCh37 input (hs37d5 "17" or hg19 "chr17"): the reads are lifted to GRCh38 while they are read, so
//! that the whole analysis runs unchanged on GRCh38. The built-in reference pack (src/refseq.rs) holds
//! the ungapped blocks of the UCSC chain hg38ToHg19 on chr13 and chr17. A read that lies completely
//! inside one block is moved by the offset of that block (its CIGAR stays valid: a block has no gap);
//! a read across a block border is left out and counted. Mate and SA positions are lifted the same
//! way; a mate outside every block is treated as unplaced. BRCA12_LIFT37=0 refuses GRCh37 input as
//! before (BW-E019).
use crate::reads::Read;
use std::collections::HashMap;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Mutex, OnceLock};

/// GRCh37 lengths of chr13 and chr17 (hs37d5, hg19)
pub const GRCH37: [(&str, u64); 2] = [("chr13", 115_169_878), ("chr17", 81_195_210)];

pub fn enabled() -> bool {
    !std::env::var("BRCA12_LIFT37").is_ok_and(|v| v == "0")
}

/// "17" -> "chr17", "MT" -> "chrM"; names with "chr" and other contigs stay
pub fn canon(name: &str) -> String {
    if name.starts_with("chr") {
        return name.to_string();
    }
    match name {
        "MT" => "chrM".into(),
        n if n == "X" || n == "Y" || n.parse::<u32>().is_ok_and(|x| (1..=22).contains(&x)) => format!("chr{n}"),
        n => n.to_string(),
    }
}

/// the input is GRCh37: chr13 or chr17 (with or without "chr") has its GRCh37 length
pub fn is37(contigs: &[(String, u64)]) -> bool {
    contigs.iter().any(|(n, l)| GRCH37.iter().any(|(c, l37)| canon(n) == *c && l == l37))
}

/// blocks of one GRCh38 chromosome, by GRCh38 and by GRCh37 start
struct Blocks {
    by38: Vec<(u64, u64, u64)>, // s38, e38, s37
    by37: Vec<(u64, u64, u64)>, // s37, e37, s38
}

fn blocks() -> &'static HashMap<String, Blocks> {
    static B: OnceLock<HashMap<String, Blocks>> = OnceLock::new();
    B.get_or_init(|| {
        let mut m: HashMap<String, Blocks> = HashMap::new();
        for (c, s, e, s37) in &crate::refseq::pack().lift {
            let b = m.entry(c.clone()).or_insert(Blocks { by38: vec![], by37: vec![] });
            b.by38.push((*s, *e, *s37));
            b.by37.push((*s37, s37 + (e - s), *s));
        }
        for b in m.values_mut() {
            b.by38.sort();
            b.by37.sort();
        }
        m
    })
}

/// pieces of a GRCh38 interval [s, e) of chrom in GRCh37: (GRCh37 query start, end, block start,
/// block end, offset GRCh38 - GRCh37)
pub fn pieces(chrom: &str, s: u64, e: u64) -> Vec<(u64, u64, u64, u64, i64)> {
    let Some(b) = blocks().get(chrom) else { return vec![] };
    b.by38
        .iter()
        .filter(|&&(bs, be, _)| bs < e && s < be)
        .map(|&(bs, be, b37)| {
            let off = bs as i64 - b37 as i64;
            let (qs, qe) = (s.max(bs), e.min(be));
            ((qs as i64 - off) as u64, (qe as i64 - off) as u64, b37, b37 + (be - bs), off)
        })
        .collect()
}

/// GRCh37 position (0-based) of chrom -> GRCh38, when it lies in a block
pub fn pos37(chrom: &str, p: u64) -> Option<u64> {
    pos37_near(chrom, p, None)
}

/// as pos37; the chain blocks overlap in GRCh37 (one GRCh37 stretch can have several GRCh38 places,
/// e.g. chr17:41.38-41.47 Mb right of BRCA1), so every containing block is looked at: the block with
/// offset `prefer` (the one the read itself was fetched in) wins, otherwise the longest one
pub fn pos37_near(chrom: &str, p: u64, prefer: Option<i64>) -> Option<u64> {
    block37_near(chrom, p, prefer).map(|(s37, _, s38)| p - s37 + s38)
}

/// the chain block (GRCh37 start, end, GRCh38 start) that places GRCh37 position p (see pos37_near)
fn block37_near(chrom: &str, p: u64, prefer: Option<i64>) -> Option<(u64, u64, u64)> {
    let b = blocks().get(chrom)?;
    let n = b.by37.partition_point(|x| x.0 <= p);
    let mut best: Option<(u64, u64, u64)> = None;
    for &(s37, e37, s38) in &b.by37[..n] {
        if p >= e37 {
            continue;
        }
        if prefer == Some(s38 as i64 - s37 as i64) {
            return Some((s37, e37, s38));
        }
        if best.is_none_or(|(bs, be, _)| e37 - s37 > be - bs) {
            best = Some((s37, e37, s38));
        }
    }
    best
}

/// reference length of a CIGAR string (M, D, N, =, X)
fn cigar_ref_len(cigar: &str) -> Option<u64> {
    let (mut n, mut len) = (0u64, 0u64);
    for c in cigar.bytes() {
        match c {
            b'0'..=b'9' => n = n * 10 + (c - b'0') as u64,
            b'M' | b'D' | b'N' | b'=' | b'X' => (len, n) = (len + n, 0),
            b'I' | b'S' | b'H' | b'P' => n = 0,
            _ => return None,
        }
    }
    Some(len)
}

static DROPPED: AtomicU64 = AtomicU64::new(0);
static LIFTED: AtomicU64 = AtomicU64::new(0);
static MATE_KEPT: AtomicU64 = AtomicU64::new(0);
/// a mate closer than this in GRCh37 counts as close
const MATE_NEAR: i64 = 2_000;

/// read records left out because their close mate lay in another block
pub fn mates_kept() -> u64 {
    MATE_KEPT.load(Ordering::Relaxed)
}

/// reads lifted and reads left out (across a block border) so far
pub fn counts() -> (u64, u64) {
    (LIFTED.load(Ordering::Relaxed), DROPPED.load(Ordering::Relaxed))
}

/// lift a read that was fetched for block [b37s, b37e) with offset off; None: across a block border
pub fn read(r: &Read, names: &[String], b37s: u64, b37e: u64, off: i64) -> Option<Read> {
    if r.start < b37s || r.end > b37e {
        DROPPED.fetch_add(1, Ordering::Relaxed);
        return None;
    }
    LIFTED.fetch_add(1, Ordering::Relaxed);
    let mut x = r.clone();
    x.start = (r.start as i64 + off) as u64;
    x.end = (r.end as i64 + off) as u64;
    if r.mate_tid >= 0 && r.mate_start >= 0 {
        let mc = names.get(r.mate_tid as usize).map(|n| canon(n)).unwrap_or_default();
        let near = r.mate_tid == r.tid && (r.mate_start - r.start as i64).abs() < MATE_NEAR;
        match pos37_near(&mc, r.mate_start as u64, Some(off)) {
            // a pair that was close in GRCh37 but whose reads lie in two blocks (GRCh38 has
            // sequence between them that GRCh37 lacks, right of BRCA1) would look like a
            // deletion in GRCh38: both reads of such a pair are left out and counted
            Some(p) if near && p as i64 - r.mate_start != off => {
                LIFTED.fetch_sub(1, Ordering::Relaxed);
                MATE_KEPT.fetch_add(1, Ordering::Relaxed);
                return None;
            }
            Some(p) => x.mate_start = p as i64,
            None => {
                x.mate_tid = -1;
                x.mate_start = -1;
            }
        }
    }
    // SA: chrom,pos,strand,CIGAR,MAPQ,NM; entries outside every block are left out
    let rc = names.get(r.tid as usize).map(|n| canon(n));
    x.sa = r.sa.as_ref().and_then(|sa| {
        let v: Vec<String> = sa
            .split(';')
            .filter(|e| !e.is_empty())
            .filter_map(|e| {
                let f: Vec<&str> = e.split(',').collect();
                let c = canon(f.first()?);
                let q = f.get(1)?.parse::<u64>().ok()?.checked_sub(1)?;
                // the whole supplementary alignment must lie in one block, as a read record must
                let (bs, be, b38) = block37_near(&c, q, Some(off))?;
                if q + cigar_ref_len(f.get(3)?)? > be {
                    return None;
                }
                let p = (q - bs + b38) as i64;
                // a close part in another block is left out, as a close mate there is
                if rc.as_deref() == Some(c.as_str()) && (q as i64 - r.start as i64).abs() < MATE_NEAR && p - q as i64 != off {
                    return None;
                }
                Some(format!("{c},{},{}", p + 1, f[2..].join(",")))
            })
            .collect();
        (!v.is_empty()).then(|| v.iter().map(|e| format!("{e};")).collect())
    });
    Some(x)
}

/// per input file: is it GRCh37 (cached, the header is read once)
pub fn input_is37(path: &str, reference: Option<&str>) -> bool {
    static C: OnceLock<Mutex<HashMap<String, bool>>> = OnceLock::new();
    let m = C.get_or_init(|| Mutex::new(HashMap::new()));
    if let Some(v) = m.lock().unwrap().get(path) {
        return *v;
    }
    let v = enabled() && crate::reads::raw_contigs(path, reference).is_ok_and(|c| is37(&c));
    m.lock().unwrap().insert(path.to_string(), v);
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names() {
        assert_eq!(canon("17"), "chr17");
        assert_eq!(canon("chr17"), "chr17");
        assert_eq!(canon("MT"), "chrM");
        assert_eq!(canon("GL000192.1"), "GL000192.1");
        assert!(is37(&[("17".into(), 81_195_210)]));
        assert!(!is37(&[("chr17".into(), 83_257_441)]));
    }

    #[test]
    fn brca_blocks() {
        // BRCA1 and BRCA2 lie each in one block of the chain (offsets +1847983 and -574137)
        assert_eq!(pos37("chr17", 41_196_311), Some(43_044_294));
        assert_eq!(pos37("chr13", 32_889_213), Some(32_315_076));
        // overlapping blocks: the long block starting at 41400511 contains it (a later short one does not)
        assert_eq!(pos37("chr17", 41_466_331), Some(43_388_963));
        assert_eq!(cigar_ref_len("5S20M3I10M2D7M4H"), Some(39));
        let p = pieces("chr17", 43_044_294, 43_170_327);
        assert_eq!(p.len(), 1);
        assert_eq!(p[0].0, 41_196_311);
    }
}
