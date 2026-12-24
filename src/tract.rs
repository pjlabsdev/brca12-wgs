//! Homopolymer runs of 10 and more bases genotyped from the run length each read shows.
//!
//! The pair-HMM of the caller compares reads with a few candidate alleles and lets one read argue
//! only little inside a run, because a read can slip there. In 30x genomes without PCR a read that
//! spans a run of 10 to 27 bases shows its true length in 93 % and more of the cases, so the
//! length can be read off directly. Behind a long run many reads lose their phase: the bases after
//! it are noise and the read spans nothing by alignment, but the place where the run ends is still
//! seen, a little too late on average. Both kinds of reads vote here (one vote per fragment), each
//! with its measured error distribution, and the most likely pair of lengths is the genotype.
//! Long alleles are spanned by fewer reads, and reads that end inside the run give a lower bound;
//! both are part of the model. `BRCA12_TRACT=0` switches the step off. Research use only.
use crate::reads::Read;
use std::collections::{BTreeMap, HashMap};

/// a homopolymer run of the reference: [start, end) in 0-based coordinates
#[derive(Clone, Debug, PartialEq)]
pub struct Tract {
    pub start: u64,
    pub end: u64,
    pub base: u8,
}

/// genotype of a run: the two lengths
#[derive(Clone, Debug)]
pub struct Genotype {
    pub len: [usize; 2],
    pub qual: f64, // phred: how much less likely the reference on both chromosomes is
    pub gq: f64,   // phred: how much less likely the second best genotype is
    pub second: Option<[usize; 2]>,
    pub support: [u32; 2],
    pub reads: u32,
}

/// what a read shows of the run
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kind {
    /// both flanks are there
    Both = 0,
    /// only the flank before the run (in the direction of the read): the rest lost its phase
    Before = 1,
    /// only the flank behind the run
    After = 2,
    /// the read ends inside the run: at least this long
    Part = 3,
}

const MIN_RUN: usize = 10;
const MAX_RUN: usize = 60;
const FLANK: usize = 10;
const ONE_FLANK_MIN: usize = 12; // shorter runs do not cost the phase: a missing flank is a variant
const REACH: usize = 40; // the flanks must be unique this far around the run

/// share of reads of each kind that show the length d = -7 (and less) .. 8 (and more) bases off,
/// by true length 8-11, 12-15, 16-19, 20-23, 24-27, 28 and more. Counted on the homozygous runs of
/// 130 HPRC genomes (NYGC 30x, PCR-free; `validation/fewer_errors`).
const SEEN: [[[f64; 16]; 6]; 3] = [
    [
        [0.00000, 0.00001, 0.00006, 0.00010, 0.00007, 0.00019, 0.00177, 0.99553, 0.00202, 0.00007, 0.00000, 0.00010, 0.00001, 0.00002, 0.00000, 0.00004],
        [0.00006, 0.00000, 0.00001, 0.00003, 0.00008, 0.00045, 0.00561, 0.98680, 0.00651, 0.00038, 0.00005, 0.00001, 0.00000, 0.00000, 0.00000, 0.00002],
        [0.00007, 0.00000, 0.00002, 0.00002, 0.00010, 0.00052, 0.00871, 0.97699, 0.01272, 0.00056, 0.00017, 0.00003, 0.00002, 0.00000, 0.00000, 0.00007],
        [0.00003, 0.00003, 0.00003, 0.00003, 0.00003, 0.00061, 0.01505, 0.95787, 0.02481, 0.00105, 0.00017, 0.00017, 0.00003, 0.00003, 0.00003, 0.00003],
        [0.00004, 0.00025, 0.00045, 0.00025, 0.00025, 0.00250, 0.05303, 0.92697, 0.01477, 0.00025, 0.00025, 0.00025, 0.00004, 0.00004, 0.00004, 0.00065],
        [0.00044, 0.00044, 0.00044, 0.00044, 0.00044, 0.00931, 0.18661, 0.74512, 0.04477, 0.00044, 0.00488, 0.00488, 0.00044, 0.00044, 0.00044, 0.00044],
    ],
    [
        [0.00405, 0.00562, 0.00812, 0.04001, 0.02352, 0.02865, 0.03272, 0.77956, 0.04417, 0.01572, 0.00654, 0.00313, 0.00245, 0.00153, 0.00063, 0.00359],
        [0.03156, 0.00640, 0.00836, 0.01343, 0.01115, 0.01334, 0.05557, 0.61040, 0.18255, 0.03553, 0.01508, 0.00448, 0.00321, 0.00384, 0.00083, 0.00426],
        [0.03607, 0.00356, 0.00387, 0.00664, 0.00507, 0.00805, 0.03722, 0.46509, 0.32101, 0.06441, 0.02934, 0.00987, 0.00372, 0.00293, 0.00090, 0.00225],
        [0.03884, 0.00193, 0.00298, 0.00403, 0.00445, 0.00717, 0.05352, 0.45535, 0.27981, 0.08624, 0.03968, 0.01829, 0.00361, 0.00172, 0.00025, 0.00214],
        [0.04281, 0.00291, 0.00338, 0.00349, 0.00384, 0.00789, 0.03472, 0.32256, 0.27017, 0.17326, 0.07554, 0.02581, 0.01598, 0.01101, 0.00222, 0.00442],
        [0.04014, 0.00015, 0.00160, 0.00378, 0.00378, 0.00524, 0.07068, 0.35137, 0.19648, 0.13685, 0.07286, 0.05468, 0.02996, 0.01251, 0.00451, 0.01542],
    ],
    [
        [0.00717, 0.00334, 0.00473, 0.03279, 0.02353, 0.01976, 0.01331, 0.88603, 0.00471, 0.00116, 0.00047, 0.00047, 0.00036, 0.00070, 0.00017, 0.00131],
        [0.02269, 0.00491, 0.00543, 0.00847, 0.00905, 0.01616, 0.01774, 0.90281, 0.00922, 0.00147, 0.00048, 0.00030, 0.00007, 0.00030, 0.00019, 0.00071],
        [0.03473, 0.00347, 0.00531, 0.00692, 0.00887, 0.01175, 0.01945, 0.88749, 0.01669, 0.00140, 0.00083, 0.00071, 0.00025, 0.00025, 0.00025, 0.00163],
        [0.03962, 0.00394, 0.00582, 0.00676, 0.00488, 0.01896, 0.02460, 0.86669, 0.02366, 0.00113, 0.00113, 0.00113, 0.00019, 0.00113, 0.00019, 0.00019],
        [0.07771, 0.00240, 0.00458, 0.00458, 0.00568, 0.01004, 0.05043, 0.81009, 0.02314, 0.00131, 0.00240, 0.00240, 0.00131, 0.00131, 0.00022, 0.00240],
        [0.09856, 0.00240, 0.00240, 0.00240, 0.02644, 0.00240, 0.17067, 0.63942, 0.03846, 0.00240, 0.00240, 0.00240, 0.00240, 0.00240, 0.00240, 0.00240],
    ],
];
const FLOOR: [f64; 3] = [0.003, 0.02, 0.003];
const WEIGHT: [f64; 3] = [0.7, 0.4, 0.6];
const PART_WEIGHT: f64 = 0.3;
/// a longer allele is spanned by even fewer reads than its length explains, per base ...
const SPAN_LOSS: f64 = 0.1;
/// ... and shows up more often among the reads that lost their phase
const PHASE_LOSS: f64 = 0.1;
const PRIOR: f64 = 0.01; // of another length than the reference, for 10 bases
const PRIOR_GROWTH: f64 = 0.3; // per further base (log)

fn up(b: u8) -> u8 {
    b.to_ascii_uppercase()
}

fn mismatches(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).filter(|(x, y)| up(**x) != up(**y)).count()
}

/// the runs of `rf` (0-based at `off`) that start in [start, end) and whose flanks tell the place
pub fn tracts(rf: &[u8], off: u64, start: u64, end: u64) -> Vec<Tract> {
    let (n, mut i, mut out) = (rf.len(), 0, vec![]);
    while i < n {
        let b = up(rf[i]);
        let j = (i..n).find(|&k| up(rf[k]) != b).unwrap_or(n);
        if b != b'N' && (MIN_RUN..=MAX_RUN).contains(&(j - i)) && i >= FLANK && j + FLANK <= n {
            let (lo, hi) = (i.saturating_sub(REACH), (j + REACH).min(n));
            // a flank misleads only where it fits again right next to another run of four and more
            let unique = |a: usize, run: &dyn Fn(usize) -> usize, next: usize| {
                (lo..=hi - FLANK).all(|k| {
                    let r = run(k);
                    k == a || r < lo || r > hi - 4 || up(rf[k + next]) == b || mismatches(&rf[k..k + FLANK], &rf[a..a + FLANK]) > 1 || rf[r..r + 4].iter().any(|x| up(*x) != b)
                })
            };
            let p = off + i as u64;
            if p >= start && p < end && unique(i - FLANK, &|k| k + FLANK, FLANK - 1) && unique(j, &|k| k.wrapping_sub(4), 0) {
                out.push(Tract { start: p, end: off + j as u64, base: b });
            }
        }
        i = j;
    }
    out
}

fn look(r: &Read, base: u8, left: &[u8], right: &[u8]) -> Option<(Kind, usize)> {
    let q = &r.seq;
    let reverse = r.flags & 0x10 != 0;
    let mut best: Option<(Kind, usize)> = None;
    let mut i = 0;
    while i < q.len() {
        if up(q[i]) != base {
            i += 1;
            continue;
        }
        let j = (i..q.len()).find(|&k| up(q[k]) != base).unwrap_or(q.len());
        if j - i >= 4 {
            // a flank fits, does not fit, or is too short to tell
            let l = if i >= FLANK { Some(mismatches(&q[i - FLANK..i], left) <= 1) } else { (i >= 3).then_some(false) };
            let h = if j + FLANK <= q.len() { Some(mismatches(&q[j..j + FLANK], right) <= 1) } else { (q.len() - j >= 3).then_some(false) };
            let seen = match (l, h) {
                (Some(true), Some(true)) => return Some((Kind::Both, j - i)),
                (Some(true), Some(false)) => Some(if reverse { Kind::After } else { Kind::Before }),
                (Some(false), Some(true)) => Some(if reverse { Kind::Before } else { Kind::After }),
                (Some(true), None) | (None, Some(true)) => Some(Kind::Part),
                _ => None,
            };
            if let Some(k) = seen {
                if best.is_none() || (best.unwrap().0 == Kind::Part && k != Kind::Part) {
                    best = Some((k, j - i));
                }
            }
        }
        i = j;
    }
    best
}

/// run lengths of one tract, one per fragment
pub fn observe(reads: &[&Read], t: &Tract, rf: &[u8], off: u64) -> BTreeMap<(Kind, usize), u32> {
    let (s, e) = ((t.start - off) as usize, (t.end - off) as usize);
    let (left, right) = (&rf[s - FLANK..s], &rf[e..e + FLANK]);
    let mut by: HashMap<&[u8], Vec<(Kind, usize)>> = HashMap::new();
    for r in reads {
        if let Some(x) = look(r, t.base, left, right) {
            if matches!(x.0, Kind::Both) || e - s >= ONE_FLANK_MIN {
                by.entry(&r.name).or_default().push(x);
            }
        }
    }
    let mut out = BTreeMap::new();
    for v in by.values() {
        // the better one of two mates; two equally good mates that disagree say nothing
        let kind = v.iter().map(|x| x.0).min().unwrap();
        let w: Vec<usize> = v.iter().filter(|x| x.0 == kind).map(|x| x.1).collect();
        if kind == Kind::Part || w.iter().all(|x| *x == w[0]) {
            *out.entry((kind, *w.iter().max().unwrap())).or_insert(0) += 1;
        }
    }
    out
}

/// How much more often reads of this sample slip than those of the PCR-free genomes behind `SEEN`
/// (1 = as often): the reads off the main length in the runs of 10 to 15 bases with one clear length.
/// Library preparation with PCR raises it several times.
pub fn slippage<'a>(all: impl Iterator<Item = &'a BTreeMap<(Kind, usize), u32>>) -> f64 {
    let (mut off, mut expected) = (0.0, 0.0);
    for seen in all {
        let both: Vec<(usize, u32)> = seen.iter().filter(|x| x.0 .0 == Kind::Both).map(|(k, &n)| (k.1, n)).collect();
        let n: u32 = both.iter().map(|x| x.1).sum();
        let Some(&(main, m)) = both.iter().max_by_key(|x| x.1) else { continue };
        if n >= 10 && (10..16).contains(&main) && m as f64 >= 0.75 * n as f64 {
            off += both.iter().filter(|x| x.0.abs_diff(main) == 1).map(|x| x.1).sum::<u32>() as f64;
            let row = &SEEN[0][if main < 12 { 0 } else { 1 }];
            expected += n as f64 * (row[6] + row[8]);
        }
    }
    // two reads of the usual kind keep a sample with few runs near 1
    ((off + 2.0) / (expected + 2.0)).clamp(1.0, 30.0)
}

fn likelihood(kind: Kind, seen: usize, true_len: usize, slip: f64) -> f64 {
    let bin = if true_len < 12 { 0 } else { ((true_len - 8) / 4).min(5) };
    let d = seen as i64 - true_len as i64;
    let p = SEEN[kind as usize][bin][(d.clamp(-7, 8) + 7) as usize];
    // more slippage: the lengths next to the true one, at the cost of the true one
    let row = &SEEN[kind as usize][bin];
    let near = row[6] + row[8];
    let more = (near * slip).min(near.max(0.4));
    let p = match d {
        -1 | 1 => p * more / near,
        0 => p - (more - near),
        // two steps are two slips
        -2 | 2 => p + (more - near) * more * 0.25,
        _ => p,
    };
    // the outer classes hold many lengths
    let p = if d <= -7 { p / (true_len as f64 - 7.0).max(3.0) } else if d >= 8 { p * 0.3 } else { p };
    p + FLOOR[kind as usize]
}

/// genotype of one run from what the reads show, or nothing when no read shows its length
pub fn genotype(seen: &BTreeMap<(Kind, usize), u32>, ref_len: usize, read_len: usize, slip: f64) -> Option<Genotype> {
    let obs: Vec<(Kind, usize, f64)> = seen.iter().filter(|x| x.0 .0 != Kind::Part).map(|(k, &n)| (k.0, k.1, n as f64)).collect();
    let parts: Vec<(usize, f64)> = seen.iter().filter(|x| x.0 .0 == Kind::Part).map(|(k, &n)| (k.1, n as f64)).collect();
    if obs.is_empty() {
        return None;
    }
    // candidates: the lengths seen; reads that lost their phase show up to two bases too many
    let mut weight: BTreeMap<usize, f64> = BTreeMap::new();
    for &(k, l, n) in &obs {
        for d in 0..=if k == Kind::Before { 2 } else { 0 } {
            if l >= 4 + d {
                *weight.entry(l - d).or_insert(0.0) += if k == Kind::Before { 0.4 * n } else { n };
            }
        }
    }
    let longest = parts.iter().map(|x| x.0).max().unwrap_or(0);
    if weight.keys().next_back().is_none_or(|&l| longest > l + 1) {
        weight.insert(longest, f64::MAX);
    }
    let mut by_weight: Vec<(usize, f64)> = weight.into_iter().collect();
    by_weight.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap().then(a.0.cmp(&b.0)));
    by_weight.truncate(16);
    let mut cand: Vec<usize> = by_weight.into_iter().map(|x| x.0).chain([ref_len]).collect();
    cand.sort();
    cand.dedup();
    let changed = (PRIOR * (PRIOR_GROWTH * ref_len.saturating_sub(10) as f64).exp()).min(0.5).ln();
    let room = |l: usize| (read_len as f64 - 16.0 - l as f64).max(2.0);
    let at_least = |l: usize, h: usize| if l <= h { 1.0 } else { 0.12 * 0.3f64.powi((l - h).min(6) as i32 - 1) + 1e-3 };
    let mut all: Vec<(f64, usize, usize)> = vec![];
    for (i, &a) in cand.iter().enumerate() {
        for &b in &cand[i..] {
            let mut ll = ((a != ref_len) as u32 + (b != ref_len && b != a) as u32) as f64 * changed;
            if a == b && a != ref_len {
                ll += 0.5f64.ln();
            }
            let (more, gap) = (room(b) / room(a), (b - a) as f64);
            let w_span = 1.0 / (1.0 + more * (-SPAN_LOSS * gap).exp());
            let w_phase = 1.0 / (1.0 + more * (PHASE_LOSS * gap).exp());
            for &(k, l, n) in &obs {
                let w = if k == Kind::Before { w_phase } else { w_span };
                ll += WEIGHT[k as usize] * n * (w * likelihood(k, l, a, slip) + (1.0 - w) * likelihood(k, l, b, slip)).ln();
            }
            for &(l, n) in parts.iter().filter(|x| x.0 > a + 1) {
                ll += PART_WEIGHT * n * (0.5 * at_least(l, a) + 0.5 * at_least(l, b)).ln();
            }
            all.push((ll, a, b));
        }
    }
    all.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap().then((x.1, x.2).cmp(&(y.1, y.2))));
    let (best, a, b) = all[0];
    let phred = |x: f64| (best - x) * 10.0 / std::f64::consts::LN_10;
    let reference = all.iter().find(|g| g.1 == ref_len && g.2 == ref_len).unwrap().0;
    // each read counts for the nearer length
    let mut support = [0, 0];
    for (&(k, l), &n) in seen {
        if k != Kind::Part {
            support[(likelihood(k, l, b, slip) > likelihood(k, l, a, slip)) as usize] += n;
        }
    }
    Some(Genotype { len: [a, b], qual: phred(reference), gq: all.get(1).map_or(99.0, |g| phred(g.0)).min(99.0), second: all.get(1).map(|g| [g.1, g.2]), support, reads: support[0] + support[1] })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seen(v: &[(Kind, usize, u32)]) -> BTreeMap<(Kind, usize), u32> {
        v.iter().map(|x| ((x.0, x.1), x.2)).collect()
    }

    #[test]
    fn finds_runs_with_unique_flanks() {
        let rf = format!("GATCCAGTACGCATCGA{}GAGACTGCAGTCACGTAGGCTAGCATGCA", "T".repeat(12));
        let t = tracts(rf.as_bytes(), 100, 0, 1000);
        assert_eq!(t, [Tract { start: 117, end: 129, base: b'T' }]);
        // two runs with the same flanks: a read cannot tell which one it shows
        let twice = format!("{0}{1}{0}", "GATCCAGTACGCATCGA", "T".repeat(12)).repeat(2);
        assert!(tracts(twice.as_bytes(), 0, 0, 1000).is_empty());
    }

    #[test]
    fn reads_show_their_run_and_which_flank_they_lost() {
        let (l, r) = ("CCAGTACAGGCATGAAGC", "GAGACGGAGTCTCGCTC");
        let mk = |k: usize, right: &str, flags: u16| Read {
            name: b"r".to_vec(), flags, tid: 0, start: 0, end: 60, mapq: 60, cigar: vec![], mate_tid: 0, mate_start: -1, tlen: 0,
            seq: format!("{l}{}{right}", "T".repeat(k)).into_bytes(), qual: vec![], nm: None, sa: None,
        };
        let see = |x: &Read| look(x, b'T', &l.as_bytes()[8..], &r.as_bytes()[..10]);
        assert_eq!(see(&mk(18, r, 0)), Some((Kind::Both, 18)));
        assert_eq!(see(&mk(25, "GGTGTGGGTGGCC", 0)), Some((Kind::Before, 25)));
        assert_eq!(see(&mk(25, "GGTGTGGGTGGCC", 0x10)), Some((Kind::After, 25)));
        assert_eq!(see(&mk(15, "", 0)), Some((Kind::Part, 15)));
    }

    #[test]
    fn one_long_read_among_short_ones_is_heterozygous() {
        use Kind::*;
        let g = |v: &[(Kind, usize, u32)], r| genotype(&seen(v), r, 150, 1.0).unwrap().len;
        assert_eq!(g(&[(Both, 18, 7), (Both, 28, 2)], 18), [18, 28]);
        assert_eq!(g(&[(Both, 17, 20)], 18), [17, 17]);
        assert_eq!(g(&[(Both, 17, 20), (Both, 16, 1)], 17), [17, 17]);
        // reads that slip often are no second allele
        let v = seen(&[(Both, 17, 16), (Both, 16, 5)]);
        assert_eq!(genotype(&v, 17, 150, 1.0).unwrap().len, [16, 17]);
        assert_eq!(genotype(&v, 17, 150, 12.0).unwrap().len, [17, 17]);
        let clean = seen(&[(Both, 12, 30)]);
        let slipped = seen(&[(Both, 12, 25), (Both, 11, 4), (Both, 13, 1)]);
        assert_eq!(slippage([clean.clone(), clean.clone()].iter()), 1.0);
        assert!(slippage([slipped.clone(), slipped].iter()) > 3.0);
        // the long allele only in reads that lost their phase
        let h = g(&[(Both, 26, 4), (Before, 26, 3), (Before, 27, 3), (Before, 37, 4), (Before, 38, 3), (Before, 39, 3)], 36);
        assert_eq!(h[0], 26);
        assert!((36..=38).contains(&h[1]), "{h:?}");
        assert!(genotype(&seen(&[(Part, 12, 5)]), 18, 150, 1.0).is_none());
    }
}
