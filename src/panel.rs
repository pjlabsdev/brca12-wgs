//! Repeat regions that are longer than a read, genotyped with known haplotypes.
//!
//! chr17:43100501-43100710 (BRCA1 intron) is a stretch of TATATAAC / TATATATGTTA units with many
//! runs of TA of different length: 98 different sequences on 204 HPRC chromosomes. A read spans it
//! almost never and fits several places of it, so candidates taken from alignments are mostly
//! wrong. Here every fragment is scored by the pair-HMM against the known sequences of the region,
//! the most likely pair is taken, and it is refined by adding or removing one TA unit at a time as
//! long as the reads ask for it. `BRCA12_PANEL=0` switches the step off. Research use only.
use crate::reads::Read;
use std::collections::BTreeMap;

pub struct Region {
    pub chrom: &'static str,
    pub start: u64, // 0-based
    pub end: u64,
    /// sequence and count per line, the reference included
    pub haplotypes: &'static str,
}

pub const REGIONS: [Region; 1] =
    [Region { chrom: "chr17", start: 43_100_500, end: 43_100_710, haplotypes: include_str!("../assets/brca1_repeat_haplotypes.tsv") }];

const FLANK: u64 = 250;
const MISMAP: f64 = 8.0; // log10: one fragment argues at most this much
const STEP: f64 = 2.0; // log10 a new length has to gain over the known sequence
const WORST: f64 = 15.0; // log10 per read: below, the read comes from another place
const MAX_STEPS: usize = 10;

pub struct Genotype {
    pub alleles: [Vec<u8>; 2],
    pub qual: f64,
    pub gq: f64,
    pub second: Option<[usize; 2]>, // lengths of the second best pair
    pub support: [u32; 2],
    pub reads: u32,
}

type Hmm = fn(&[u8], &[u8], &[&[u8]]) -> Vec<f64>;

/// likelihood of each fragment (rows) for each sequence (columns)
fn score(frag: &[Vec<&Read>], seqs: &[Vec<u8>], left: &[u8], right: &[u8], hmm: Hmm) -> Vec<Vec<f64>> {
    use rayon::prelude::*;
    let full: Vec<Vec<u8>> = seqs.iter().map(|s| [left, s, right].concat()).collect();
    let refs: Vec<&[u8]> = full.iter().map(|x| &x[..]).collect();
    frag.par_iter()
        .map(|v| {
            let mut sum = vec![0.0; seqs.len()];
            for r in v {
                for (s, x) in sum.iter_mut().zip(hmm(&r.seq, &r.qual, &refs)) {
                    *s += x;
                }
            }
            // the HMM spreads the start of a read over the sequence: a long one is not less likely
            sum.iter().zip(&full).map(|(s, f)| s + v.len() as f64 * (f.len() as f64).log10()).collect()
        })
        .collect()
}

fn pair(l: &[Vec<f64>], a: usize, b: usize, len: &[usize]) -> f64 {
    // a longer allele gives more reads
    let total = (len[a] + len[b]) as f64;
    l.iter().map(|v| ((10f64.powf(v[a]) + 10f64.powf(v[b])) / total).log10()).sum()
}

/// bring every fragment to its best sequence = 0, at most MISMAP below
fn capped(raw: &[Vec<f64>]) -> Vec<Vec<f64>> {
    raw.iter()
        .map(|v| {
            let mx = v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            v.iter().map(|x| (x - mx).max(-MISMAP)).collect()
        })
        .collect()
}

/// the sequence with one step more or less in each of its repeats
fn neighbours(s: &[u8]) -> Vec<Vec<u8>> {
    let mut out = vec![];
    let mut i = 0;
    while i + 4 <= s.len() {
        let mut j = i + 2;
        while j < s.len() && s[j] == s[j - 2] {
            j += 1;
        }
        if j - i >= 4 && s[i] != s[i + 1] {
            out.push([&s[..i], &s[i..i + 2], &s[i..]].concat());
            out.push([&s[..i], &s[i + 2..]].concat());
            i = j - 1;
        } else {
            i += 1;
        }
    }
    // a whole unit (from one AAC or GTT to the next) more or less
    let cuts: Vec<usize> = (3..=s.len()).filter(|&k| s[k - 3..k] == *b"AAC" || s[k - 3..k] == *b"GTT").collect();
    for w in cuts.windows(2) {
        out.push([&s[..w[1]], &s[w[0]..]].concat());
        out.push([&s[..w[0]], &s[w[1]..]].concat());
    }
    out
}

pub fn genotype(rg: &Region, rs: &[&Read], rf: &[u8], off: u64, hmm: Hmm) -> Option<Genotype> {
    if rg.start < off + FLANK || rg.end + FLANK > off + rf.len() as u64 {
        return None;
    }
    let part = |a: u64, b: u64| -> Vec<u8> { rf[(a - off) as usize..(b - off) as usize].iter().map(|x| x.to_ascii_uppercase()).collect() };
    let (left, right, reference) = (part(rg.start - FLANK, rg.start), part(rg.end, rg.end + FLANK), part(rg.start, rg.end));
    let mut by: BTreeMap<&[u8], Vec<&Read>> = BTreeMap::new();
    for r in rs.iter().filter(|r| r.start < rg.end && r.end > rg.start && r.start >= rg.start - FLANK && r.end <= rg.end + FLANK) {
        by.entry(&r.name).or_default().push(r);
    }
    let mut frag: Vec<Vec<&Read>> = by.into_values().collect();
    if frag.len() < 8 {
        return None;
    }
    let mut seqs: Vec<Vec<u8>> = vec![];
    let mut count: Vec<f64> = vec![];
    let custom = std::env::var("BRCA12_PANEL_FILE").ok().and_then(|p| std::fs::read_to_string(p).ok());
    for l in custom.as_deref().unwrap_or(rg.haplotypes).lines() {
        let (s, n) = l.split_once('\t')?;
        seqs.push(s.as_bytes().to_vec());
        count.push(n.parse().ok()?);
    }
    if !seqs.contains(&reference) {
        return None;
    }
    let total: f64 = count.iter().sum::<f64>() + seqs.len() as f64;
    let mut prior: Vec<f64> = count.iter().map(|n| ((n + 0.5) / total).log10()).collect();
    let mut raw = score(&frag, &seqs, &left, &right, hmm);
    let best = |raw: &[Vec<f64>], seqs: &[Vec<u8>], prior: &[f64]| {
        let l = capped(raw);
        let len: Vec<usize> = seqs.iter().map(|s| s.len() + 150).collect();
        let mut all: Vec<(f64, usize, usize)> = vec![];
        for a in 0..seqs.len() {
            for b in a..seqs.len() {
                all.push((pair(&l, a, b, &len) + prior[a] + prior[b] + if a == b { 0.0 } else { 2f64.log10() }, a, b));
            }
        }
        all.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap());
        all
    };
    // reads of other TA repeats of the genome fit none of the known sequences
    let fits = |v: &[f64], f: &[&Read]| v.iter().cloned().fold(f64::NEG_INFINITY, f64::max) > -WORST * f.len() as f64;
    let keep: Vec<bool> = raw.iter().zip(&frag).map(|(v, f)| fits(v, f)).collect();
    let mut k = keep.iter();
    raw.retain(|_| *k.next().unwrap());
    let mut k = keep.iter();
    frag.retain(|_| *k.next().unwrap());
    if frag.len() < 8 {
        return None;
    }
    let mut all = best(&raw, &seqs, &prior);
    for _ in 0..MAX_STEPS {
        let mut new: Vec<(Vec<u8>, f64)> = vec![];
        for k in [all[0].1, all[0].2] {
            for s in neighbours(&seqs[k]) {
                if !seqs.contains(&s) && !new.iter().any(|x| x.0 == s) {
                    new.push((s, prior[k] - STEP));
                }
            }
        }
        if new.is_empty() {
            break;
        }
        let add: Vec<Vec<u8>> = new.iter().map(|x| x.0.clone()).collect();
        for (row, more) in raw.iter_mut().zip(score(&frag, &add, &left, &right, hmm)) {
            row.extend(more);
        }
        let old = (all[0].1, all[0].2);
        seqs.extend(add);
        prior.extend(new.iter().map(|x| x.1));
        all = best(&raw, &seqs, &prior);
        // a better sequence moves the zero of its fragments: compare on the new scale
        if all[0].0 <= all.iter().find(|g| (g.1, g.2) == old).unwrap().0 + 0.05 {
            break;
        }
    }
    let (top, a, b) = all[0];
    let r = seqs.iter().position(|s| *s == reference).unwrap();
    let reference = all.iter().find(|g| g.1 == r && g.2 == r).unwrap().0;
    let l = capped(&raw);
    let mut support = [0, 0];
    for v in &l {
        support[(v[b] > v[a]) as usize] += 1;
    }
    Some(Genotype {
        alleles: [seqs[a].clone(), seqs[b].clone()],
        qual: 10.0 * (top - reference),
        gq: (10.0 * (top - all[1].0)).min(99.0),
        second: Some([seqs[all[1].1].len(), seqs[all[1].2].len()]),
        support,
        reads: frag.len() as u32,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_sequences_hold_the_reference_and_only_bases() {
        for rg in &REGIONS {
            let v: Vec<(&str, u32)> = rg.haplotypes.lines().map(|l| l.split_once('\t').unwrap()).map(|(s, n)| (s, n.parse().unwrap())).collect();
            assert!(v.iter().all(|x| x.0.bytes().all(|b| b"ACGT".contains(&b))));
            assert!(v.iter().any(|x| x.0.len() as u64 == rg.end - rg.start));
        }
    }

    #[test]
    fn neighbours_change_one_repeat_step() {
        let n = neighbours(b"GCTATATAGC");
        assert!(n.contains(&b"GCTATATATAGC".to_vec()) && n.contains(&b"GCTATAGC".to_vec()));
        assert!(neighbours(b"GATCGTAC").is_empty());
        // a whole unit
        assert!(neighbours(b"CAACATGAACG").contains(&b"CAACATGAACATGAACG".to_vec()));
    }

    #[test]
    fn a_length_outside_the_list_is_found_and_foreign_reads_are_ignored() {
        let mut rng = 7u32;
        let mut random = |n: usize| -> Vec<u8> { (0..n).map(|_| { rng = rng.wrapping_mul(1664525).wrapping_add(1013904223); b"ACGT"[(rng >> 24) as usize % 4] }).collect() };
        let (left, right) = (random(300), random(300));
        let allele = |k: usize| [b"GC".to_vec(), b"TA".repeat(k), b"GC".to_vec()].concat();
        let list: &'static str = Box::leak(format!("{}\t10\n{}\t5\n", String::from_utf8(allele(10)).unwrap(), String::from_utf8(allele(20)).unwrap()).into_boxed_str());
        let rg = Region { chrom: "x", start: 300, end: 324, haplotypes: list };
        let rf = [&left[..], &allele(10), &right].concat();
        let mut reads = vec![];
        for (h, k) in [10, 18].into_iter().enumerate() {
            let s = [&left[..], &allele(k), &right].concat();
            for i in 0..12 {
                let a = 210 + 7 * i;
                reads.push(Read { name: format!("{h}-{i}").into_bytes(), flags: 0, tid: 0, start: a as u64, end: a as u64 + 120, mapq: 60, cigar: vec![], mate_tid: 0, mate_start: -1, tlen: 0, seq: s[a..a + 120].to_vec(), qual: vec![37; 120], nm: None, sa: None });
            }
        }
        for i in 0..6 {
            reads.push(Read { name: format!("foreign{i}").into_bytes(), seq: random(120), ..reads[0].clone() });
        }
        let g = genotype(&rg, &reads.iter().collect::<Vec<_>>(), &rf, 0, crate::caller::pair_hmm_all).unwrap();
        let mut len = g.alleles.map(|x| x.len());
        len.sort();
        assert_eq!((len, g.reads), ([24, 40], 24));
    }
}
