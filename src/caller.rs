//! Small-variant caller for the BRCA1/BRCA2 regions (SNVs and indels), built like the core of GATK
//! HaplotypeCaller without de-novo assembly. Research use only.
//!
//! 1. Reads: MAPQ >= 20; secondary, duplicate and QC-fail records skipped. Clipped as GATK and 1.1:
//!    bases past the fragment end (adapter), low-quality ends (< Q10), poly-G read-through tails.
//!    Where two mates of a fragment overlap and disagree, both bases get quality 0.
//! 2. Candidates from the alignments: mismatches with base quality >= 10, insertions and deletions
//!    (left-normalised), kept with >= 2 supporting fragments; candidates closer than 40 bp form a
//!    cluster (at most the 5 best supported), and every combination of non-overlapping candidates
//!    of a cluster is a haplotype.
//! 3. Every read over a cluster is aligned to every haplotype with a pair-HMM (global in the read,
//!    local in the haplotype): base qualities as error rates (below Q18 counted as Q6, capped at
//!    MAPQ, as GATK), gap open from GATK's CONSERVATIVE PCR indel model (Q40, lower in repeats of the
//!    read), gap continuation Q10; soft clips of 20 or more bases are uninformative.
//! 4. An allele supported only by reads of one strand while reads of the other strand cover it
//!    against it (Fisher > Q20) is an artifact (homopolymer phasing errors); its haplotypes go.
//! 5. Overlapping alleles form a site; per site the read likelihoods are marginalised over the
//!    haplotypes (best haplotype with the allele, without it), as GATK, and the diploid genotypes are
//!    scored with GATK's priors (heterozygosity 0.001 SNV, 1.25e-4 indel). QUAL = phred
//!    P(0/0 | reads); called when QUAL >= 30 and the best genotype is not 0/0; two different alleles
//!    at one site give one record with genotype 1/2.
//! 6. Filters as GATK hard filters: QD < 2, FS > 60 (SNV) / > 200 (indel); SB: heterozygous SNV
//!    with SOR > 3 and alt reads < 30 % (strand-specific error next to poly-A/T runs).
use crate::assemble;
use crate::reads::{self, Op, Read};
use rayon::prelude::*;
use std::collections::HashMap;
use std::io;

#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Allele {
    pub pos: u64, // 0-based position of the first REF base (VCF POS - 1)
    pub r#ref: Vec<u8>,
    pub alt: Vec<u8>,
}

#[derive(Clone, Debug)]
pub struct Call {
    pub chrom: String,
    pub allele: Allele,
    pub alt2: Option<Vec<u8>>, // second ALT of a multi-allelic record (genotype 1/2)
    pub filter: String,
    pub fs: f64,
    pub sor: f64,
    pub qual: f64,
    pub gt: (u8, u8),
    pub gq: u32,
    pub ad: (u32, u32),
    pub dp: u32,
    pub pl: [u32; 3],
}

pub struct Params {
    pub min_mapq: u8,
    pub min_base_q: u8,
    pub min_support: u32,
    pub call_qual: f64,
    pub het_snv: f64,
    pub het_indel: f64,
    pub flank: usize,
    pub low_base_q: u8,
    pub long_clip: u32,
    pub assemble: bool,          // local de-novo assembly of every cluster window
    pub max_haplotypes: usize,   // haplotypes per cluster at most (combinations first)          // soft clips of at least this length are uninformative          // base qualities below this count as Q6 in the pair-HMM (GATK: 18)
    pub strand_support_min: u32, // one-strand allele: at least this many supporting reads,
    pub strand_other_min: u32,   // at least this many reads of the other strand against it,
    pub strand_fs: f64,          // and Fisher strand test above this (phred)
    pub strand_fs_two_alleles: f64, // the same test for one allele of a 1/2 genotype (p < 0.05)
    pub stutter_tract: usize,    // indel sites in repeat tracts of at least this length (bp)
    pub stutter_cap: f64,        // get per-read evidence capped at this (log10)
}

pub const DEFAULT: Params =
    Params { min_mapq: 20, min_base_q: 10, min_support: 2, call_qual: 30.0, het_snv: 1e-3, het_indel: 1.25e-4, flank: 150,
             low_base_q: 18, long_clip: 20, assemble: true, max_haplotypes: 64, strand_support_min: 4, strand_other_min: 8, strand_fs: 20.0, strand_fs_two_alleles: 13.0, stutter_tract: 10, stutter_cap: 2.0 };

fn usable(r: &Read, p: &Params) -> bool {
    r.flags & 0x704 == 0 && r.mapq >= p.min_mapq && !r.seq.is_empty() && !r.cigar.is_empty()
}

/// left-normalise an indel (VCF style, with anchor base) against the reference `rf` (0-based at `off`)
fn normalise(mut a: Allele, rf: &[u8], off: u64) -> Allele {
    loop {
        // trim a common last base
        if a.r#ref.len() > 1 && a.alt.len() > 1 && a.r#ref.last() == a.alt.last() {
            a.r#ref.pop();
            a.alt.pop();
            continue;
        }
        // shift left when the last bases are equal and one allele would become empty
        if a.r#ref.last() == a.alt.last() && (a.r#ref.len() == 1 || a.alt.len() == 1) && a.pos > off {
            let prev = rf[(a.pos - 1 - off) as usize];
            a.pos -= 1;
            a.r#ref.pop();
            a.alt.pop();
            a.r#ref.insert(0, prev);
            a.alt.insert(0, prev);
            continue;
        }
        break;
    }
    // trim common leading bases beyond the anchor
    while a.r#ref.len() > 1 && a.alt.len() > 1 && a.r#ref[0] == a.alt[0] && a.r#ref[1] == a.alt[1] {
        a.r#ref.remove(0);
        a.alt.remove(0);
        a.pos += 1;
    }
    a
}

/// candidate alleles with the number of supporting fragments
fn candidates(reads: &[Read], rf: &[u8], off: u64, p: &Params) -> HashMap<Allele, (u32, Vec<Vec<u8>>)> {
    let mut out: HashMap<Allele, (u32, Vec<Vec<u8>>)> = HashMap::new();
    for r in reads {
        let mut events: Vec<Allele> = vec![];
        let (mut rp, mut qp) = (r.start, 0usize);
        for &(op, len) in &r.cigar {
            let len = len as usize;
            match op {
                Op::Match => {
                    for k in 0..len {
                        let ri = rp + k as u64;
                        if ri < off || (ri - off) as usize >= rf.len() || qp + k >= r.seq.len() {
                            continue;
                        }
                        let (rb, qb) = (rf[(ri - off) as usize].to_ascii_uppercase(), r.seq[qp + k].to_ascii_uppercase());
                        if rb != qb && qb != b'N' && rb != b'N' && r.qual.get(qp + k).copied().unwrap_or(0) >= p.min_base_q {
                            events.push(Allele { pos: ri, r#ref: vec![rb], alt: vec![qb] });
                        }
                    }
                    rp += len as u64;
                    qp += len;
                }
                Op::Ins => {
                    if rp > off && ((rp - off) as usize) <= rf.len() && qp > 0 {
                        let anchor = rf[(rp - 1 - off) as usize].to_ascii_uppercase();
                        let mut alt = vec![anchor];
                        alt.extend(r.seq[qp..(qp + len).min(r.seq.len())].iter().map(|b| b.to_ascii_uppercase()));
                        events.push(normalise(Allele { pos: rp - 1, r#ref: vec![anchor], alt }, rf, off));
                    }
                    qp += len;
                }
                Op::Del => {
                    if rp > off && ((rp - off) as usize + len) <= rf.len() {
                        let s = (rp - 1 - off) as usize;
                        let refb: Vec<u8> = rf[s..s + 1 + len].iter().map(|b| b.to_ascii_uppercase()).collect();
                        events.push(normalise(Allele { pos: rp - 1, r#ref: refb.clone(), alt: vec![refb[0]] }, rf, off));
                    }
                    rp += len as u64;
                }
                Op::Skip => rp += len as u64,
                Op::SoftClip => qp += len,
                _ => {}
            }
        }
        for e in events {
            let ent = out.entry(e).or_insert((0, vec![]));
            if !ent.1.iter().any(|n| n == &r.name) {
                ent.1.push(r.name.clone());
                ent.0 += 1;
            }
        }
    }
    out.retain(|_, v| v.0 >= p.min_support);
    out
}

/// Insertions of a copy of the sequence next to it (tandem duplications) and deletions of 10 to 100
/// bases that the aligner did not write into the alignment: it cuts off the end of the read there,
/// and the end lies on the reference a few bases back (duplication) or further on (deletion). Returns
/// the alleles and the read ends that show them; reads: 0-based index, end of the read (true: right).
fn clip_candidates(reads: &[Read], rf: &[u8], off: u64) -> (HashMap<Allele, Vec<usize>>, std::collections::HashSet<(usize, bool)>) {
    const REACH: i64 = 100;
    const MIN_SIZE: i64 = 10;
    const MIN_END: usize = 12;
    const MIN_READS: usize = 3;
    let up = |b: u8| b.to_ascii_uppercase();
    let mut found: HashMap<Allele, Vec<(usize, bool)>> = HashMap::new();
    for (n, r) in reads.iter().enumerate() {
        for right in [false, true] {
            let end = if right { r.cigar.last() } else { r.cigar.first() };
            let Some(&(Op::SoftClip, k)) = end else { continue };
            let k = k as usize;
            if k < MIN_END || k >= r.seq.len() {
                continue;
            }
            let (clip, qual) = if right { (&r.seq[r.seq.len() - k..], &r.qual[r.seq.len() - k..]) } else { (&r.seq[..k], &r.qual[..k]) };
            // place of the cut on the reference, and where the end lies without a gap: `d` bases
            // further to the right than it would lie in one piece with the rest of the read
            let cut = (if right { r.end } else { r.start }) as i64 - off as i64;
            let good = qual.iter().filter(|&&q| q >= 18).count();
            if good < MIN_END {
                continue;
            }
            let miss = |d: i64| -> usize {
                let s = if right { cut + d } else { cut - k as i64 + d };
                if s < 0 || s as usize + k > rf.len() {
                    return usize::MAX;
                }
                (0..k).filter(|&i| qual[i] >= 18 && up(clip[i]) != up(rf[s as usize + i])).count()
            };
            let mut best: Vec<(usize, i64)> = (-REACH..=REACH).map(|d| (miss(d), d)).collect();
            best.sort();
            // the end fits this one place and no other
            if best[0].0 * 12 > good || best[1].0 < best[0].0 + 3 || best[0].1.abs() < MIN_SIZE {
                continue;
            }
            let d = best[0].1;
            // the haplotype is the reference up to `a`, then from `b` on
            let (a, b) = if right { (cut, cut + d) } else { (cut + d, cut) };
            if a < 1 || b < 1 || a.max(b) as usize > rf.len() {
                continue;
            }
            let part = |x: i64, y: i64| -> Vec<u8> { rf[x as usize..y as usize].iter().map(|&b| up(b)).collect() };
            let allele = if b < a {
                Allele { pos: off + a as u64 - 1, r#ref: part(a - 1, a), alt: [part(a - 1, a), part(b, a)].concat() }
            } else {
                Allele { pos: off + a as u64 - 1, r#ref: part(a - 1, b), alt: part(a - 1, a) }
            };
            found.entry(normalise(allele, rf, off)).or_default().push((n, right));
        }
    }
    let names = |v: &[(usize, bool)]| v.iter().map(|x| &reads[x.0].name).collect::<std::collections::HashSet<_>>().len();
    found.retain(|_, v| names(v) >= MIN_READS);
    let ends = found.values().flatten().cloned().collect();
    (found.into_iter().map(|(a, v)| (a, v.into_iter().map(|x| x.0).collect())).collect(), ends)
}

/// Read clean-up before calling, as GATK HaplotypeCaller (and brca12-wgs 1.1) do: bases past the
/// fragment end (adapter read-through, from the insert size), low-quality ends (base quality < 10)
/// and soft-clipped poly-G read-through tails of two-colour chemistry (1.1: brca12_clip_polyg.py)
/// are removed from the read.
fn clip_read(r: &mut Read) {
    let n = r.seq.len();
    if n == 0 {
        return;
    }
    let (mut a, mut b) = (0usize, n);
    // query index of a reference position (first query base at or after it)
    let qpos_of = |r: &Read, refpos: u64| -> usize {
        let (mut rp, mut qp) = (r.start, 0usize);
        for &(op, len) in &r.cigar {
            let l = len as u64;
            match op {
                Op::Match => {
                    if refpos < rp + l {
                        return qp + refpos.saturating_sub(rp) as usize;
                    }
                    rp += l;
                    qp += len as usize;
                }
                Op::Ins | Op::SoftClip => qp += len as usize,
                Op::Del | Op::Skip => {
                    if refpos < rp + l {
                        return qp;
                    }
                    rp += l;
                }
                _ => {}
            }
        }
        qp
    };
    // adapter: forward read past mate start + |insert|, reverse read before its mate's start
    if r.flags & 0x1 != 0 && r.flags & 0x8 == 0 && r.mate_tid == r.tid && r.tlen != 0 && r.mate_start >= 0 {
        if r.flags & 0x10 == 0 {
            let frag_end = r.start + r.tlen.unsigned_abs();
            if frag_end < r.end {
                b = b.min(qpos_of(r, frag_end));
            }
        } else {
            let ms = r.mate_start as u64;
            if ms > r.start {
                a = a.max(qpos_of(r, ms));
            }
        }
    }
    // poly-G (C on reverse reads) soft-clipped tail at the sequencing 3' end
    let rev = r.flags & 0x10 != 0;
    if !rev {
        if let Some(&(Op::SoftClip, k)) = r.cigar.last() {
            let k = k as usize;
            let tail = &r.seq[n - k..(n - k + 10).min(n)];
            if k >= 5 && tail.iter().filter(|&&x| x == b'G' || x == b'g').count() as f64 >= 0.8 * tail.len() as f64 {
                b = b.min(n - k);
            }
        }
    } else if let Some(&(Op::SoftClip, k)) = r.cigar.first() {
        let k = k as usize;
        let head = &r.seq[k.saturating_sub(10)..k];
        if k >= 5 && head.iter().filter(|&&x| x == b'C' || x == b'c').count() as f64 >= 0.8 * head.len() as f64 {
            a = a.max(k);
        }
    }
    // low-quality ends
    while a < b && r.qual.get(a).is_some_and(|&q| q < 10) {
        a += 1;
    }
    while b > a && r.qual.get(b - 1).is_some_and(|&q| q < 10) {
        b -= 1;
    }
    if a == 0 && b == n {
        return;
    }
    if a >= b {
        r.seq.clear();
        r.qual.clear();
        r.cigar.clear();
        return;
    }
    // new CIGAR over query bases a..b; the start moves by the reference bases before a
    let mut cig: Vec<(Op, u32)> = vec![];
    let (mut qp, mut rp) = (0usize, r.start);
    let mut new_start = None;
    for &(op, len) in &r.cigar {
        let l = len as usize;
        let (cq, cr) = match op {
            Op::Match => (true, true),
            Op::Ins | Op::SoftClip => (true, false),
            Op::Del | Op::Skip => (false, true),
            _ => (false, false),
        };
        if cq {
            let s0 = qp.max(a);
            let e0 = (qp + l).min(b);
            if e0 > s0 {
                if new_start.is_none() {
                    new_start = Some(rp + if cr { (s0 - qp) as u64 } else { 0 });
                }
                cig.push((op, (e0 - s0) as u32));
            }
            qp += l;
            if cr {
                rp += l as u64;
            }
        } else if cr {
            // a deletion inside the kept part stays, at the edges it goes
            if qp > a && qp < b {
                cig.push((op, len));
            }
            rp += l as u64;
        }
    }
    while matches!(cig.last(), Some((Op::Del | Op::Skip | Op::Ins, _))) {
        cig.pop();
    }
    while matches!(cig.first(), Some((Op::Del | Op::Skip, _))) {
        cig.remove(0);
    }
    let span: u64 = cig.iter().filter(|(o, _)| matches!(o, Op::Match | Op::Del | Op::Skip)).map(|&(_, l)| l as u64).sum();
    r.start = new_start.unwrap_or(r.start);
    r.end = r.start + span;
    r.seq = r.seq[a..b].to_vec();
    r.qual = r.qual[a..b].to_vec();
    r.cigar = cig;
}

/// GATK-style handling of overlapping mates: where both mates of a fragment cover a reference
/// position and their bases disagree, the base quality of both is set to 0 (uninformative).
fn adjust_overlapping_mates(rs: &mut [Read]) {
    let mut by_name: HashMap<Vec<u8>, Vec<usize>> = HashMap::new();
    for (i, r) in rs.iter().enumerate() {
        if r.flags & 0x900 == 0 {
            by_name.entry(r.name.clone()).or_default().push(i);
        }
    }
    let ref_to_query = |r: &Read| -> HashMap<u64, usize> {
        let mut m = HashMap::new();
        let (mut rp, mut qp) = (r.start, 0usize);
        for &(op, len) in &r.cigar {
            let len = len as usize;
            match op {
                Op::Match => {
                    for k in 0..len {
                        m.insert(rp + k as u64, qp + k);
                    }
                    rp += len as u64;
                    qp += len;
                }
                Op::Ins | Op::SoftClip => qp += len,
                Op::Del | Op::Skip => rp += len as u64,
                _ => {}
            }
        }
        m
    };
    for idx in by_name.values().filter(|v| v.len() == 2) {
        let (a, b) = (idx[0], idx[1]);
        if rs[a].tid != rs[b].tid || rs[a].start >= rs[b].end || rs[b].start >= rs[a].end {
            continue;
        }
        let (ma, mb) = (ref_to_query(&rs[a]), ref_to_query(&rs[b]));
        let mut changes: Vec<(usize, usize, usize)> = vec![]; // (which read, query pos, new qual) encoded
        for (pos, &qa) in &ma {
            if let Some(&qb) = mb.get(pos) {
                let (ba, bb) = (rs[a].seq.get(qa).copied(), rs[b].seq.get(qb).copied());
                if ba.is_none() || bb.is_none() {
                    continue;
                }
                if ba != bb {
                    changes.push((a, qa, 0));
                    changes.push((b, qb, 0));
                }
            }
        }
        for (r, q, v) in changes {
            if let Some(x) = rs[r].qual.get_mut(q) {
                *x = v as u8;
            }
        }
    }
}

/// log10 P(read | haplotype) with a pair-HMM (global in the read, local in the haplotype), GATK style
/// GATK's PCR indel error model (CONSERVATIVE, the HaplotypeCaller default): gap-open quality per
/// read position from the tandem repeat around it in the read, Q = max(10, round(41 - e^(L/3pi))),
/// L = repeat units (unit 1-8 bases) capped at 20; Q40 outside repeats, about Q33 in long ones.
fn gap_open_quals(read: &[u8]) -> Vec<f64> {
    let n = read.len();
    let up = |b: u8| b.to_ascii_uppercase();
    (0..n)
        .map(|i| {
            // repeat unit ending at i (backward) with more than one copy, the shortest first
            let mut best: Option<(usize, usize)> = None; // (unit length, copies backward)
            for u in 1..=8usize {
                if i + 1 < u {
                    break;
                }
                let unit = &read[i + 1 - u..=i];
                let mut copies = 1;
                while i + 1 >= u * (copies + 1) && read[i + 1 - u * (copies + 1)..i + 1 - u * copies].iter().zip(unit).all(|(a, b)| up(*a) == up(*b)) {
                    copies += 1;
                }
                if copies > 1 {
                    best = Some((u, copies));
                    break;
                }
            }
            let (u, back) = best.unwrap_or((1, 1));
            let unit = &read[i + 1 - u..=i];
            let mut fwd = 0;
            while i + 1 + u * (fwd + 1) <= n && read[i + 1 + u * fwd..i + 1 + u * (fwd + 1)].iter().zip(unit).all(|(a, b)| up(*a) == up(*b)) {
                fwd += 1;
            }
            let l = ((back + fwd) as f64).min(20.0);
            (41.0 - (l / (3.0 * std::f64::consts::PI)).exp()).round().max(10.0)
        })
        .collect()
}

fn pair_hmm(read: &[u8], qual: &[u8], hap: &[u8]) -> f64 {
    let (n, m) = (read.len(), hap.len());
    if n == 0 || m == 0 {
        return 0.0;
    }
    let gq = gap_open_quals(read);
    let eps = 0.1; // gap continuation Q10
    let gm = 1.0 - eps;
    let init = 2f64.powi(1020) / m as f64;
    let mut pm = vec![0f64; m + 1];
    let mut pi = vec![0f64; m + 1];
    let mut pd = vec![init; m + 1];
    pd[0] = 0.0;
    let (mut cm, mut ci, mut cd) = (vec![0f64; m + 1], vec![0f64; m + 1], vec![0f64; m + 1]);
    let mut prev_delta = 10f64.powf(-gq[0] / 10.0);
    let hap_up: Vec<u8> = hap.iter().map(|b| b.to_ascii_uppercase()).collect();
    for i in 1..=n {
        let q = qual.get(i - 1).copied().unwrap_or(30) as f64;
        let e = 10f64.powf(-q / 10.0).min(0.75); // quality 0 (mates disagree, long clips): uninformative
        let rb = read[i - 1].to_ascii_uppercase();
        let delta = 10f64.powf(-gq[i - 1] / 10.0);
        let mm = 1.0 - 2.0 * prev_delta;
        cm[0] = 0.0;
        ci[0] = 0.0;
        cd[0] = 0.0;
        // the same operations in the same order as cell by cell with indices (bit-identical), but the
        // left neighbours stay in registers and the slices have fixed lengths (no bounds checks)
        let (p_eq, p_ne) = (1.0 - e, e / 3.0);
        let (mut m_left, mut d_left) = (0f64, 0f64);
        let rows = hap_up.iter().zip(pm.windows(2)).zip(pi.windows(2)).zip(pd[..m].iter()).zip(cm[1..].iter_mut()).zip(ci[1..].iter_mut()).zip(cd[1..].iter_mut());
        for ((((((&hb, pmw), piw), &pd_l), cmj), cij), cdj) in rows {
            let prior = if rb == hb || rb == b'N' || hb == b'N' { p_eq } else { p_ne };
            let mv = prior * (pmw[0] * mm + piw[0] * gm + pd_l * gm);
            *cij = pmw[1] * delta + piw[1] * eps;
            let dv = m_left * delta + d_left * eps;
            *cmj = mv;
            *cdj = dv;
            m_left = mv;
            d_left = dv;
        }
        prev_delta = delta;
        std::mem::swap(&mut pm, &mut cm);
        std::mem::swap(&mut pi, &mut ci);
        std::mem::swap(&mut pd, &mut cd);
    }
    let sum: f64 = (1..=m).map(|j| pm[j] + pi[j]).sum();
    sum.log10() - 1020.0 * 2f64.log10()
}

/// pair_hmm of one read against all haplotypes of a cluster. The haplotypes share the reference
/// flanks, so the columns of their common start are computed once (forward), the columns of their
/// common end once (backward: the weight of every state for the rest of the haplotype), and only the
/// part between them per haplotype, four at a time. The sum over all alignments is the same as in
/// `pair_hmm` (test `shared_columns_give_the_same_likelihood`), up to rounding in the last digits.
pub(crate) fn pair_hmm_all(read: &[u8], qual: &[u8], haps: &[&[u8]]) -> Vec<f64> {
    if read.is_empty() || haps.len() < 2 || haps.iter().any(|h| h.is_empty()) {
        return haps.iter().map(|h| pair_hmm(read, qual, h)).collect();
    }
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: the processor has AVX2 (checked)
        return unsafe { pair_hmm_shared_avx2(read, qual, haps) };
    }
    pair_hmm_shared(read, qual, haps)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn pair_hmm_shared_avx2(read: &[u8], qual: &[u8], haps: &[&[u8]]) -> Vec<f64> {
    pair_hmm_shared(read, qual, haps)
}

/// one column of the pair-HMM (all read positions) for L haplotypes with the bases `hb`
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn hmm_column<const L: usize>(
    rd: &[u8], pe: &[f64], pn: &[f64], delta: &[f64], mm: &[f64], init: f64, hb: [u8; L],
    pm: &[[f64; L]], pi: &[[f64; L]], pd: &[[f64; L]], cm: &mut [[f64; L]], ci: &mut [[f64; L]], cd: &mut [[f64; L]],
) {
    let n = rd.len();
    let (pe, pn, delta, mm) = (&pe[..n], &pn[..n], &delta[..n], &mm[..n]);
    let (pm, pi, pd) = (&pm[..n + 1], &pi[..n + 1], &pd[..n + 1]);
    let (cm, ci, cd) = (&mut cm[..n + 1], &mut ci[..n + 1], &mut cd[..n + 1]);
    const EPS: f64 = 0.1; // gap continuation Q10
    const GM: f64 = 1.0 - EPS;
    cm[0] = [0.0; L];
    ci[0] = [0.0; L];
    cd[0] = [init; L];
    for i in 0..n {
        let rb = rd[i];
        let prior: [f64; L] = std::array::from_fn(|k| if rb == hb[k] || rb == b'N' || hb[k] == b'N' { pe[i] } else { pn[i] });
        cm[i + 1] = std::array::from_fn(|k| prior[k] * (pm[i][k] * mm[i] + (pi[i][k] + pd[i][k]) * GM));
        cd[i + 1] = std::array::from_fn(|k| pm[i + 1][k] * delta[i] + pd[i + 1][k] * EPS);
    }
    let mut last = [0f64; L];
    for i in 0..n {
        last = std::array::from_fn(|k| cm[i][k] * delta[i] + last[k] * EPS);
        ci[i + 1] = last;
    }
}

#[inline(always)]
fn pair_hmm_shared(read: &[u8], qual: &[u8], haps: &[&[u8]]) -> Vec<f64> {
    let up = |b: u8| b.to_ascii_uppercase();
    let n = read.len();
    let rd: Vec<u8> = read.iter().map(|&b| up(b)).collect();
    let delta: Vec<f64> = gap_open_quals(read).iter().map(|g| 10f64.powf(-g / 10.0)).collect();
    let mm: Vec<f64> = (0..n).map(|i| 1.0 - 2.0 * delta[i.saturating_sub(1)]).collect();
    let e: Vec<f64> = (0..n).map(|i| 10f64.powf(-(qual.get(i).copied().unwrap_or(30) as f64) / 10.0).min(0.75)).collect();
    let pe: Vec<f64> = e.iter().map(|e| 1.0 - e).collect();
    let pn: Vec<f64> = e.iter().map(|e| e / 3.0).collect();
    // room above for the sum over all starts: a read of a few bases fits hundreds of places fully
    let init = 2f64.powi(1000);
    let shortest = haps.iter().map(|h| h.len()).min().unwrap();
    let h0 = haps[0];
    let pre = (0..shortest).take_while(|&j| haps.iter().all(|h| up(h[j]) == up(h0[j]))).count();
    let suf = (0..shortest - pre).take_while(|&j| haps.iter().all(|h| up(h[h.len() - 1 - j]) == up(h0[h0.len() - 1 - j]))).count();
    // common start
    let z1 = || vec![[0f64; 1]; n + 1];
    let (mut pm, mut pi, mut pd, mut cm, mut ci, mut cd) = (z1(), z1(), z1(), z1(), z1(), z1());
    let mut ended = 0.0; // alignments that end inside the common start
    for &hb in &h0[..pre] {
        hmm_column::<1>(&rd, &pe, &pn, &delta, &mm, init, [up(hb)], &pm, &pi, &pd, &mut cm, &mut ci, &mut cd);
        ended += cm[n][0] + ci[n][0];
        std::mem::swap(&mut pm, &mut cm);
        std::mem::swap(&mut pi, &mut ci);
        std::mem::swap(&mut pd, &mut cd);
    }
    // common end, backward: wm/wi/wd = what a state of the column before contributes to the sum
    let (mut wm, mut wi, mut wd) = (vec![0f64; n + 1], vec![0f64; n + 1], vec![0f64; n + 1]);
    let (mut am, mut ai) = (vec![0f64; n + 2], vec![0f64; n + 2]);
    let mut later = 0.0; // alignments that start behind the current column
    let tail = &h0[h0.len() - suf..];
    for (back, &hb) in tail.iter().rev().enumerate() {
        let hb = up(hb);
        // a start in the column to the right (not the one just before the haplotype's own part)
        if back > 0 {
            later += init * wd[0];
        }
        wm[n] += 1.0;
        wi[n] += 1.0;
        ai[n + 1] = 0.0;
        for i in (0..=n).rev() {
            let d = if i < n { delta[i] } else { 0.0 };
            ai[i] = wi[i] + ai[i + 1] * 0.1;
            am[i] = wm[i] + ai[i + 1] * d;
        }
        for i in 0..=n {
            let (mut m, mut g) = (0.0, 0.0);
            if i < n {
                let prior = if rd[i] == hb || rd[i] == b'N' || hb == b'N' { pe[i] } else { pn[i] };
                m = prior * mm[i] * am[i + 1];
                g = prior * 0.9 * am[i + 1];
            }
            // row 0 is no deletion state: starts are counted separately
            let (dd, de) = if i > 0 { (delta[i - 1] * wd[i], 0.1 * wd[i]) } else { (0.0, 0.0) };
            wm[i] = m + dd;
            wi[i] = g;
            wd[i] = g + de;
        }
    }
    let mut out = Vec::with_capacity(haps.len());
    for ch in haps.chunks(4) {
        let mid: [&[u8]; 4] = std::array::from_fn(|k| {
            let h = ch[k.min(ch.len() - 1)];
            &h[pre..h.len() - suf]
        });
        let widen = |v: &Vec<[f64; 1]>| -> Vec<[f64; 4]> { v.iter().map(|x| [x[0]; 4]).collect() };
        let (mut pm, mut pi, mut pd) = (widen(&pm), widen(&pi), widen(&pd));
        let z4 = || vec![[0f64; 4]; n + 1];
        let (mut cm, mut ci, mut cd) = (z4(), z4(), z4());
        let mut sum = [0f64; 4];
        let mut acc = [ended; 4];
        let longest = mid.iter().map(|h| h.len()).max().unwrap();
        for j in 0..=longest {
            for k in 0..4 {
                if mid[k].len() == j {
                    let rest: f64 = (0..=n).map(|i| pm[i][k] * wm[i] + pi[i][k] * wi[i] + pd[i][k] * wd[i]).sum();
                    sum[k] = acc[k] + rest + later;
                }
            }
            if j == longest {
                break;
            }
            let hb: [u8; 4] = std::array::from_fn(|k| mid[k].get(j).map_or(0, |&b| up(b)));
            hmm_column::<4>(&rd, &pe, &pn, &delta, &mm, init, hb, &pm, &pi, &pd, &mut cm, &mut ci, &mut cd);
            for k in 0..4 {
                acc[k] += cm[n][k] + ci[n][k];
            }
            std::mem::swap(&mut pm, &mut cm);
            std::mem::swap(&mut pi, &mut ci);
            std::mem::swap(&mut pd, &mut cd);
        }
        for (k, h) in ch.iter().enumerate() {
            out.push(sum[k].log10() - (h.len() as f64).log10() - 1000.0 * 2f64.log10());
        }
    }
    out
}

#[cfg(test)]
mod shared_columns_tests {
    use super::*;

    #[test]
    fn shared_columns_give_the_same_likelihood() {
        let flank = b"GATTACAGGCATGAGCCACCGCGCCCGGCCTTTTTTTTTTTTGAGACGGAGTCTCGCTCTGTC";
        let end = b"CAAGCTCCGCCTCCCGGGTTCACGCCATTCTCCTGCCTCAGCCTCC";
        let hap = |m: &[u8]| [&flank[..], m, &end[..]].concat();
        let haps: Vec<Vec<u8>> = [&b""[..], b"A", b"ACGT", b"ACTT", b"TTTTTT", b"N"].iter().map(|m| hap(m)).collect();
        let hs: Vec<&[u8]> = haps.iter().map(|h| h.as_slice()).collect();
        // a few bases that fit nearly everywhere: the sum over the starts must not overflow
        let long: Vec<Vec<u8>> = [300usize, 302].iter().map(|&k| vec![b'T'; k]).collect();
        let ls: Vec<&[u8]> = long.iter().map(|h| h.as_slice()).collect();
        for (h, l) in ls.iter().zip(pair_hmm_all(b"TT", &[37, 37], &ls)) {
            assert!(l.is_finite() && (l - pair_hmm(b"TT", &[37, 37], h)).abs() < 1e-9, "{l}");
        }
        let reads: [&[u8]; 4] = [&haps[2][20..90], &haps[4][40..100], b"CCCGGGTTCACG", b"GATTACAGGCTTGAGCCACC"];
        for r in reads {
            let q: Vec<u8> = (0..r.len()).map(|i| [30, 37, 6, 0, 25][i % 5]).collect();
            for (h, l) in hs.iter().zip(pair_hmm_all(r, &q, &hs)) {
                let want = pair_hmm(r, &q, h);
                assert!((l - want).abs() < 1e-9, "{l} {want}");
            }
        }
    }
}

fn log10_sum2(a: f64, b: f64) -> f64 {
    let m = a.max(b);
    m + (10f64.powf(a - m) + 10f64.powf(b - m)).log10()
}

/// ln of n! for the Fisher exact test
fn ln_fact(n: u32) -> f64 {
    (1..=n).map(|k| (k as f64).ln()).sum()
}

/// two-sided Fisher exact test p-value of the 2x2 table [[a, b], [c, d]]
fn fisher(a: u32, b: u32, c: u32, d: u32) -> f64 {
    let (r1, r2, c1, n) = (a + b, c + d, a + c, a + b + c + d);
    let p_of = |x: u32| -> f64 {
        let (aa, bb, cc, dd) = (x, r1 - x, c1 - x, r2 + x - c1);
        (ln_fact(r1) + ln_fact(r2) + ln_fact(c1) + ln_fact(n - c1) - ln_fact(n) - ln_fact(aa) - ln_fact(bb) - ln_fact(cc) - ln_fact(dd)).exp()
    };
    let lo = c1.saturating_sub(r2);
    let hi = r1.min(c1);
    let p0 = p_of(a);
    let mut p = 0.0;
    for x in lo..=hi {
        let px = p_of(x);
        if px <= p0 * (1.0 + 1e-7) {
            p += px;
        }
    }
    p.min(1.0)
}

/// GATK StrandOddsRatio from (ref fwd, ref rev, alt fwd, alt rev)
fn sor(rf: u32, rr: u32, af: u32, ar: u32) -> f64 {
    let (rf, rr, af, ar) = (rf as f64 + 1.0, rr as f64 + 1.0, af as f64 + 1.0, ar as f64 + 1.0);
    let r = (rf * ar) / (rr * af);
    let sym = r + 1.0 / r;
    let ref_ratio = rf.min(rr) / rf.max(rr);
    let alt_ratio = af.min(ar) / af.max(ar);
    sym.ln() + ref_ratio.ln() - alt_ratio.ln()
}

/// window of the reference [ws, we) with a set of non-overlapping alleles applied
fn haplotype(rf: &[u8], off: u64, ws: u64, we: u64, alleles: &[&Allele]) -> Vec<u8> {
    let mut h = vec![];
    let mut pos = ws;
    let mut sorted: Vec<&&Allele> = alleles.iter().collect();
    sorted.sort_by_key(|a| a.pos);
    for a in sorted {
        if a.pos < pos {
            continue;
        }
        h.extend(&rf[(pos - off) as usize..(a.pos - off) as usize]);
        h.extend(&a.alt);
        pos = a.pos + a.r#ref.len() as u64;
    }
    if pos < we {
        h.extend(&rf[(pos - off) as usize..(we - off) as usize]);
    }
    h
}

/// Length of the longest tandem repeat tract (unit 1 to 4 bases, at least 2 copies) in the reference
/// that touches [i, i + len] (0-based offsets into `rf`).
fn tract_len(rf: &[u8], i: usize, len: usize) -> usize {
    let up = |b: u8| b.to_ascii_uppercase();
    let hi = (i + len + 1).min(rf.len());
    let mut best = 0;
    for u in 1..=4usize {
        for s in i..hi {
            if s + u > rf.len() {
                break;
            }
            // the tract with the unit rf[s..s+u], extended right and left in phase
            let at = |x: usize| up(rf[s + (x + u * 1024 - s) % u]);
            let mut b = s + u;
            while b < rf.len() && up(rf[b]) == at(b) {
                b += 1;
            }
            let mut l = s;
            while l > 0 && up(rf[l - 1]) == at(l - 1) {
                l -= 1;
            }
            if b - l >= 2 * u {
                best = best.max(b - l);
            }
        }
    }
    best
}

fn overlaps(a: &Allele, b: &Allele) -> bool {
    a.pos < b.pos + b.r#ref.len() as u64 && b.pos < a.pos + a.r#ref.len() as u64
}

/// Call variants in [start, end) (0-based) of `chrom`: candidates are grouped into clusters (gaps
/// <= 10 bp); every read is aligned (pair-HMM) against the reference and the candidate haplotypes of
/// its cluster; the best diploid pair of haplotypes gives the genotypes.
/// filter SB: alt reads on one strand (SOR > 3) and below 30 % of the reads
fn strand_error(sor: f64, ref_reads: u32, alt_reads: u32) -> bool {
    sor > 3.0 && (alt_reads as f64) < 0.3 * (ref_reads + alt_reads) as f64
}

static SNV_SB: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::env::var("BRCA12_SNV_SB").as_deref() != Ok("0"));
/// uncertain genotypes and repeats are marked and listed
pub static LOW_GQ: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::env::var("BRCA12_LOW_GQ").as_deref() != Ok("0"));
static CLIP: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::env::var("BRCA12_CLIP").as_deref() != Ok("0"));
static PHASE: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::env::var("BRCA12_PHASE").as_deref() != Ok("0"));
static TRACT: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::env::var("BRCA12_TRACT").as_deref() != Ok("0"));
static PANEL: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::env::var("BRCA12_PANEL").as_deref() != Ok("0"));
static MISMAP: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| std::env::var("BRCA12_MISMAP").ok().and_then(|v| v.parse().ok()).unwrap_or(5.0));

pub fn call_region(path: &str, reference: &str, chrom: &str, start: u64, end: u64, p: &Params) -> io::Result<(Vec<Call>, Vec<Repeat>)> {
    let pad = 1000u64;
    let off = start.saturating_sub(pad);
    let rf: Vec<u8> = crate::refseq::fetch(reference, chrom, off, end + pad)?;
    let mut rs: Vec<Read> = vec![];
    reads::fetch(path, crate::refseq::for_reads(reference), &format!("{chrom}:{}-{}", start + 1, end), &mut |r: &Read| {
        if usable(r, p) {
            let mut r = r.clone();
            clip_read(&mut r);
            if !r.seq.is_empty() && !r.cigar.is_empty() {
                rs.push(r);
            }
        }
    })?;
    adjust_overlapping_mates(&mut rs);
    let mut cands = candidates(&rs, &rf, off, p);
    // read ends cut off by the aligner that show a duplication or deletion; they are evidence like
    // the rest of the read, other long cut ends are not
    let mut told: std::collections::HashSet<(usize, bool)> = Default::default();
    if *CLIP {
        let (alleles, ends) = clip_candidates(&rs, &rf, off);
        for (a, v) in alleles {
            let e = cands.entry(a).or_insert((0, vec![]));
            for n in v {
                if !e.1.contains(&rs[n].name) {
                    e.1.push(rs[n].name.clone());
                    e.0 += 1;
                }
            }
        }
        told = ends.into_iter().map(|(n, right)| (&rs[n] as *const Read as usize, right)).collect();
    }
    let junk = |r: &Read, right: bool, k: u32| k >= p.long_clip && !told.contains(&(r as *const Read as usize, right));
    let mut keys: Vec<Allele> = cands.keys().filter(|a| a.pos >= start && a.pos < end).cloned().collect();
    keys.sort();
    // clusters of candidates
    let mut clusters: Vec<Vec<Allele>> = vec![];
    for a in keys {
        match clusters.last_mut() {
            Some(c) if a.pos <= c.iter().map(|x| x.pos + x.r#ref.len() as u64).max().unwrap() + 40 => c.push(a),
            _ => clusters.push(vec![a]),
        }
    }
    // clusters are independent: each is called on its own thread (rayon), and the calls are put
    // back in cluster order, so the output is the same as one after the other
    let per_cluster: Vec<Vec<Call>> = clusters.into_par_iter().map(|cl0| {
        let mut calls = vec![];
        // alignment candidates: the best supported 5 of a cluster form all combinations
        let mut cl = cl0.clone();
        if cl.len() > 5 {
            cl.sort_by_key(|a| std::cmp::Reverse(cands[a].0));
            cl.truncate(5);
            cl.sort();
        }
        let n_sub = cl.len();
        // local assembly over the cluster window: complex alleles the aligner placed differently
        let mut asm_haps: Vec<Vec<Allele>> = vec![];
        if p.assemble {
            let cs0 = cl0.iter().map(|a| a.pos).min().unwrap();
            let ce0 = cl0.iter().map(|a| a.pos + a.r#ref.len() as u64).max().unwrap();
            let ws0 = cs0.saturating_sub(p.flank as u64).max(off);
            let we0 = (ce0 + p.flank as u64).min(off + rf.len() as u64);
            let refw = &rf[(ws0 - off) as usize..(we0 - off) as usize];
            let reads: Vec<(&[u8], &[u8])> = rs
                .iter()
                .filter(|r| r.start < we0 && r.end > ws0)
                .map(|r| {
                    // long soft clips are not used
                    let a = match r.cigar.first() { Some(&(Op::SoftClip, k)) if junk(r, false, k) => k as usize, _ => 0 };
                    let b = match r.cigar.last() { Some(&(Op::SoftClip, k)) if junk(r, true, k) => r.seq.len() - k as usize, _ => r.seq.len() };
                    let b = b.max(a);
                    (&r.seq[a..b], &r.qual[a..b])
                })
                .collect();
            let dbg = std::env::var("BRCA12_DEBUG_POS").ok().and_then(|v| v.parse::<u64>().ok()).is_some_and(|d| d >= ws0 && d < we0);
            let assembled = assemble::assemble(refw, &reads, &assemble::DEFAULT);
            if dbg {
                eprintln!("assembly window {}-{}: {} haplotypes", ws0 + 1, we0, assembled.len());
                for h in &assembled {
                    eprintln!("  {}", String::from_utf8_lossy(h));
                }
            }
            for h in assembled.iter().skip(1) {
                let mut ev: Vec<Allele> = assemble::events(refw, h).into_iter().map(|(o, r, a)| Allele { pos: ws0 + o as u64, r#ref: r, alt: a }).collect();
                // left-align each event only where the haplotype stays the same (an indel must not
                // slide over a neighbouring event of the same haplotype)
                for i in 0..ev.len() {
                    let n = normalise(ev[i].clone(), &rf, off);
                    if n != ev[i] {
                        let mut trial = ev.clone();
                        trial[i] = n;
                        let ok = trial.iter().enumerate().all(|(x, a)| trial[x + 1..].iter().all(|b| !overlaps(a, b)))
                            && haplotype(&rf, off, ws0, we0, &trial.iter().collect::<Vec<_>>()) == *h;
                        if ok {
                            ev = trial;
                        }
                    }
                }
                if dbg {
                    eprintln!("events {:?}", ev.iter().map(|a| (a.pos + 1, String::from_utf8_lossy(&a.r#ref).into_owned(), String::from_utf8_lossy(&a.alt).into_owned())).collect::<Vec<_>>());
                }
                let ev: Vec<Allele> = ev.into_iter().filter(|a| a.pos + 20 >= cs0 && a.pos < ce0 + 20 && a.pos >= start && a.pos < end).collect();
                if !ev.is_empty() && !asm_haps.contains(&ev) {
                    asm_haps.push(ev);
                }
            }
        }
        for h in &asm_haps {
            for a in h {
                if !cl.contains(a) {
                    cl.push(a.clone());
                }
            }
        }
        let cs = cl.iter().map(|a| a.pos).min().unwrap();
        let ce = cl.iter().map(|a| a.pos + a.r#ref.len() as u64).max().unwrap();
        let ws = cs.saturating_sub(p.flank as u64).max(off);
        let we = (ce + p.flank as u64).min(off + rf.len() as u64);
        // haplotypes: every combination of the alignment candidates without overlapping alleles,
        // every assembled haplotype, and each assembled haplotype with one more alignment candidate.
        // An alignment candidate that overlaps an assembled event without being it is another
        // representation of that allele and is left out (representations must not be mixed).
        let no_overlap = |set: &[usize]| set.iter().enumerate().all(|(x, &i)| set[x + 1..].iter().all(|&j| !overlaps(&cl[i], &cl[j])));
        let conflict: Vec<bool> = (0..n_sub)
            .map(|i| asm_haps.iter().flatten().any(|e| e != &cl[i] && overlaps(e, &cl[i])))
            .collect();
        let free: Vec<usize> = (0..n_sub).filter(|&i| !conflict[i]).collect();
        let mut haps: Vec<Vec<usize>> = vec![];
        for mask in 0u32..(1u32 << free.len()) {
            let set: Vec<usize> = (0..free.len()).filter(|i| mask & (1 << i) != 0).map(|i| free[i]).collect();
            if no_overlap(&set) {
                haps.push(set);
            }
        }
        for h in &asm_haps {
            let mut set: Vec<usize> = h.iter().map(|a| cl.iter().position(|x| x == a).unwrap()).collect();
            set.sort();
            set.dedup();
            if !no_overlap(&set) {
                continue;
            }
            let mut add = vec![set.clone()];
            for &i in &free {
                if !set.contains(&i) {
                    let mut t = set.clone();
                    t.push(i);
                    t.sort();
                    if no_overlap(&t) {
                        add.push(t);
                    }
                }
            }
            for t in add {
                if haps.len() < p.max_haplotypes && !haps.contains(&t) {
                    haps.push(t);
                }
            }
        }
        let seqs: Vec<Vec<u8>> = haps.iter().map(|h| haplotype(&rf, off, ws, we, &h.iter().map(|&i| &cl[i]).collect::<Vec<_>>())).collect();
        let rds: Vec<&Read> = rs.iter().filter(|r| r.start < ce && r.end > cs).collect();
        if rds.is_empty() {
            return calls;
        }
        // base qualities as GATK HaplotypeCaller: below Q18 lowered to Q6, capped at the read's MAPQ
        // (quality 0 of disagreeing mates stays uninformative)
        let quals: Vec<Vec<u8>> = rds
            .iter()
            .map(|r| {
                let mut q: Vec<u8> = r.qual.iter().map(|&q| if q == 0 { 0 } else if q < p.low_base_q { 6 } else { q.min(r.mapq) }).collect();
                // long soft clips (chimeric or junk read ends) are no evidence: uninformative; short
                // ones stay (a read ending inside a homopolymer is often clipped by a few bases)
                if let Some(&(Op::SoftClip, k)) = r.cigar.first().filter(|c| junk(r, false, c.1)) {
                    q.iter_mut().take(k as usize).for_each(|x| *x = 0);
                }
                if let Some(&(Op::SoftClip, k)) = r.cigar.last().filter(|c| junk(r, true, c.1)) {
                    let n = q.len();
                    q.iter_mut().skip(n.saturating_sub(k as usize)).for_each(|x| *x = 0);
                }
                q
            })
            .collect();
        let hs: Vec<&[u8]> = seqs.iter().map(|h| h.as_slice()).collect();
        let lik: Vec<Vec<f64>> = rds.iter().zip(&quals).map(|(r, q)| pair_hmm_all(&r.seq, q, &hs)).collect();
        // one-strand alleles: an allele that only reads of one strand support while the other strand
        // covers the site with reads against it is a sequencing artifact (e.g. phasing errors after a
        // long homopolymer); haplotypes containing it are not considered
        let mut artifact = vec![false; cl.len()];
        for i in 0..cl.len() {
            let (mut sf, mut sr, mut nf, mut nr) = (0u32, 0u32, 0u32, 0u32);
            for (k, l) in lik.iter().enumerate() {
                let with = haps.iter().enumerate().filter(|(_, h)| h.contains(&i)).map(|(x, _)| l[x]).fold(f64::NEG_INFINITY, f64::max);
                let without = haps.iter().enumerate().filter(|(_, h)| !h.contains(&i)).map(|(x, _)| l[x]).fold(f64::NEG_INFINITY, f64::max);
                let rev = rds[k].flags & 0x10 != 0;
                if with - without > 0.2 {
                    if rev { sr += 1 } else { sf += 1 }
                } else if without - with > 0.2 {
                    if rev { nr += 1 } else { nf += 1 }
                }
            }
            let one_sided = (sf == 0 && nf >= p.strand_other_min && sr >= p.strand_support_min)
                || (sr == 0 && nr >= p.strand_other_min && sf >= p.strand_support_min);
            if one_sided && -10.0 * fisher(nf, nr, sf, sr).max(1e-300).log10() > p.strand_fs {
                artifact[i] = true;
            }
        }
        let usable_h: Vec<usize> = (0..haps.len()).filter(|&x| !haps[x].iter().any(|&i| artifact[i])).collect();
        // sites: groups of overlapping alleles, genotyped one by one with the read likelihoods
        // marginalised over the haplotypes (as GATK): an allele draws its evidence only from the
        // reads that need it, not from other alleles on the same haplotype
        let alive: Vec<usize> = (0..cl.len()).filter(|&i| !artifact[i]).collect();
        let mut sites: Vec<Vec<usize>> = vec![];
        for &i in &alive {
            let hit: Vec<usize> = (0..sites.len()).filter(|&k| sites[k].iter().any(|&j| overlaps(&cl[i], &cl[j]))).collect();
            let mut merged = vec![i];
            for &k in hit.iter().rev() {
                merged.extend(sites.remove(k));
            }
            merged.sort();
            sites.push(merged);
        }
        sites.sort();
        for site in sites {
            // the site's alleles are the distinct combinations of its events on the haplotypes (an
            // assembled complex allele can hold several events of one site)
            let sig_of = |x: usize| -> Vec<usize> { site.iter().cloned().filter(|a| haps[x].contains(a)).collect() };
            let mut sigs: Vec<Vec<usize>> = vec![];
            for &x in &usable_h {
                let sg = sig_of(x);
                if !sg.is_empty() && !sigs.contains(&sg) {
                    sigs.push(sg);
                }
            }
            sigs.sort();
            let k = sigs.len();
            if k == 0 {
                continue;
            }
            // per read: log10 likelihood of each allele of the site (0 = none of them)
            let hap_idx: Vec<(usize, usize)> = usable_h
                .iter()
                .map(|&x| {
                    let sg = sig_of(x);
                    (x, if sg.is_empty() { 0 } else { sigs.iter().position(|y| y == &sg).unwrap() + 1 })
                })
                .collect();
            let la: Vec<Vec<f64>> = lik
                .iter()
                .map(|l| {
                    let mut v = vec![-1e9f64; k + 1];
                    for &(x, idx) in &hap_idx {
                        v[idx] = v[idx].max(l[x]);
                    }
                    // a read is at most this much (log10) more likely on one allele than on another
                    // (as GATK HaplotypeCaller's global read mismapping rate, there Q45): one misplaced
                    // read whose mismatches fit a large indel perfectly must not outweigh dozens of
                    // reference reads. 5.0 instead of 4.5: at 4.5 HG007 NovaSeq chr13:32347011
                    // T>TTTTATAAAA (2 of 7 reads, true 0/1) fell to QUAL 29.8, just below the call limit
                    if *MISMAP > 0.0 {
                        let mx = v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                        for x in v.iter_mut() {
                            if *x > -1e8 {
                                *x = x.max(mx - *MISMAP);
                            }
                        }
                    }
                    v
                })
                .collect();
            if std::env::var("BRCA12_DEBUG_POS").ok().and_then(|v| v.parse::<u64>().ok()).is_some_and(|d| site.iter().any(|&a| cl[a].pos + 1 == d)) {
                eprintln!("site {:?}", site.iter().map(|&a| (cl[a].pos + 1, String::from_utf8_lossy(&cl[a].r#ref).into_owned(), String::from_utf8_lossy(&cl[a].alt).into_owned())).collect::<Vec<_>>());
                eprintln!("cluster {:?} haps {:?}", cl.iter().map(|a| a.pos + 1).collect::<Vec<_>>(), haps);
                for (r, v) in rds.iter().zip(&la) {
                    if std::env::var("BRCA12_DEBUG_ALL").is_ok() || v[1..].iter().any(|&x| x > v[0] + 0.2) {
                        eprintln!("{} flags={} start={} {:?}", String::from_utf8_lossy(&r.name), r.flags, r.start + 1, v.iter().map(|x| (x * 100.0).round() / 100.0).collect::<Vec<_>>());
                    }
                }
            }
            // stutter: in a long repeat tract a read can show a neighbouring tract length by
            // polymerase slippage, so one read argues at most `stutter_cap` (log10) against an
            // indel allele there; otherwise a few slipped reads turn a homozygous indel into 0/1
            let all_indel = sigs.iter().all(|sg| sg.iter().all(|&e| cl[e].r#ref.len() != cl[e].alt.len()));
            let tract = site.iter().map(|&a| tract_len(&rf, (cl[a].pos - off) as usize, cl[a].r#ref.len())).max().unwrap_or(0);
            let cap = std::env::var("BRCA12_STUTTER_CAP").ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(p.stutter_cap);
            // used only to choose among the non-reference genotypes (0/1 or 1/1), never for calling
            let la_c: Option<Vec<Vec<f64>>> = (all_indel && tract >= p.stutter_tract && cap > 0.0).then(|| {
                la.iter()
                    .map(|v| {
                        let mx = v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                        v.iter().map(|&x| if x > -1e8 { x.max(mx - cap) } else { x }).collect()
                    })
                    .collect()
            });
            let het = |a: usize| if sigs[a - 1].iter().any(|&e| cl[e].r#ref.len() != cl[e].alt.len()) { p.het_indel } else { p.het_snv };
            let mut gts: Vec<(usize, usize, f64)> = vec![];
            for x in 0..=k {
                for y in x..=k {
                    let mut ll = 0.0;
                    for v in &la {
                        ll += log10_sum2(v[x], v[y]) - 2f64.log10();
                    }
                    let prior = match (x, y) {
                        (0, 0) => 0.0,
                        (0, b) => het(b).log10(),
                        (a, b) if a == b => (het(a) / 2.0).log10(),
                        (a, b) => het(a).log10() + het(b).log10(),
                    };
                    gts.push((x, y, ll + prior));
                }
            }
            // two different alleles: one that only reads of one strand prefer over the other allele and
            // REF, while reads of the other strand cover the site against it, is a sequencing artifact
            // (homopolymer phasing); the genotypes with it are dropped
            let first = gts.iter().cloned().max_by(|a, b| a.2.partial_cmp(&b.2).unwrap()).unwrap();
            if first.0 != 0 && first.0 != first.1 {
                for (a, b) in [(first.0, first.1), (first.1, first.0)] {
                    let (mut sf, mut sr, mut nf, mut nr) = (0u32, 0u32, 0u32, 0u32);
                    for (r, v) in rds.iter().zip(&la) {
                        let rev = r.flags & 0x10 != 0;
                        let other = v[b].max(v[0]);
                        if v[a] - other > 0.2 {
                            if rev { sr += 1 } else { sf += 1 }
                        } else if other - v[a] > 0.2 {
                            if rev { nr += 1 } else { nf += 1 }
                        }
                    }
                    let one_sided = (sf == 0 && nf >= p.strand_other_min && sr >= p.strand_support_min)
                        || (sr == 0 && nr >= p.strand_other_min && sf >= p.strand_support_min);
                    if std::env::var("BRCA12_DEBUG_POS").ok().and_then(|v| v.parse::<u64>().ok()).is_some_and(|d| site.iter().any(|&x| cl[x].pos + 1 == d)) {
                        eprintln!("strand allele {a}: support f{sf} r{sr} against f{nf} r{nr}");
                    }
                    if one_sided && -10.0 * fisher(nf, nr, sf, sr).max(1e-300).log10() > p.strand_fs_two_alleles {
                        gts.retain(|g| g.0 != a && g.1 != a);
                        break;
                    }
                }
            }
            let mx = gts.iter().map(|g| g.2).fold(f64::NEG_INFINITY, f64::max);
            let tot = mx + gts.iter().map(|g| 10f64.powf(g.2 - mx)).sum::<f64>().log10();
            let best = gts.iter().cloned().max_by(|a, b| a.2.partial_cmp(&b.2).unwrap()).unwrap();
            let (mut bx, mut by) = (best.0, best.1);
            if let (Some(lc), true) = (&la_c, by != 0) {
                let mut top = f64::NEG_INFINITY;
                for &(x, y, _) in gts.iter().filter(|g| g.1 != 0) {
                    let prior = match (x, y) {
                        (0, b) => het(b).log10(),
                        (a, b) if a == b => (het(a) / 2.0).log10(),
                        (a, b) => het(a).log10() + het(b).log10(),
                    };
                    let ll: f64 = lc.iter().map(|v| log10_sum2(v[x], v[y]) - 2f64.log10()).sum::<f64>() + prior;
                    if ll > top {
                        top = ll;
                        (bx, by) = (x, y);
                    }
                }
            }
            if std::env::var("BRCA12_DEBUG_POS").ok().and_then(|v| v.parse::<u64>().ok()).is_some_and(|d| site.iter().any(|&a| cl[a].pos + 1 == d)) {
                eprintln!("sigs {sigs:?} gts {gts:?} artifact {artifact:?}");
            }
            // --trace chrom:pos: genotype likelihoods and the outcome of the site in the run log
            // (alleles and numbers only, no read sequences)
            if crate::runlog::tracing() && site.iter().any(|&a| crate::runlog::traced_pos(chrom, cl[a].pos + 1)) {
                let q = (-10.0 * (gts[0].2 - tot)).min(10000.0);
                crate::runlog::trace(
                    &format!("{chrom}:{}", cl[site[0]].pos + 1),
                    if by == 0 { "not called: reference genotype most likely" } else if q < p.call_qual { "not called: QUAL below the minimum" } else { "called" },
                    serde_json::json!({
                        "alleles": site.iter().map(|&a| format!("{}:{} {}>{}", chrom, cl[a].pos + 1, String::from_utf8_lossy(&cl[a].r#ref), String::from_utf8_lossy(&cl[a].alt))).collect::<Vec<_>>(),
                        "reads": rds.len(), "genotype": [bx, by], "qual": (q * 10.0).round() / 10.0, "min_qual": p.call_qual,
                        "genotype_log10_likelihoods": gts.iter().map(|g| serde_json::json!({"gt": [g.0, g.1], "log10": (g.2 * 100.0).round() / 100.0})).collect::<Vec<_>>(),
                        "strand_artifact": format!("{artifact:?}"),
                    }),
                );
            }
            if by == 0 {
                continue;
            }
            let qual = (-10.0 * (gts[0].2 - tot)).min(10000.0);
            if qual < p.call_qual {
                continue;
            }
            let mut sorted: Vec<f64> = gts.iter().map(|g| g.2).collect();
            sorted.sort_by(|a, b| b.partial_cmp(a).unwrap());
            let gq = ((sorted[0] - sorted.get(1).copied().unwrap_or(f64::NEG_INFINITY)) * 10.0).round().clamp(0.0, 99.0) as u32;
            // records: one per event of the called allele; two different alleles at the site give one
            // record over their span with a common REF and two ALTs
            let span = |sg: &Vec<usize>| {
                (sg.iter().map(|&e| cl[e].pos).min().unwrap(), sg.iter().map(|&e| cl[e].pos + cl[e].r#ref.len() as u64).max().unwrap())
            };
            let records: Vec<(Allele, Option<Vec<u8>>, (u8, u8))> = if bx != 0 && bx != by {
                let (s1, s2) = (&sigs[bx - 1], &sigs[by - 1]);
                let ((p1, e1), (p2, e2)) = (span(s1), span(s2));
                let (ps, pe) = (p1.min(p2), e1.max(e2));
                let alt_of = |sg: &Vec<usize>| {
                    let mut evs: Vec<&Allele> = sg.iter().map(|&e| &cl[e]).collect();
                    evs.sort_by_key(|a| a.pos);
                    let mut v = vec![];
                    let mut pos = ps;
                    for a in evs {
                        v.extend(&rf[(pos - off) as usize..(a.pos - off) as usize]);
                        v.extend(&a.alt);
                        pos = a.pos + a.r#ref.len() as u64;
                    }
                    v.extend(&rf[(pos - off) as usize..(pe - off) as usize]);
                    v
                };
                let refs = rf[(ps - off) as usize..(pe - off) as usize].to_vec();
                vec![(Allele { pos: ps, r#ref: refs, alt: alt_of(s1) }, Some(alt_of(s2)), (1u8, 2u8))]
            } else {
                sigs[by - 1].iter().map(|&e| (cl[e].clone(), None, if bx == 0 { (0, 1) } else { (1, 1) })).collect()
            };
            // AD and strand: each read goes to the best of REF and the called alleles (margin 0.2 log10)
            let mut opts = vec![0usize, bx, by];
            opts.sort();
            opts.dedup();
            let (mut adr, mut ada, mut rf_, mut rr_, mut af_, mut ar_) = (0u32, 0u32, 0u32, 0u32, 0u32, 0u32);
            for (r, v) in rds.iter().zip(&la) {
                let mut o: Vec<(f64, usize)> = opts.iter().map(|&x| (v[x], x)).collect();
                o.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
                if o[0].0 - o[1].0 <= 0.2 {
                    continue;
                }
                let rev = r.flags & 0x10 != 0;
                if o[0].1 == 0 {
                    adr += 1;
                    if rev { rr_ += 1 } else { rf_ += 1 }
                } else {
                    ada += 1;
                    if rev { ar_ += 1 } else { af_ += 1 }
                }
            }
            let indel = records.iter().any(|(a, a2, _)| a.r#ref.len() != a.alt.len() || a2.is_some());
            let fs = -10.0 * fisher(rf_, rr_, af_, ar_).max(1e-300).log10();
            let so = sor(rf_, rr_, af_, ar_);
            let qd = if ada > 0 { qual / ada as f64 } else { 0.0 };
            let mut filters = vec![];
            if qd < 2.0 {
                filters.push("QD");
            }
            if (!indel && fs > 60.0) || (indel && fs > 200.0) {
                filters.push("FS");
            }
            // SOR is not used as a filter on its own: it removed real SNVs in HG001. Together with a
            // low allele fraction it is: a heterozygous SNV whose alt reads lie on one strand (SOR > 3)
            // and make up less than 30 % of the reads is a strand-specific sequencing error, mostly
            // G>T / C>A right next to a poly-A/T run. 38 HPRC genomes (1000 Genomes NYGC 30x, truth
            // HPRC v2.0): 40 of 69 false SNVs filtered, no true SNV lost (SOR > 3 alone: 47 and 17;
            // allele fraction < 0.35: 45 and 2). BRCA12_SNV_SB=0 switches it off.
            let het = records.iter().all(|r| r.2 .0 != r.2 .1);
            if !indel && het && *SNV_SB && strand_error(so, adr, ada) {
                filters.push("SB");
            }
            for (allele, alts, gt) in records {
                calls.push(Call {
                    chrom: chrom.to_string(),
                    allele,
                    alt2: alts,
                    qual,
                    gt,
                    gq,
                    ad: (adr, ada),
                    dp: rds.len() as u32,
                    pl: [0, 0, 0],
                    filter: if filters.is_empty() { "PASS".into() } else { filters.join(";") },
                    fs,
                    sor: so,
                });
            }
        }
        calls
    }).collect();
    let mut calls: Vec<Call> = per_cluster.into_iter().flatten().collect();
    let mut repeats: Vec<Repeat> = vec![];
    if *PANEL {
        calls = panel_calls(chrom, &rs, &rf, off, start, end, calls, &mut repeats);
    }
    if *TRACT {
        calls = tract_calls(chrom, &rs, &rf, off, start, end, calls, &mut repeats);
    }
    for r in tandem_repeats(chrom, &rf, off, start, end) {
        if !repeats.iter().any(|x| x.start < r.end && x.end > r.start) {
            repeats.push(r);
        }
    }
    repeats.sort_by_key(|r| r.start);
    if *LOW_GQ {
        mark_uncertain(&mut calls, &repeats);
    }
    calls.sort_by(|a, b| a.allele.pos.cmp(&b.allele.pos));
    Ok((calls, repeats))
}

/// What the reads say about one repeat (homopolymer run of `tract.rs`, region of `panel.rs`, or
/// another short tandem repeat), also where the genotype is the reference: a repeat the reads cannot
/// decide would otherwise pass for a certain reference.
#[derive(Clone, Debug)]
pub struct Repeat {
    pub chrom: String,
    pub start: u64, // 0-based
    pub end: u64,
    /// the base of a homopolymer run, the unit of a tandem repeat, or "TA region"
    pub unit: String,
    /// lengths of the two alleles; none when no read shows the length or it was not measured
    pub len: Option<[usize; 2]>,
    /// the second best pair of lengths, `gq` (phred) less likely
    pub second: Option<[usize; 2]>,
    pub support: [u32; 2],
    pub reads: u32,
    pub gq: f64,
}

// Limits from 130 HPRC genomes (validation/certainty): below them 8 to 50 % of the statements are
// wrong, above them less than 1 %.
const RUN_GQ: f64 = 30.0;
const RUN_LONGEST: usize = 23; // longer runs: 10 % wrong also with GQ >= 20
const RUN_READS: u32 = 8; // fewer reads miss one of two lengths too easily, whatever the prior says
const TANDEM_MIN: usize = 36; // tandem repeats of 2 to 6 bases from this length on: 6 % wrong with GQ >= 80
const HET_GQ: u32 = 60;
const HOM_GQ: u32 = 20;

impl Repeat {
    pub fn is_run(&self) -> bool {
        self.unit.len() == 1
    }

    /// only a homopolymer run can be certain: in the other repeats listed 6 to 14 % are wrong at any GQ
    pub fn certain(&self) -> bool {
        self.is_run() && self.reads >= RUN_READS && self.gq.round() >= RUN_GQ && self.len.is_some_and(|l| l[0].max(l[1]) <= RUN_LONGEST)
    }

    pub fn status(&self) -> &'static str {
        if self.certain() { "certain" } else { "uncertain" }
    }

    /// why the repeat is not certain (English, German)
    pub fn reason(&self) -> (String, String) {
        if self.certain() {
            (String::new(), String::new())
        } else if !self.is_run() {
            (format!("repeat of {} bases: too long for short reads", self.end - self.start), format!("Wiederholung aus {} Basen: zu lang für kurze Reads", self.end - self.start))
        } else if self.len.is_none() {
            ("no read shows the length".into(), "kein Read zeigt die Länge".into())
        } else if self.reads < RUN_READS {
            (format!("only {} reads show the length", self.reads), format!("nur {} Reads zeigen die Länge", self.reads))
        } else if self.gq.round() < RUN_GQ {
            (format!("another length is almost as likely (GQ {})", self.gq.round()), format!("eine andere Länge ist fast so wahrscheinlich (GQ {})", self.gq.round()))
        } else {
            (format!("more than {RUN_LONGEST} equal bases: too few reads show the whole length"), format!("mehr als {RUN_LONGEST} gleiche Basen: zu wenige Reads zeigen die ganze Länge"))
        }
    }
}

/// tandem repeats of `rf` (0-based at `off`) with a unit of 2 to 6 bases and at least TANDEM_MIN bases
fn tandem_repeats(chrom: &str, rf: &[u8], off: u64, start: u64, end: u64) -> Vec<Repeat> {
    let s = rf.to_ascii_uppercase();
    let mut out: Vec<Repeat> = vec![];
    for unit in 2..=6 {
        let mut i = 0;
        while i + unit < s.len() {
            let n = (i + unit..s.len()).take_while(|&k| s[k] == s[k - unit] && s[k] != b'N').count() + unit;
            let (a, b) = (off + i as u64, off + (i + n) as u64);
            // a run of one base repeats with every unit; AT x 20 is also ATAT x 10
            let one_base = s[i..i + unit].iter().all(|x| *x == s[i]);
            if n >= TANDEM_MIN && !one_base && a >= start && b <= end && !out.iter().any(|r| r.start < b && r.end > a) {
                out.push(Repeat { chrom: chrom.to_string(), start: a, end: b, unit: String::from_utf8_lossy(&s[i..i + unit]).into_owned(), len: None, second: None, support: [0, 0], reads: 0, gq: 0.0 });
            }
            i += (n - unit).max(1);
        }
    }
    out
}

/// FILTER GQ for calls that may well be wrong: in a repeat that is not certain, or with a low GQ
fn mark_uncertain(calls: &mut [Call], repeats: &[Repeat]) {
    for c in calls {
        let (s, e) = (c.allele.pos, c.allele.pos + c.allele.r#ref.len() as u64);
        let indel = c.allele.r#ref.len() != c.allele.alt.len() || c.alt2.is_some();
        // the anchor base of an indel lies before the repeat
        let at = repeats.iter().find(|r| r.chrom == c.chrom && s < r.end && e + indel as u64 > r.start);
        // only the length of the run changes: its own limit
        let in_run = |r: &Repeat| [Some(&c.allele.r#ref), Some(&c.allele.alt), c.alt2.as_ref()].into_iter().flatten().all(|x| x[1..].iter().all(|b| *b == r.unit.as_bytes()[0]));
        let own = c.gq < if c.gt.0 == c.gt.1 { HOM_GQ } else { HET_GQ };
        let low = match at {
            Some(r) if !r.is_run() => true,
            Some(r) if indel && in_run(r) => !r.certain() || (c.gq as f64) < RUN_GQ,
            // it takes the flank of the run away, so few reads show the length: that alone is no doubt
            Some(r) if indel => own || !Repeat { reads: r.reads.max(RUN_READS), ..r.clone() }.certain(),
            _ => own,
        };
        if low {
            c.filter = if c.filter == "PASS" { "GQ".into() } else { format!("{};GQ", c.filter) };
        }
    }
}

/// Calls inside the repeat regions of `panel.rs` are replaced by the genotype from known haplotypes.
fn panel_calls(chrom: &str, rs: &[Read], rf: &[u8], off: u64, start: u64, end: u64, mut calls: Vec<Call>, repeats: &mut Vec<Repeat>) -> Vec<Call> {
    for rg in crate::panel::REGIONS.iter().filter(|r| r.chrom == chrom && r.start >= start && r.end <= end) {
        let over: Vec<&Read> = rs.iter().collect();
        let mut site = Repeat { chrom: chrom.to_string(), start: rg.start, end: rg.end, unit: "TA region".into(), len: None, second: None, support: [0, 0], reads: 0, gq: 0.0 };
        let Some(g) = crate::panel::genotype(rg, &over, rf, off, pair_hmm_all) else {
            repeats.push(site);
            continue;
        };
        site = Repeat { len: Some([g.alleles[0].len(), g.alleles[1].len()]), second: g.second, support: g.support, reads: g.reads, gq: g.gq, ..site };
        repeats.push(site);
        const PAD: u64 = 20;
        let (ws, we) = (rg.start - PAD, rg.end + PAD);
        let part = |a: u64, b: u64| -> Vec<u8> { rf[(a - off) as usize..(b - off) as usize].iter().map(|x| x.to_ascii_uppercase()).collect() };
        let events = |s: &[u8]| -> Vec<Allele> {
            let h = [part(ws, rg.start), s.to_vec(), part(rg.end, we)].concat();
            assemble::events(&part(ws, we), &h).into_iter().map(|(o, r, a)| Allele { pos: ws + o as u64, r#ref: r, alt: a }).collect()
        };
        let e = [events(&g.alleles[0]), events(&g.alleles[1])];
        calls.retain(|c| c.allele.pos + (c.allele.r#ref.len() as u64) <= rg.start || c.allele.pos >= rg.end);
        let mut all: Vec<Allele> = e.concat();
        all.sort();
        all.dedup();
        for x in all {
            let on = [e[0].contains(&x), e[1].contains(&x)];
            let (gt, ad) = match on {
                [true, true] => ((1, 1), (0, g.reads)),
                [true, false] => ((0, 1), (g.support[1], g.support[0])),
                _ => ((0, 1), (g.support[0], g.support[1])),
            };
            calls.push(Call { chrom: chrom.to_string(), allele: x, alt2: None, filter: "PASS".into(), fs: 0.0, sor: 0.0, qual: g.qual.clamp(0.0, 10000.0), gt, gq: g.gq.round() as u32, ad, dp: g.reads, pl: [0, 0, 0] });
        }
        calls.sort_by(|x, y| x.allele.pos.cmp(&y.allele.pos));
    }
    calls
}

/// Calls inside homopolymer runs are replaced by the genotype of the run lengths the reads show
/// (`tract.rs`); where no read shows the length, the calls of the pair-HMM stay.
fn tract_calls(chrom: &str, rs: &[Read], rf: &[u8], off: u64, start: u64, end: u64, mut calls: Vec<Call>, repeats: &mut Vec<Repeat>) -> Vec<Call> {
    let read_len = rs.iter().map(|r| r.seq.len()).max().unwrap_or(0);
    // the chromosome of each read pair, from the certain heterozygous SNVs
    let sites: Vec<crate::phase::Site> = calls
        .iter()
        .filter(|c| *PHASE && c.filter == "PASS" && c.gt == (0, 1) && c.gq >= HET_GQ && c.allele.r#ref.len() == 1 && c.allele.alt.len() == 1)
        .filter(|c| !repeats.iter().any(|r| c.allele.pos >= r.start && c.allele.pos < r.end))
        .map(|c| crate::phase::Site { pos: c.allele.pos, alleles: [c.allele.r#ref[0], c.allele.alt[0]] })
        .collect();
    let phase = crate::phase::phase(rs, &sites);
    let seen: Vec<(crate::tract::Tract, _, _)> = crate::tract::tracts(rf, off, start, end)
        .into_par_iter()
        .map(|t| {
            let over: Vec<&Read> = rs.iter().filter(|r| r.start < t.end + 60 && r.end + 60 > t.start).collect();
            let (seen, sides) = crate::tract::observe(&over, &t, rf, off, &phase);
            (t, seen, sides)
        })
        .collect();
    let slip = crate::tract::slippage(seen.iter().map(|x| &x.1));
    let debug = std::env::var("BRCA12_DEBUG_POS").ok().and_then(|p| p.parse::<u64>().ok());
    let found: Vec<(crate::tract::Tract, crate::tract::Genotype)> = seen
        .into_iter()
        .filter_map(|(t, seen, sides)| {
            let mut site = Repeat { chrom: chrom.to_string(), start: t.start, end: t.end, unit: (t.base as char).to_string(), len: None, second: None, support: [0, 0], reads: 0, gq: 0.0 };
            if debug.is_some_and(|p| p == 0 || p + 20 > t.start && p < t.end + 20) {
                eprintln!("run {}-{} {} slippage {slip:.2}: {seen:?} by chromosome {sides:?}", t.start, t.end, t.base as char);
            }
            let g = crate::tract::genotype(&seen, &sides, crate::tract::KNOWN.get(&(chrom.to_string(), t.start)), (t.end - t.start) as usize, read_len, slip);
            if let Some(g) = &g {
                site = Repeat { len: Some(g.len), second: g.second, support: g.support, reads: g.reads, gq: g.gq, ..site };
            }
            repeats.push(site);
            Some((t, g?))
        })
        .collect();
    for (t, g) in &found {
        // behind a long run the reads drift and show its base in place of the next one: there such a
        // substitution is a run that is too long, not a variant
        const LONG: u64 = 14;
        let joins = |c: &Call| {
            c.allele.r#ref.len() == 1 && c.allele.alt == [t.base] && c.alt2.is_none() && (c.allele.pos + 1 == t.start || c.allele.pos == t.end)
        };
        // another base in the run, or the base next to it turned into the base of the run: the length
        // the reads show then changes for another reason, and the run is left to the pair-HMM
        let splits = |c: &Call| {
            let (r, a, p) = (&c.allele.r#ref, &c.allele.alt, c.allele.pos);
            if c.filter != "PASS" {
                return false;
            }
            if r.len() == 1 && a.len() == 1 {
                return (t.start..t.end).contains(&p) || (t.end - t.start < LONG && joins(c));
            }
            let other = |x: &[u8]| x[1..].iter().any(|b| *b != t.base);
            t.end - t.start < 20 && p < t.end && p + (r.len() as u64) >= t.start && (other(r) || other(a) || c.alt2.as_ref().is_some_and(|x| other(x)))
        };
        if calls.iter().any(splits) {
            continue;
        }
        // a base put into a long run (T>TC) leaves a shorter run behind it: the allele that carries it
        // is compared with that length
        let put_in = |x: &Allele| {
            x.r#ref.len() == 1 && x.alt.len() == 2 && x.r#ref == [t.base] && x.alt[1] != t.base && x.pos >= t.start && x.pos + 1 < t.end
        };
        let near = |c: &Call| c.filter == "PASS" && c.allele.pos + 1 >= t.start && c.allele.pos < t.end;
        let inserted = calls.iter().filter(|c| near(c)).flat_map(|c| [Some(&c.allele.alt), c.alt2.as_ref()].into_iter().flatten().map(move |alt| (c, alt))).find_map(|(c, alt)| {
            let x = trimmed(&Allele { pos: c.allele.pos, r#ref: c.allele.r#ref.clone(), alt: alt.clone() });
            put_in(&x).then(|| Call { allele: x, alt2: None, ..c.clone() })
        });
        if let Some(mut c) = inserted {
            let n = (t.end - t.start) as usize;
            let behind = (t.end - c.allele.pos - 1) as usize;
            let carries = |l: usize| l.abs_diff(behind) < l.abs_diff(n);
            if behind * 2 > n && (carries(g.len[0]) || carries(g.len[1])) {
                calls.retain(|c| !near(c));
                c.gt = if carries(g.len[0]) && carries(g.len[1]) { (1, 1) } else { (0, 1) };
                calls.push(c);
                // what is left of the lengths once the inserted base is explained
                let mut rest = [0, 1].map(|k| (g.len[k] + if carries(g.len[k]) { n - behind } else { 0 }, g.support[k]));
                rest.sort();
                let rest = crate::tract::Genotype { len: rest.map(|x| x.0), support: rest.map(|x| x.1), ..g.clone() };
                calls.extend(tract_records(chrom, t, &rest, rf, off));
                continue;
            }
        }
        // what a call changes, without its anchor base
        calls.retain(|c| {
            let (r, a) = (&c.allele.r#ref, &c.allele.alt);
            let indel = r.len() != a.len() || c.alt2.is_some();
            let k = indel as usize;
            let (s, e) = (c.allele.pos + k as u64, c.allele.pos + r.len() as u64);
            let only_run = |x: &[u8]| x[k..].iter().all(|b| *b == t.base);
            let inside = s >= t.start && e <= t.end && indel && only_run(r) && only_run(a) && c.alt2.as_ref().is_none_or(|x| only_run(x));
            !inside && !(t.end - t.start >= LONG && joins(c))
        });
        calls.extend(tract_records(chrom, t, g, rf, off));
    }
    calls.sort_by(|x, y| x.allele.pos.cmp(&y.allele.pos));
    calls
}

/// an allele without the bases REF and ALT share at the end and at the start (one anchor base stays)
fn trimmed(a: &Allele) -> Allele {
    let mut x = a.clone();
    while x.r#ref.len() > 1 && x.alt.len() > 1 && x.r#ref.last() == x.alt.last() {
        x.r#ref.pop();
        x.alt.pop();
    }
    while x.r#ref.len() > 1 && x.alt.len() > 1 && x.r#ref[0] == x.alt[0] {
        x.r#ref.remove(0);
        x.alt.remove(0);
        x.pos += 1;
    }
    x
}

/// VCF record of the genotype of a run (none when both lengths are those of the reference)
fn tract_records(chrom: &str, t: &crate::tract::Tract, g: &crate::tract::Genotype, rf: &[u8], off: u64) -> Option<Call> {
    let (n, [a, b]) = ((t.end - t.start) as usize, g.len);
    if a == n && b == n {
        return None;
    }
    let anchor = rf[(t.start - 1 - off) as usize].to_ascii_uppercase();
    let deleted = n.saturating_sub(a.min(b));
    let allele = |l: usize| [vec![anchor], vec![t.base; l + deleted - n]].concat();
    let (alt, alt2, gt, ad) = if a == b {
        (allele(a), None, (1, 1), (0, g.reads))
    } else if a == n {
        (allele(b), None, (0, 1), (g.support[0], g.support[1]))
    } else if b == n {
        (allele(a), None, (0, 1), (g.support[1], g.support[0]))
    } else {
        (allele(a), Some(allele(b)), (1, 2), (0, g.reads))
    };
    let allele = Allele { pos: t.start - 1, r#ref: allele(n), alt };
    Some(Call { chrom: chrom.to_string(), allele, alt2, filter: "PASS".into(), fs: 0.0, sor: 0.0, qual: g.qual.max(0.0), gt, gq: g.gq.round() as u32, ad, dp: g.reads, pl: [0, 0, 0] })
}

/// one line per repeat: what the reads say, how sure it is, and the next best answer
pub fn write_repeats(path: &str, repeats: &[Repeat]) -> io::Result<()> {
    use std::io::Write;
    let mut f = std::fs::File::create(path)?;
    writeln!(f, "chrom\tstart\tend\trepeat\treference_length\tlength_1\tlength_2\treads_1\treads_2\tgq\tstatus\tsecond_1\tsecond_2\treason")?;
    let two = |x: &Option<[usize; 2]>| x.map_or("-\t-".into(), |v| format!("{}\t{}", v[0], v[1]));
    for r in repeats {
        writeln!(f, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", r.chrom, r.start + 1, r.end, r.unit, r.end - r.start, two(&r.len), r.support[0], r.support[1],
            r.gq.round(), r.status(), two(&r.second), if r.certain() { "-".into() } else { r.reason().0 })?;
    }
    Ok(())
}

pub fn write_vcf(path: &str, sample: &str, contigs: &[(String, u64)], calls: &[Call]) -> io::Result<()> {
    use std::io::Write;
    let mut f = std::fs::File::create(path)?;
    writeln!(f, "##fileformat=VCFv4.2")?;
    writeln!(f, "##source=brca12-wgs {}", env!("CARGO_PKG_VERSION"))?;
    for (c, l) in contigs.iter().filter(|(c, _)| c == "chr13" || c == "chr17" || c == "13" || c == "17") {
        writeln!(f, "##contig=<ID={c},length={l}>")?;
    }
    writeln!(f, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")?;
    writeln!(f, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Reads supporting REF and ALT (pair-HMM likelihood ratio > 0.2 log10)\">")?;
    writeln!(f, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Reads overlapping the variant\">")?;
    writeln!(f, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">")?;
    writeln!(f, "##INFO=<ID=FS,Number=1,Type=Float,Description=\"Phred-scaled Fisher exact test for strand bias\">")?;
    writeln!(f, "##INFO=<ID=SOR,Number=1,Type=Float,Description=\"Strand odds ratio (GATK)\">")?;
    writeln!(f, "##FILTER=<ID=QD,Description=\"QUAL / alt reads < 2\">")?;
    writeln!(f, "##FILTER=<ID=FS,Description=\"FS > 60 (SNV) or > 200 (indel)\">")?;
    if *SNV_SB {
        writeln!(f, "##FILTER=<ID=SB,Description=\"heterozygous SNV with SOR > 3 and alt reads < 30 %\">")?;
    }
    if *LOW_GQ {
        writeln!(f, "##FILTER=<ID=GQ,Description=\"genotype uncertain: GQ < 60 (heterozygous) or < 20 (homozygous), homopolymer run with GQ < 30, more than 23 bases or fewer than 8 reads, other tandem repeat of 36 and more bases\">")?;
    }
    writeln!(f, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}")?;
    for c in calls {
        let alt = match &c.alt2 {
            Some(a2) => format!("{},{}", String::from_utf8_lossy(&c.allele.alt), String::from_utf8_lossy(a2)),
            None => String::from_utf8_lossy(&c.allele.alt).into_owned(),
        };
        writeln!(
            f,
            "{}\t{}\t.\t{}\t{}\t{:.2}\t{}\tFS={:.3};SOR={:.3}\tGT:AD:DP:GQ\t{}/{}:{},{}:{}:{}",
            c.chrom, c.allele.pos + 1, String::from_utf8_lossy(&c.allele.r#ref), alt, c.qual, c.filter, c.fs, c.sor,
            c.gt.0, c.gt.1, c.ad.0, c.ad.1, c.dp, c.gq
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod strand_error_tests {
    use super::*;

    #[test]
    fn one_strand_low_fraction_snv_is_filtered() {
        // HG00733 chr17:43067274 G>T: 7 alt reads all forward, 31 reference reads on both strands
        let so = sor(15, 16, 7, 0);
        assert!(so > 3.0);
        assert!(strand_error(so, 31, 7));
        // the same strand split at a heterozygous fraction stays
        assert!(!strand_error(so, 20, 18));
        // balanced strands stay
        assert!(!strand_error(sor(15, 16, 4, 3), 31, 7));
    }
}

#[cfg(test)]
mod stutter_tests {
    use super::tract_len;

    #[test]
    fn tract_length_of_homopolymers_and_short_repeats() {
        // 0-based offsets: "GC" + 19 T + "GAG"
        let rf = b"GCTTTTTTTTTTTTTTTTTTTGAG";
        assert_eq!(tract_len(rf, 1, 3), 19);
        // dinucleotide repeat CA x 6
        let rf = b"GTCACACACACACAGT";
        assert_eq!(tract_len(rf, 1, 3), 12);
        // no repeat: the longest stretch is a 2-base run
        assert_eq!(tract_len(b"ACGTACGGTA", 5, 1), 2);
    }
}

#[cfg(test)]
mod certainty_tests {
    use super::*;

    fn random(n: usize, seed: u32) -> Vec<u8> {
        let mut x = seed;
        (0..n).map(|_| { x = x.wrapping_mul(1664525).wrapping_add(1013904223); b"ACGT"[(x >> 24) as usize % 4] }).collect()
    }

    fn read(name: usize, start: u64, seq: &[u8], cigar: Vec<(Op, u32)>) -> Read {
        let on_ref: u32 = cigar.iter().filter(|c| c.0 != Op::SoftClip).map(|c| c.1).sum();
        Read { name: name.to_string().into_bytes(), flags: 0, tid: 0, start, end: start + on_ref as u64, mapq: 60, cigar, mate_tid: 0, mate_start: -1, tlen: 0, seq: seq.to_vec(), qual: vec![37; seq.len()], nm: None, sa: None }
    }

    #[test]
    fn cut_off_read_ends_give_the_duplication_and_the_deletion() {
        // as BRCA2 chr13:32383102, a tandem duplication of 32 bases the aligner writes as clipped ends
        let rf = random(600, 7);
        let dup = [&rf[..300], &rf[268..]].concat();
        let del = [&rf[..300], &rf[340..]].concat();
        for (hap, change) in [(&dup, 32i64), (&del, -40)] {
            let reads: Vec<Read> = (0..4).map(|i| {
                let s = 200 + 5 * i;
                read(i, 1000 + s as u64, &hap[s..s + 130], vec![(Op::Match, (300 - s) as u32), (Op::SoftClip, (s - 170) as u32)])
            }).collect();
            let (found, ends) = clip_candidates(&reads, &rf, 1000);
            assert_eq!(found.len(), 1);
            let a = found.keys().next().unwrap();
            assert_eq!(a.alt.len() as i64 - a.r#ref.len() as i64, change);
            let (s, e) = ((a.pos - 1000) as usize, (a.pos - 1000) as usize + a.r#ref.len());
            assert_eq!([&rf[..s], &a.alt[..], &rf[e..]].concat(), *hap);
            assert_eq!(ends.len(), 4);
            // two reads are not enough
            assert!(clip_candidates(&reads[..2], &rf, 1000).0.is_empty());
        }
        // ends that lie nowhere near stay without a candidate
        let noise: Vec<Read> = (0..4).map(|i| read(i, 1200, &[&rf[200..300], &random(30, 99)[..]].concat(), vec![(Op::Match, 100), (Op::SoftClip, 30)])).collect();
        assert!(clip_candidates(&noise, &rf, 1000).0.is_empty());
    }

    fn run(len: [usize; 2], gq: f64) -> Repeat {
        Repeat { chrom: "chr17".into(), start: 100, end: 115, unit: "A".into(), len: Some(len), second: Some([15, 15]), support: [10, 10], reads: 20, gq }
    }

    fn call(pos: u64, r: &str, a: &str, gt: (u8, u8), gq: u32) -> Call {
        Call { chrom: "chr17".into(), allele: Allele { pos, r#ref: r.into(), alt: a.into() }, alt2: None, filter: "PASS".into(), fs: 0.0, sor: 0.0, qual: 100.0, gt, gq, ad: (10, 10), dp: 20, pl: [0, 0, 0] }
    }

    #[test]
    fn a_repeat_is_certain_only_when_the_reads_decide() {
        assert!(run([14, 15], 30.0).certain() && run([23, 23], 99.0).certain());
        assert!(!run([14, 15], 29.0).certain() && !run([15, 24], 99.0).certain());
        assert!(!Repeat { reads: 7, ..run([15, 15], 99.0) }.certain());
        assert!(!Repeat { len: None, ..run([15, 15], 99.0) }.certain());
        assert!(!Repeat { unit: "AC".into(), ..run([15, 15], 99.0) }.certain());
        assert!(run([14, 15], 30.0).reason().0.is_empty() && !run([15, 24], 99.0).reason().0.is_empty());
    }

    #[test]
    fn uncertain_genotypes_get_the_filter() {
        let mark = |c: Call, r: Repeat| { let mut v = [c]; mark_uncertain(&mut v, &[r]); v[0].filter.clone() };
        let (sure, unsure) = (run([14, 15], 60.0), run([14, 15], 8.0));
        // an insertion and a deletion at the anchor base before the run, and right behind it
        for (r, a) in [("G", "GA"), ("GA", "G")] {
            assert_eq!(mark(call(99, r, a, (0, 1), 45), sure.clone()), "PASS");
            assert_eq!(mark(call(99, r, a, (0, 1), 45), unsure.clone()), "GQ");
        }
        assert_eq!(mark(call(115, "G", "GC", (0, 1), 99), unsure.clone()), "PASS");
        // the base behind the run deleted: not a length of the run
        assert_eq!(mark(call(114, "AG", "A", (0, 1), 41), sure.clone()), "GQ");
        assert_eq!(mark(call(114, "AG", "A", (0, 1), 70), sure.clone()), "PASS");
        let few = Repeat { reads: 5, ..sure.clone() };
        assert_eq!(mark(call(113, "AAG", "A", (0, 1), 99), few.clone()), "PASS");
        assert_eq!(mark(call(99, "GA", "G", (0, 1), 99), few), "GQ");
        // elsewhere the genotype quality decides
        assert_eq!(mark(call(300, "G", "C", (0, 1), 59), unsure.clone()), "GQ");
        assert_eq!(mark(call(300, "G", "C", (0, 1), 60), unsure.clone()), "PASS");
        assert_eq!(mark(call(300, "G", "C", (1, 1), 30), unsure.clone()), "PASS");
        assert_eq!(mark(call(300, "G", "C", (1, 1), 19), unsure.clone()), "GQ");
        assert_eq!(mark(Call { filter: "QD".into(), ..call(300, "G", "C", (0, 1), 5) }, unsure), "QD;GQ");
    }

    #[test]
    fn long_tandem_repeats_are_listed_once() {
        let rf = [random(60, 3), b"AC".repeat(20), random(60, 4), b"A".repeat(40), random(60, 5), b"CAA".repeat(8), random(60, 6)].concat();
        let v = tandem_repeats("chr17", &rf, 1000, 1000, 1000 + rf.len() as u64);
        assert_eq!(v.len(), 1);
        assert!(v[0].unit.len() == 2 && v[0].end - v[0].start >= 40 && v[0].start.abs_diff(1060) < 3);
    }
}
