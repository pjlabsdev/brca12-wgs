//! Which of the two chromosomes a read pair comes from, read off the heterozygous SNVs it covers.
//!
//! Heterozygous SNVs that share read pairs are put in phase and form a block. A pair that shows such
//! an SNV belongs to one chromosome of the block, and what it shows of a repeat nearby then speaks for
//! that chromosome only: a second length on one chromosome alone is slippage, one on each is a
//! heterozygous repeat. `BRCA12_PHASE=0` switches it off. Research use only.
use crate::reads::{Op, Read};
use std::collections::HashMap;

/// a heterozygous SNV: 0-based place and the bases of the two chromosomes
#[derive(Clone, Copy, Debug)]
pub struct Site {
    pub pos: u64,
    pub alleles: [u8; 2],
}

/// read pair -> (block, chromosome 0 or 1 within the block)
pub type Phase<'a> = HashMap<&'a [u8], (usize, u8)>;

const MIN_BASE_Q: u8 = 20;
const BACK: usize = 6; // an SNV is linked with this many before it
const MIN_LINKS: i32 = 4; // read pairs that must agree on a link ...
const MAX_AGAINST: f64 = 0.1; // ... and the share that may contradict it

fn base_at(r: &Read, pos: u64) -> Option<(u8, u8)> {
    let (mut g, mut q) = (r.start, 0usize);
    for &(op, len) in &r.cigar {
        let len = len as u64;
        match op {
            Op::Match => {
                if pos >= g && pos < g + len {
                    let k = q + (pos - g) as usize;
                    return Some((r.seq.get(k)?.to_ascii_uppercase(), *r.qual.get(k)?));
                }
                g += len;
                q += len as usize;
            }
            Op::Del | Op::Skip => g += len,
            Op::Ins | Op::SoftClip => q += len as usize,
            _ => {}
        }
        if g > pos {
            return None;
        }
    }
    None
}

pub fn phase<'a>(reads: &'a [Read], sites: &[Site]) -> Phase<'a> {
    // what each pair shows: site -> chromosome; mates that disagree show nothing
    let mut shown: HashMap<&[u8], Vec<(usize, Option<u8>)>> = HashMap::new();
    for r in reads {
        let from = sites.partition_point(|s| s.pos < r.start);
        for (i, s) in sites.iter().enumerate().skip(from).take_while(|x| x.1.pos < r.end) {
            let Some((b, q)) = base_at(r, s.pos) else { continue };
            let Some(a) = s.alleles.iter().position(|x| *x == b).filter(|_| q >= MIN_BASE_Q) else { continue };
            let v = shown.entry(&r.name).or_default();
            match v.iter_mut().find(|x| x.0 == i) {
                Some(x) if x.1 != Some(a as u8) => x.1 = None,
                Some(_) => {}
                None => v.push((i, Some(a as u8))),
            }
        }
    }
    let mut links: HashMap<(usize, usize), (i32, i32)> = HashMap::new(); // same, opposite
    for v in shown.values() {
        for &(i, a) in v {
            for &(j, b) in v {
                if let (true, Some(a), Some(b)) = (i < j && j - i <= BACK, a, b) {
                    let l = links.entry((i, j)).or_default();
                    if a == b { l.0 += 1 } else { l.1 += 1 }
                }
            }
        }
    }
    let mut at: Vec<(usize, u8)> = vec![]; // block and orientation of each site
    for j in 0..sites.len() {
        let (mut same, mut opposite) = (0, 0);
        let last = at.last().map(|x: &(usize, u8)| x.0);
        for i in j.saturating_sub(BACK)..j {
            if let Some(&(s, o)) = links.get(&(i, j)).filter(|_| Some(at[i].0) == last) {
                let (s, o) = if at[i].1 == 0 { (s, o) } else { (o, s) };
                same += s;
                opposite += o;
            }
        }
        let (most, least) = (same.max(opposite), same.min(opposite));
        at.push(match last {
            Some(b) if most >= MIN_LINKS && least as f64 <= MAX_AGAINST * (most + least) as f64 => (b, (opposite > same) as u8),
            last => (last.map_or(0, |b| b + 1), 0),
        });
    }
    shown
        .into_iter()
        .filter_map(|(name, v)| {
            let v: Vec<(usize, u8)> = v.into_iter().filter_map(|(i, a)| Some((at[i].0, a? ^ at[i].1))).collect();
            // a pair that shows both chromosomes, or two blocks, says nothing
            let first = *v.first()?;
            v.iter().all(|x| *x == first).then_some((name, first))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(name: &str, start: u64, seq: &str) -> Read {
        let n = seq.len();
        Read { name: name.as_bytes().to_vec(), flags: 0, tid: 0, start, end: start + n as u64, mapq: 60, cigar: vec![(Op::Match, n as u32)], mate_tid: 0, mate_start: -1, tlen: 0, seq: seq.as_bytes().to_vec(), qual: vec![37; n], nm: None, sa: None }
    }

    #[test]
    fn pairs_are_put_on_the_two_chromosomes() {
        let sites = [Site { pos: 101, alleles: *b"AC" }, Site { pos: 103, alleles: *b"GT" }, Site { pos: 500, alleles: *b"AC" }];
        // the chromosomes are A..T and C..G: the second site is turned round against the first
        let mut reads: Vec<Read> = (0..5).map(|i| read(&format!("one{i}"), 100, "GATTG")).chain((0..5).map(|i| read(&format!("two{i}"), 100, "GCTGG"))).collect();
        reads.push(read("late", 103, "GG"));
        reads.push(read("both", 100, "GAT"));
        reads.push(read("both", 103, "GG"));
        reads.push(read("other", 499, "GAG"));
        reads.push(read("none", 100, "GGTCG"));
        let p = phase(&reads, &sites);
        let of = |n: &str| p.get(n.as_bytes()).copied();
        assert_eq!(of("one0"), Some((0, 0)));
        assert_eq!(of("two0"), Some((0, 1)));
        assert_eq!(of("late"), Some((0, 1)));
        assert_eq!(of("both"), None); // shows both chromosomes
        assert_eq!(of("other"), Some((1, 0))); // no pair links it with the others
        assert_eq!(of("none"), None);
    }

    #[test]
    fn too_few_links_start_a_new_block() {
        let sites = [Site { pos: 101, alleles: *b"AC" }, Site { pos: 103, alleles: *b"GT" }];
        let reads: Vec<Read> = (0..3).map(|i| read(&format!("r{i}"), 100, "GATTG")).chain([read("a", 100, "GA")]).collect();
        let p = phase(&reads, &sites);
        assert_eq!(p.get(&b"r0"[..]), None); // two blocks
        assert_eq!(p.get(&b"a"[..]), Some(&(0, 0)));
    }
}
