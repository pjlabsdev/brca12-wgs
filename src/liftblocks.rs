//! Ungapped blocks between GRCh38 and GRCh37 of one chromosome, computed from the two sequences
//! (build-refpack). Anchors are 32-mers that occur once in each of the two sequences; anchors on the
//! same diagonal make a block, a block grows over single differences, and where two blocks meet the
//! border goes to the place with the fewest differences. Only the + strand; every GRCh38 position
//! lies in at most one block.
use ahash::AHashMap;

const K: usize = 32;
/// two anchors on one diagonal belong together when at most this many bases lie between them and
/// nearly all of these agree
const JOIN: usize = 10_000;
/// shortest block
const MIN: usize = 100;

fn code(b: u8) -> Option<u64> {
    Some(match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => return None,
    })
}

/// every 32-mer without N: (start, 2-bit code)
fn kmers(s: &[u8], mut f: impl FnMut(usize, u64)) {
    let (mut h, mut n) = (0u64, 0usize);
    for (i, &b) in s.iter().enumerate() {
        match code(b) {
            Some(c) => (h, n) = (h << 2 | c, n + 1),
            None => n = 0,
        }
        if n >= K {
            f(i + 1 - K, h);
        }
    }
}

/// grow from (i, j) in one direction while bases agree; stops where the score (match +1, difference
/// -10) has fallen by 50 and returns the length with the best score
fn grow(n: usize, same: impl Fn(usize) -> bool) -> usize {
    let (mut s, mut best, mut len) = (0i32, 0i32, 0usize);
    for i in 0..n {
        s += if same(i) { 1 } else { -10 };
        if s > best {
            (best, len) = (s, i + 1);
        }
        if s < best - 50 {
            break;
        }
    }
    len
}

/// blocks (start in a, end in a, start in b), sorted, a = GRCh38, b = GRCh37, both uppercase
pub fn blocks(a: &[u8], b: &[u8]) -> Vec<(u64, u64, u64)> {
    // every 16th position of a is enough to find a block of 100 bases; b is read completely
    let mut at: AHashMap<u64, (u32, u32, u32)> = AHashMap::new(); // position in a, in b, times in b
    kmers(a, |i, h| {
        if i % 16 == 0 {
            at.entry(h).and_modify(|x| x.2 = 9).or_insert((i as u32, 0, 0));
        }
    });
    // the other positions of a: a 32-mer seen twice is no anchor
    kmers(a, |i, h| {
        if i % 16 != 0 {
            if let Some(x) = at.get_mut(&h) {
                x.2 = 9;
            }
        }
    });
    kmers(b, |j, h| {
        if let Some(x) = at.get_mut(&h) {
            (x.1, x.2) = (j as u32, x.2 + 1);
        }
    });
    let mut anchors: Vec<(i64, usize)> = at.values().filter(|x| x.2 == 1).map(|x| (x.1 as i64 - x.0 as i64, x.0 as usize)).collect();
    anchors.sort_unstable();
    // runs of anchors on one diagonal
    let mut runs: Vec<(usize, usize, i64)> = vec![];
    for (d, i) in anchors {
        if let Some(r) = runs.last_mut() {
            if r.2 == d && i <= r.1 {
                r.1 = i + K;
                continue;
            }
            if r.2 == d && i - r.1 <= JOIN {
                let diff = (r.1..i).filter(|&x| a[x] != b[(x as i64 + d) as usize]).count();
                if diff * 20 <= i - r.1 || diff <= 2 {
                    r.1 = i + K;
                    continue;
                }
            }
        }
        runs.push((i, i + K, d));
    }
    // a run grows to both sides
    for r in runs.iter_mut() {
        let (s, e, d) = *r;
        let (bs, be) = ((s as i64 + d) as usize, (e as i64 + d) as usize);
        r.0 -= grow(s.min(bs), |i| a[s - 1 - i] == b[bs - 1 - i] && a[s - 1 - i] != b'N');
        r.1 += grow((a.len() - e).min(b.len() - be), |i| a[e + i] == b[be + i] && a[e + i] != b'N');
    }
    runs.sort_unstable();
    runs.dedup();
    // the longest first; what a longer one covers is taken away from the shorter one
    runs.sort_by_key(|r| (std::cmp::Reverse(r.1 - r.0), r.0));
    let mut done: std::collections::BTreeMap<usize, (usize, i64)> = Default::default();
    for (mut s, mut e, d) in runs {
        if e - s < MIN {
            break;
        }
        // neighbours already placed
        let left = done.range(..=s).next_back().map(|(&x, &y)| (x, y));
        if let Some((_, (le, ld))) = left {
            if le >= e {
                continue;
            }
            if le > s {
                let cut = border(a, b, s, le, ld, d);
                let l = left.unwrap();
                done.insert(l.0, (cut, ld));
                s = cut;
            }
        }
        let over: Vec<(usize, (usize, i64))> = done.range(s + 1..e).map(|(&x, &y)| (x, y)).collect();
        if let Some(&(rs, (re, rd))) = over.first() {
            if over.len() > 1 || re < e {
                e = rs; // a longer block inside this one: keep the left part only
            } else {
                let cut = border(a, b, rs, e, d, rd);
                done.remove(&rs);
                done.insert(cut, (re, rd));
                e = cut;
            }
        }
        if e > s && e - s >= K {
            done.insert(s, (e, d));
        }
    }
    done.into_iter().filter(|(s, (e, _))| e > s).map(|(s, (e, d))| (s as u64, e as u64, (s as i64 + d) as u64)).collect()
}

/// in s..e two blocks overlap (left with offset l, right with offset r): the first border with the
/// fewest differences
fn border(a: &[u8], b: &[u8], s: usize, e: usize, l: i64, r: i64) -> usize {
    let diff = |i: usize, d: i64| b.get((i as i64 + d) as usize) != Some(&a[i]);
    let mut n = (s..e).filter(|&i| diff(i, r)).count() as i64;
    let (mut best, mut cut) = (n, s);
    for i in s..e {
        n += diff(i, l) as i64 - diff(i, r) as i64;
        if n < best {
            (best, cut) = (n, i + 1);
        }
    }
    cut
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random(n: usize, mut x: u32) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(1664525).wrapping_add(1013904223);
                b"ACGT"[(x >> 24) as usize % 4]
            })
            .collect()
    }

    #[test]
    fn blocks_end_at_gaps_and_go_over_single_differences() {
        // b lacks 1000..1300 of a and has 7 bases more at 3000; one SNV at 2000
        let a = random(5000, 5);
        let mut b = [&a[..1000], &a[1300..3000], b"ACGTACG", &a[3000..]].concat();
        b[1700] = if b[1700] == b'A' { b'C' } else { b'A' };
        let v = blocks(&a, &b);
        assert_eq!(v.len(), 3, "{v:?}");
        // a border may shift by the bases that agree by chance on both sides
        let near = |x: u64, y: u64| x.abs_diff(y) < 10;
        assert!(v[0].0 == 0 && near(v[0].1, 1000) && v[0].2 == 0, "{v:?}");
        assert!(near(v[1].0, 1300) && near(v[1].1, 3000) && v[1].0 - v[1].2 == 300, "{v:?}");
        assert!(near(v[2].0, 3000) && v[2].1 == 5000 && v[2].0 - v[2].2 == 293, "{v:?}");
        assert!(v.windows(2).all(|w| w[0].1 <= w[1].0));
    }

    #[test]
    fn a_repeated_sequence_is_no_anchor() {
        // the 400 bases of a stand twice in b: neither place is taken
        let a = random(400, 9);
        assert!(blocks(&a, &[&a[..], &random(500, 3), &a].concat()).is_empty());
    }
}
