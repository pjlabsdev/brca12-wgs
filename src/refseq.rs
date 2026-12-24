//! Reference sequence for the analysis: either a GRCh38 FASTA given with --reference (indexed, .fai),
//! or the reference pack built into the program, so that BAM and FASTQ need no 3 GB reference.
//!
//! The pack (assets/grch38_brca12.pack.gz, built by `brca12-wgs build-refpack REF.fa OUT`) holds,
//! from GRCh38 (hs38d1): the contig table, the sequence of every window the program reads (gene
//! regions +/- 250 kb, the exon copy-number control windows, the paralogous decoy loci of the FASTQ
//! path), which of the 31-mers of these windows occur once in the whole reference, and the decoy
//! loci of the FASTQ targets for the target sets the program uses. Results with the pack are the same
//! as with --reference hs38d1.fa (checked byte by byte). CRAM files are read with the pack too
//! (CramRef, vendor/noodles-cram/PATCH.md): their header must match GRCh38 (length and M5), every
//! slice inside the pack is checked by its MD5, and a read whose bases would come from outside the
//! pack stops the run (BW-E017) unless only its depth is counted.
use flate2::read::GzDecoder;
use std::collections::HashMap;
use std::io::{self, Read};
use std::sync::{Mutex, OnceLock};

/// the name the built-in pack is known by in arguments and logs
pub const BUILTIN: &str = "builtin:GRCh38";
static PACK_GZ: &[u8] = include_bytes!("../assets/grch38_brca12.pack.gz");
const MAGIC: &[u8; 8] = b"B12REF03";

pub fn is_builtin(reference: &str) -> bool {
    reference == BUILTIN
}

static FORCE: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// GRCh37 input: the sequence comes from the built-in GRCh38 pack even when --reference names a
/// (GRCh37) FASTA; that FASTA is then only used to decode a CRAM file
pub fn force_builtin() {
    FORCE.store(true, std::sync::atomic::Ordering::Relaxed);
}

/// GRCh37 input: sequence comes from the built-in pack (force_builtin)
pub fn forced() -> bool {
    FORCE.load(std::sync::atomic::Ordering::Relaxed)
}

/// the reference to use: the FASTA given, or the built-in pack
pub fn choose(arg: Option<String>) -> String {
    arg.unwrap_or_else(|| BUILTIN.to_string())
}

pub struct Pack {
    pub source: String,
    pub contigs: Vec<(String, u64)>,
    /// MD5 of every contig (uppercase, as the M5 tag of SAM/CRAM headers), same order
    pub md5: Vec<[u8; 16]>,
    /// (chrom, 0-based start, uppercase sequence), sorted, not overlapping
    pub segs: Vec<(String, u64, Vec<u8>)>,
    /// for every segment one bit per position: the canonical 31-mer starting there occurs once in
    /// the whole reference
    pub unique_bits: Vec<Vec<u8>>,
    /// decoy loci per target set, keyed by the checksum of the target 31-mers (fastq::scan_reference)
    pub decoys: Vec<(u64, Vec<(String, u64, u64)>)>,
    /// GRCh37: ungapped blocks to GRCh38 on chr13 and chr17, + strand (src/liftblocks.rs):
    /// (GRCh38 chrom, GRCh38 start, GRCh38 end, GRCh37 start), 0-based, sorted
    pub lift: Vec<(String, u64, u64, u64)>,
    /// GRCh37 contig tables (label, then name, length, MD5): hs37d5 ("17") and hg19 ("chr17")
    pub tables37: Vec<(String, Vec<(String, u64, [u8; 16])>)>,
    /// GRCh37 sequence (chrom as "chr17", 0-based start, uppercase) of the windows a GRCh37 CRAM is read in
    pub segs37: Vec<(String, u64, Vec<u8>)>,
}

fn rd_u64(b: &[u8], at: &mut usize) -> io::Result<u64> {
    let v = b.get(*at..*at + 8).ok_or_else(|| io::Error::other("reference pack truncated"))?;
    *at += 8;
    Ok(u64::from_le_bytes(v.try_into().unwrap()))
}

fn rd_bytes<'a>(b: &'a [u8], at: &mut usize) -> io::Result<&'a [u8]> {
    let n = rd_u64(b, at)? as usize;
    let v = b.get(*at..*at + n).ok_or_else(|| io::Error::other("reference pack truncated"))?;
    *at += n;
    Ok(v)
}

fn wr_bytes(o: &mut Vec<u8>, v: &[u8]) {
    o.extend((v.len() as u64).to_le_bytes());
    o.extend(v);
}

impl Pack {
    pub fn decode(gz: &[u8]) -> io::Result<Pack> {
        let mut b = vec![];
        GzDecoder::new(gz).read_to_end(&mut b)?;
        if b.get(..8) != Some(&MAGIC[..]) {
            return Err(io::Error::other("not a brca12-wgs reference pack"));
        }
        let mut at = 8;
        let source = String::from_utf8_lossy(rd_bytes(&b, &mut at)?).into_owned();
        let n = rd_u64(&b, &mut at)?;
        let (mut contigs, mut md5) = (vec![], vec![]);
        for _ in 0..n {
            let name = String::from_utf8_lossy(rd_bytes(&b, &mut at)?).into_owned();
            contigs.push((name, rd_u64(&b, &mut at)?));
            md5.push(rd_bytes(&b, &mut at)?.try_into().map_err(|_| io::Error::other("reference pack: bad MD5"))?);
        }
        let n = rd_u64(&b, &mut at)?;
        let (mut segs, mut unique_bits) = (vec![], vec![]);
        for _ in 0..n {
            let chrom = String::from_utf8_lossy(rd_bytes(&b, &mut at)?).into_owned();
            let start = rd_u64(&b, &mut at)?;
            segs.push((chrom, start, rd_bytes(&b, &mut at)?.to_vec()));
            unique_bits.push(rd_bytes(&b, &mut at)?.to_vec());
        }
        let n = rd_u64(&b, &mut at)?;
        let mut decoys = vec![];
        for _ in 0..n {
            let sig = rd_u64(&b, &mut at)?;
            let m = rd_u64(&b, &mut at)?;
            let mut v = vec![];
            for _ in 0..m {
                let c = String::from_utf8_lossy(rd_bytes(&b, &mut at)?).into_owned();
                let s = rd_u64(&b, &mut at)?;
                v.push((c, s, rd_u64(&b, &mut at)?));
            }
            decoys.push((sig, v));
        }
        let n = rd_u64(&b, &mut at)?;
        let mut lift = vec![];
        for _ in 0..n {
            let c = String::from_utf8_lossy(rd_bytes(&b, &mut at)?).into_owned();
            lift.push((c, rd_u64(&b, &mut at)?, rd_u64(&b, &mut at)?, rd_u64(&b, &mut at)?));
        }
        let n = rd_u64(&b, &mut at)?;
        let mut tables37 = vec![];
        for _ in 0..n {
            let label = String::from_utf8_lossy(rd_bytes(&b, &mut at)?).into_owned();
            let m = rd_u64(&b, &mut at)?;
            let mut v = vec![];
            for _ in 0..m {
                let name = String::from_utf8_lossy(rd_bytes(&b, &mut at)?).into_owned();
                let len = rd_u64(&b, &mut at)?;
                v.push((name, len, rd_bytes(&b, &mut at)?.try_into().map_err(|_| io::Error::other("reference pack: bad MD5"))?));
            }
            tables37.push((label, v));
        }
        let n = rd_u64(&b, &mut at)?;
        let mut segs37 = vec![];
        for _ in 0..n {
            let c = String::from_utf8_lossy(rd_bytes(&b, &mut at)?).into_owned();
            let s = rd_u64(&b, &mut at)?;
            segs37.push((c, s, rd_bytes(&b, &mut at)?.to_vec()));
        }
        Ok(Pack { source, contigs, md5, segs, unique_bits, decoys, lift, tables37, segs37 })
    }

    pub fn encode(&self) -> Vec<u8> {
        let mut o = MAGIC.to_vec();
        wr_bytes(&mut o, self.source.as_bytes());
        o.extend((self.contigs.len() as u64).to_le_bytes());
        for ((n, l), m) in self.contigs.iter().zip(&self.md5) {
            wr_bytes(&mut o, n.as_bytes());
            o.extend(l.to_le_bytes());
            wr_bytes(&mut o, m);
        }
        o.extend((self.segs.len() as u64).to_le_bytes());
        for ((c, s, q), bits) in self.segs.iter().zip(&self.unique_bits) {
            wr_bytes(&mut o, c.as_bytes());
            o.extend(s.to_le_bytes());
            wr_bytes(&mut o, q);
            wr_bytes(&mut o, bits);
        }
        o.extend((self.decoys.len() as u64).to_le_bytes());
        for (sig, v) in &self.decoys {
            o.extend(sig.to_le_bytes());
            o.extend((v.len() as u64).to_le_bytes());
            for (c, s, e) in v {
                wr_bytes(&mut o, c.as_bytes());
                o.extend(s.to_le_bytes());
                o.extend(e.to_le_bytes());
            }
        }
        o.extend((self.lift.len() as u64).to_le_bytes());
        for (c, s, e, s37) in &self.lift {
            wr_bytes(&mut o, c.as_bytes());
            o.extend(s.to_le_bytes());
            o.extend(e.to_le_bytes());
            o.extend(s37.to_le_bytes());
        }
        o.extend((self.tables37.len() as u64).to_le_bytes());
        for (label, v) in &self.tables37 {
            wr_bytes(&mut o, label.as_bytes());
            o.extend((v.len() as u64).to_le_bytes());
            for (n, l, m) in v {
                wr_bytes(&mut o, n.as_bytes());
                o.extend(l.to_le_bytes());
                wr_bytes(&mut o, m);
            }
        }
        o.extend((self.segs37.len() as u64).to_le_bytes());
        for (c, s, q) in &self.segs37 {
            wr_bytes(&mut o, c.as_bytes());
            o.extend(s.to_le_bytes());
            wr_bytes(&mut o, q);
        }
        o
    }

    /// [start, end) of chrom, when one segment holds it
    pub fn get(&self, chrom: &str, start: u64, end: u64) -> Option<&[u8]> {
        self.segs.iter().find(|(c, s, q)| c == chrom && *s <= start && end <= s + q.len() as u64).map(|(_, s, q)| &q[(start - s) as usize..(end - s) as usize])
    }
}

/// the built-in pack, decoded once
pub fn pack() -> &'static Pack {
    static P: OnceLock<Pack> = OnceLock::new();
    P.get_or_init(|| Pack::decode(PACK_GZ).expect("built-in reference pack"))
}

/// CRC-32 and size of the built-in pack, for the run log
pub fn pack_info() -> serde_json::Value {
    let mut c = flate2::Crc::new();
    c.update(PACK_GZ);
    serde_json::json!({"name": BUILTIN, "source": pack().source, "bytes": PACK_GZ.len(), "crc32": format!("{:08x}", c.sum())})
}

type Fa = noodles::fasta::io::IndexedReader<noodles::fasta::io::BufReader<std::fs::File>>;

/// sequence [start, end) (0-based) of chrom, uppercase, from the FASTA or the pack
pub fn fetch(reference: &str, chrom: &str, start: u64, end: u64) -> io::Result<Vec<u8>> {
    if is_builtin(reference) || FORCE.load(std::sync::atomic::Ordering::Relaxed) {
        return pack().get(chrom, start, end).map(|s| s.to_vec()).ok_or_else(|| {
            crate::errors::err("BW-E019", format!("{chrom}:{}-{end} is not in the built-in reference (give --reference GRCh38.fa)", start + 1))
        });
    }
    static READERS: OnceLock<Mutex<HashMap<String, Fa>>> = OnceLock::new();
    let mut map = READERS.get_or_init(|| Mutex::new(HashMap::new())).lock().unwrap();
    if !map.contains_key(reference) {
        map.insert(reference.to_string(), noodles::fasta::io::indexed_reader::Builder::default().build_from_path(reference)?);
    }
    let fa = map.get_mut(reference).unwrap();
    let region: noodles::core::Region = format!("{chrom}:{}-{end}", start + 1).parse().map_err(io::Error::other)?;
    Ok(fa.query(&region)?.sequence().as_ref().iter().map(|b| b.to_ascii_uppercase()).collect())
}

/// the FASTA for reading a CRAM file (None with the built-in pack: reads::open uses CramRef)
pub fn for_reads(reference: &str) -> Option<&str> {
    (!is_builtin(reference)).then_some(reference)
}

/// the contigs (name, length) of the reference, in the order of the FASTA index
pub fn contigs(reference: &str) -> io::Result<Vec<(String, u64)>> {
    // GRCh37 input: the contigs are those of the built-in GRCh38, not of the GRCh37 FASTA given
    if is_builtin(reference) || forced() {
        return Ok(pack().contigs.clone());
    }
    Ok(std::fs::read_to_string(format!("{reference}.fai"))
        .map_err(|e| io::Error::other(format!("{reference}.fai: {e}")))?
        .lines()
        .filter_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            Some((f.first()?.to_string(), f.get(1)?.parse().ok()?))
        })
        .collect())
}

/// a CRAM file read without FASTA must be of the built-in reference: every contig of its header that
/// the pack knows by name has the same length and, where the header gives one, the same MD5 (M5)
pub fn cram_check(header: &noodles::sam::Header) -> io::Result<()> {
    let p = pack();
    let contigs: Vec<(String, u64)> = header.reference_sequences().iter().map(|(n, m)| (n.to_string(), m.length().get() as u64)).collect();
    if crate::lift::enabled() && crate::lift::is37(&contigs) {
        return cram_check37(header);
    }
    for (name, map) in header.reference_sequences() {
        let name = name.to_string();
        let Some(i) = p.contigs.iter().position(|c| c.0 == name) else { continue };
        let len = map.length().get() as u64;
        if len != p.contigs[i].1 {
            return Err(crate::errors::err("BW-E019", format!("CRAM: {name} has {len} bp, the built-in GRCh38 {} bp: another reference; give --reference with the FASTA the CRAM was compressed with", p.contigs[i].1)));
        }
        use noodles::sam::header::record::value::map::reference_sequence::tag;
        if let Some(m5) = map.other_fields().get(&tag::MD5_CHECKSUM) {
            let want: String = p.md5[i].iter().map(|b| format!("{b:02x}")).collect();
            if !m5.to_string().eq_ignore_ascii_case(&want) {
                return Err(crate::errors::err("BW-E019", format!("CRAM: {name} has M5 {m5}, the built-in GRCh38 {want}: another reference; give --reference with the FASTA the CRAM was compressed with")));
            }
        }
    }
    Ok(())
}

/// GRCh37 CRAM: every contig of the header that hs37d5 or hg19 has by name has its length and M5
fn cram_check37(header: &noodles::sam::Header) -> io::Result<()> {
    use noodles::sam::header::record::value::map::reference_sequence::tag;
    for (name, map) in header.reference_sequences() {
        let name = name.to_string();
        let len = map.length().get() as u64;
        let known: Vec<&(String, u64, [u8; 16])> = pack().tables37.iter().filter_map(|t| t.1.iter().find(|c| c.0 == name)).collect();
        if known.is_empty() {
            continue;
        }
        if !known.iter().any(|c| c.1 == len) {
            return Err(crate::errors::err("BW-E019", format!("CRAM: {name} has {len} bp, not the length of GRCh37 (hs37d5, hg19): another reference; give --reference with the FASTA the CRAM was compressed with")));
        }
        if let Some(m5) = map.other_fields().get(&tag::MD5_CHECKSUM) {
            let m5 = m5.to_string().to_ascii_lowercase();
            if !known.iter().any(|c| c.2.iter().map(|b| format!("{b:02x}")).collect::<String>() == m5) {
                return Err(crate::errors::err("BW-E019", format!("CRAM: {name} has M5 {m5}, not that of GRCh37 (hs37d5, hg19): another reference; give --reference with the FASTA the CRAM was compressed with")));
            }
        }
    }
    Ok(())
}

/// reference for reading CRAM without FASTA: every contig of the CRAM header in full length, the
/// built-in GRCh38 sequence where known, byte 0 elsewhere (vendor/noodles-cram/PATCH.md)
pub struct CramRef {
    lengths: HashMap<Vec<u8>, usize>,
    /// GRCh37 input: the GRCh37 windows of the pack (names as "chr17")
    g37: bool,
}

impl CramRef {
    pub fn new(header: &noodles::sam::Header) -> Self {
        let contigs: Vec<(String, u64)> = header.reference_sequences().iter().map(|(n, m)| (n.to_string(), m.length().get() as u64)).collect();
        CramRef {
            lengths: header.reference_sequences().iter().map(|(n, m)| (n.to_vec(), m.length().get())).collect(),
            g37: crate::lift::enabled() && crate::lift::is37(&contigs),
        }
    }
}

impl noodles::fasta::repository::Adapter for CramRef {
    fn get(&mut self, name: &[u8]) -> Option<io::Result<noodles::fasta::Record>> {
        let len = *self.lengths.get(name)?;
        let (chrom, segs) = if self.g37 { (crate::lift::canon(&String::from_utf8_lossy(name)), &pack().segs37) } else { (String::from_utf8_lossy(name).into_owned(), &pack().segs) };
        let mut seq = vec![0u8; len];
        for (c, s, q) in segs {
            if *c == chrom && (*s as usize) < len {
                let e = (*s as usize + q.len()).min(len);
                seq[*s as usize..e].copy_from_slice(&q[..e - *s as usize]);
            }
        }
        Some(Ok(noodles::fasta::Record::new(noodles::fasta::record::Definition::new(name.to_vec(), None), seq.into())))
    }
}

/// GRCh38 lengths of the two chromosomes; an input aligned to another assembly is refused
pub const GRCH38: [(&str, u64); 2] = [("chr13", 114_364_328), ("chr17", 83_257_441)];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pack_round_trip_and_lookup() {
        let p = Pack {
            source: "test".into(),
            contigs: vec![("chr1".into(), 1000)],
            md5: vec![[7; 16]],
            segs: vec![("chr1".into(), 100, b"ACGTACGTAC".to_vec())],
            unique_bits: vec![vec![0b0000_0101, 0]],
            decoys: vec![(7, vec![("chr2".into(), 5, 9)])],
            lift: vec![("chr1".into(), 100, 200, 50)],
            tables37: vec![("t".into(), vec![("1".into(), 900, [3; 16])])],
            segs37: vec![("chr1".into(), 50, b"ACGT".to_vec())],
        };
        let mut gz = flate2::write::GzEncoder::new(vec![], flate2::Compression::best());
        std::io::Write::write_all(&mut gz, &p.encode()).unwrap();
        let q = Pack::decode(&gz.finish().unwrap()).unwrap();
        assert_eq!(q.encode(), p.encode());
        assert_eq!(q.get("chr1", 102, 106), Some(&b"GTAC"[..]));
        assert_eq!(q.get("chr1", 95, 106), None);
        assert_eq!(q.decoys[0].1[0], ("chr2".into(), 5, 9));
    }

    #[test]
    fn built_in_pack_is_grch38() {
        let p = pack();
        for (c, l) in GRCH38 {
            assert_eq!(p.contigs.iter().find(|x| x.0 == c).map(|x| x.1), Some(l), "{c}");
        }
        assert!(p.get("chr17", 43_044_294, 43_170_327).is_some(), "BRCA1 region missing");
        assert!(p.get("chr13", 32_315_076, 32_400_268).is_some(), "BRCA2 region missing");
    }
}
