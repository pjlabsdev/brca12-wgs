//! Alignment input: indexed BAM or CRAM, read per region through the index (no whole-file pass).
//! Every record is handed on as a `Read` with the fields the analyses need. Research use only.
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::cigar::op::Kind;
use std::io;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    Match,     // M, =, X: consumes reference and read
    Ins,       // I
    Del,       // D
    Skip,      // N
    SoftClip,  // S
    HardClip,  // H
    Pad,       // P
}

#[derive(Clone, Debug)]
pub struct Read {
    pub name: Vec<u8>,
    pub flags: u16,
    pub tid: i32,
    pub start: u64, // 0-based alignment start
    pub end: u64,   // 0-based exclusive alignment end
    pub mapq: u8,
    pub cigar: Vec<(Op, u32)>,
    pub mate_tid: i32,
    pub mate_start: i64, // 0-based, -1 if none
    pub tlen: i64,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub nm: Option<i64>, // NM tag (edit distance)
    pub sa: Option<String>, // SA tag (supplementary alignments), as in SAM
}

pub const UNMAPPED: u16 = 0x4;
pub const SECONDARY: u16 = 0x100;
pub const QCFAIL: u16 = 0x200;
pub const DUPLICATE: u16 = 0x400;
pub const SUPPLEMENTARY: u16 = 0x800;
pub const PAIRED: u16 = 0x1;
pub const PROPER_PAIR: u16 = 0x2;
pub const MATE_UNMAPPED: u16 = 0x8;
pub const REVERSE: u16 = 0x10;
pub const MATE_REVERSE: u16 = 0x20;
pub const FIRST: u16 = 0x40;

fn err<E: std::fmt::Display>(e: E) -> io::Error {
    io::Error::other(e.to_string())
}

fn convert(r: &RecordBuf, tid_of: &dyn Fn(Option<usize>) -> i32) -> Option<Read> {
    let start = r.alignment_start().map(|p| p.get() as u64 - 1);
    let cigar: Vec<(Op, u32)> = r
        .cigar()
        .as_ref()
        .iter()
        .map(|o| {
            let k = match o.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => Op::Match,
                Kind::Insertion => Op::Ins,
                Kind::Deletion => Op::Del,
                Kind::Skip => Op::Skip,
                Kind::SoftClip => Op::SoftClip,
                Kind::HardClip => Op::HardClip,
                Kind::Pad => Op::Pad,
            };
            (k, o.len() as u32)
        })
        .collect();
    let start = start?;
    let span: u64 = cigar.iter().filter(|(k, _)| matches!(k, Op::Match | Op::Del | Op::Skip)).map(|&(_, l)| l as u64).sum();
    Some(Read {
        name: r.name().map(|n| n.to_vec()).unwrap_or_default(),
        flags: u16::from(r.flags()),
        tid: tid_of(r.reference_sequence_id()),
        start,
        end: start + span,
        mapq: r.mapping_quality().map(|m| m.get()).unwrap_or(255),
        cigar,
        mate_tid: tid_of(r.mate_reference_sequence_id()),
        mate_start: r.mate_alignment_start().map(|p| p.get() as i64 - 1).unwrap_or(-1),
        tlen: r.template_length() as i64,
        // upper case: a CRAM decoded with a soft-masked FASTA (hg19) gives lower-case matched bases
        seq: r.sequence().as_ref().to_ascii_uppercase(),
        qual: r.quality_scores().as_ref().to_vec(),
        nm: r.data().get(&noodles::sam::alignment::record::data::field::Tag::EDIT_DISTANCE).and_then(|v| v.as_int()),
        sa: r.data().get(&noodles::sam::alignment::record::data::field::Tag::OTHER_ALIGNMENTS).and_then(|v| match v {
            noodles::sam::alignment::record_buf::data::field::Value::String(s) => Some(String::from_utf8_lossy(s.as_ref()).into_owned()),
            _ => None,
        }),
    })
}

/// Contig names and lengths from the header of an alignment file.
pub fn contigs(path: &str, reference: Option<&str>) -> io::Result<Vec<(String, u64)>> {
    let raw = raw_contigs(path, reference)?;
    // GRCh37 input: names as in GRCh38 ("chr17"), chr13 and chr17 with their GRCh38 lengths (src/lift.rs)
    if crate::lift::input_is37(path, reference) {
        return Ok(raw
            .into_iter()
            .map(|(n, l)| {
                let c = crate::lift::canon(&n);
                let l = crate::refseq::GRCH38.iter().find(|x| x.0 == c).map(|x| x.1).unwrap_or(l);
                (c, l)
            })
            .collect());
    }
    Ok(raw)
}

/// Contig names and lengths exactly as in the header.
pub fn raw_contigs(path: &str, reference: Option<&str>) -> io::Result<Vec<(String, u64)>> {
    let mut out = vec![];
    with_reader(path, reference, &mut |hdr, _| {
        out = hdr.reference_sequences().iter().map(|(n, m)| (n.to_string(), m.length().get() as u64)).collect();
        Ok(false)
    })?;
    Ok(out)
}

/// Raw header text (for @RG and @PG).
pub fn header_text(path: &str, reference: Option<&str>) -> io::Result<String> {
    let mut text = String::new();
    with_reader(path, reference, &mut |hdr, _| {
        let mut w = noodles::sam::io::Writer::new(Vec::new());
        w.write_header(hdr)?;
        text = String::from_utf8_lossy(&w.into_inner()).into_owned();
        Ok(false)
    })?;
    Ok(text)
}

enum Rd {
    Bam(noodles::bam::io::Reader<noodles::bgzf::io::Reader<std::fs::File>>, noodles::bam::Index),
    /// the bool: read with the built-in reference (bases outside it are byte 0)
    Cram(noodles::cram::io::Reader<std::fs::File>, noodles::cram::crai::Index, bool),
}

fn open(path: &str, reference: Option<&str>) -> io::Result<(Rd, noodles::sam::Header)> {
    if path.to_ascii_lowercase().ends_with(".cram") {
        use noodles::{cram, fasta};
        let repo = match reference {
            Some(src) => fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(
                fasta::io::indexed_reader::Builder::default().build_from_path(src).map_err(err)?,
            )),
            // no FASTA: the built-in GRCh38 reference, every contig of the header in full length
            None => {
                let header = cram::io::reader::Builder::default().build_from_path(path)?.read_header()?;
                crate::refseq::cram_check(&header)?;
                fasta::Repository::new(crate::refseq::CramRef::new(&header))
            }
        };
        let mut rd = cram::io::reader::Builder::default().set_reference_sequence_repository(repo).build_from_path(path)?;
        let header = rd.read_header()?;
        let index = cram::fs::read_associated_index(path)?;
        Ok((Rd::Cram(rd, index, reference.is_none()), header))
    } else {
        use noodles::bam;
        let mut rd = bam::io::reader::Builder::default().build_from_path(path)?;
        let header = rd.read_header()?;
        let index = bam::fs::read_associated_index(path)
            .or_else(|_| {
                let alt = path.strip_suffix(".bam").map(|b| format!("{b}.bai")).unwrap_or_default();
                bam::bai::fs::read(&alt).map(bam::Index::Bai)
            })
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("index .bam.bai/.bai/.csi needed next to {path}: {e}")))?;
        Ok((Rd::Bam(rd, index), header))
    }
}

fn with_reader(path: &str, reference: Option<&str>, f: &mut dyn FnMut(&noodles::sam::Header, &mut Rd) -> io::Result<bool>) -> io::Result<()> {
    let (mut rd, header) = open(path, reference)?;
    f(&header, &mut rd)?;
    Ok(())
}

/// Hand every record overlapping `region` ("chr17:43044295-43170327", 1-based inclusive) to `f`.
pub fn fetch(path: &str, reference: Option<&str>, region: &str, f: &mut dyn FnMut(&Read)) -> io::Result<u64> {
    fetch_with(path, reference, region, false, f)
}

/// as `fetch`, for depth only (positions, CIGAR, flags, MAPQ): a CRAM read with the built-in
/// reference may lie outside it there; its bases are unknown and must not be used
pub fn fetch_depth(path: &str, reference: Option<&str>, region: &str, f: &mut dyn FnMut(&Read)) -> io::Result<u64> {
    fetch_with(path, reference, region, true, f)
}

fn fetch_with(path: &str, reference: Option<&str>, region: &str, depth_only: bool, f: &mut dyn FnMut(&Read)) -> io::Result<u64> {
    let (rd, header) = open(path, reference)?;
    let tid_of = |id: Option<usize>| id.map(|i| i as i32).unwrap_or(-1);
    let names: Vec<String> = header.reference_sequences().keys().map(|k| k.to_string()).collect();
    // GRCh37 input: the GRCh38 region in GRCh37 pieces, one per chain block (src/lift.rs)
    let queries: Vec<(noodles::core::Region, Option<(u64, u64, i64)>)> = if crate::lift::input_is37(path, reference) {
        let (c, se) = region.rsplit_once(':').ok_or_else(|| io::Error::other(format!("region {region}")))?;
        let (s, e) = se.split_once('-').ok_or_else(|| io::Error::other(format!("region {region}")))?;
        let (s, e): (u64, u64) = (s.replace(',', "").parse().map_err(err)?, e.replace(',', "").parse().map_err(err)?);
        let Some(name) = names.iter().find(|n| crate::lift::canon(n) == c) else { return Ok(0) };
        crate::lift::pieces(c, s - 1, e)
            .into_iter()
            .map(|(qs, qe, bs, be, off)| Ok((format!("{name}:{}-{qe}", qs + 1).parse().map_err(err)?, Some((bs, be, off)))))
            .collect::<io::Result<_>>()?
    } else {
        vec![(region.parse().map_err(err)?, None)]
    };
    let mut n = 0u64;
    let mut handle = |read: Read, lift: Option<(u64, u64, i64)>, builtin: bool| -> io::Result<()> {
        // safety net: bases from outside the built-in reference are never used
        if builtin && !depth_only && read.seq.contains(&0) {
            let chrom = names.get(read.tid.max(0) as usize).cloned().unwrap_or_default();
            return Err(crate::errors::err("BW-E017", format!("{path}: a read at {chrom}:{} lies outside the GRCh38 part built into the program; give --reference with the FASTA the CRAM was compressed with", read.start + 1)));
        }
        let read = match lift {
            Some((bs, be, off)) => match crate::lift::read(&read, &names, bs, be, off) {
                Some(r) => r,
                None => return Ok(()),
            },
            None => read,
        };
        n += 1;
        f(&read);
        Ok(())
    };
    match rd {
        Rd::Bam(mut rd, index) => {
            for (region, lift) in &queries {
                for r in rd.query(&header, &index, region)?.records() {
                    let r = r?;
                    let buf = RecordBuf::try_from_alignment_record(&header, &r)?;
                    if let Some(read) = convert(&buf, &tid_of) {
                        handle(read, *lift, false)?;
                    }
                }
            }
        }
        Rd::Cram(mut rd, index, builtin) => {
            for (region, lift) in &queries {
                for r in rd.query(&header, &index, region)?.records() {
                    let r = r?;
                    let buf = RecordBuf::try_from_alignment_record(&header, &r)?;
                    if let Some(read) = convert(&buf, &tid_of) {
                        handle(read, *lift, builtin)?;
                    }
                }
            }
        }
    }
    Ok(n)
}
