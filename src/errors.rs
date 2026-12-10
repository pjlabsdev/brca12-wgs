//! Stable error codes (as kir-wgs and hla-wgs). Every way a run can end with an error has a code here,
//! with what happened, the usual cause and what to do. The codes never change their meaning; new ones
//! get new numbers. docs/manual/errors.md documents each code (a test checks that every code is there).

pub struct Code {
    pub code: &'static str,
    pub what: &'static str,
    pub cause: &'static str,
    pub fix: &'static str,
}

pub const CODES: &[Code] = &[
    Code { code: "BW-E001", what: "wrong command line", cause: "too few arguments, an unknown subcommand or a value that is not a number", fix: "run brca12-wgs without arguments to see the usage lines, or use the start file" },
    Code { code: "BW-E010", what: "input file not found", cause: "a FASTQ, BAM, CRAM, BED or reference path does not exist", fix: "check the path; paths with spaces must be quoted" },
    Code { code: "BW-E011", what: "input file empty", cause: "a file of size 0, often an interrupted download or copy", fix: "copy or download the file again" },
    Code { code: "BW-E012", what: "input is a folder", cause: "a folder was given where a file is expected", fix: "give the file inside the folder" },
    Code { code: "BW-E013", what: "index missing", cause: "a BAM or CRAM file needs its index (.bai, .csi or .crai) next to it", fix: "create it with: samtools index FILE" },
    Code { code: "BW-E014", what: "input damaged", cause: "the BAM, CRAM or FASTQ file is not valid or ends early (truncated download, failing disk)", fix: "check the file (samtools quickcheck, gzip -t) and copy it again" },
    Code { code: "BW-E015", what: "input not readable", cause: "reading failed again after all retries (disconnected drive, network share gone)", fix: "reconnect the drive or copy the input to a local disk; BRCA12_IO_RETRIES sets the number of retries" },
    Code { code: "BW-E016", what: "FASTQ format error", cause: "a record is malformed, or the two FASTQ files do not hold the same pairs in the same order", fix: "give the R1 and R2 files of the same run; check them with a FASTQ validator" },
    Code { code: "BW-E017", what: "reference missing", cause: "a read of a CRAM file lies outside the part of GRCh38 built into the program (other --regions), or the FASTA given has no .fai index next to it", fix: "give the GRCh38 FASTA the CRAM was compressed with by --reference, with its index (samtools faidx)" },
    Code { code: "BW-E018", what: "no reads of BRCA1/BRCA2", cause: "no read pair of the FASTQ files belongs to the gene regions: wrong files, or another species or reference", fix: "give whole-genome FASTQ of a human sample, or a BAM/CRAM aligned to GRCh38" },
    Code { code: "BW-E019", what: "reference does not fit", cause: "a gene region or transcript is not in the reference, the MANE transcript does not translate on it, or chr13/chr17 of the input have other lengths than in GRCh38 (another assembly)", fix: "use data aligned to GRCh38 (chromosome names chr13, chr17), or give the FASTA the data were aligned to by --reference" },
    Code { code: "BW-E020", what: "results cannot be written", cause: "the output folder does not exist or is read-only, or the disk is full", fix: "choose a writable folder with free space as OUTPREFIX" },
    Code { code: "BW-E021", what: "result file unreadable", cause: "the JSON or log given to brca12-wgs html or diag is missing or not a brca12-wgs 2 result", fix: "give the PREFIX.json or PREFIX.log.jsonl written by a run" },
    Code { code: "BW-E099", what: "internal error", cause: "a state the program does not expect (a bug)", fix: "send the diagnostic package (brca12-wgs diag PREFIX) with a description to the issue tracker" },
];

pub fn find(code: &str) -> Option<&'static Code> {
    CODES.iter().find(|c| c.code == code)
}

/// an error that carries its code at the start of its message ("BW-E018 ..."), for io::Result paths
pub fn err(code: &str, msg: impl std::fmt::Display) -> std::io::Error {
    std::io::Error::other(format!("{code} {msg}"))
}

/// the code of an error from a run: its own code if it carries one, otherwise from its kind
pub fn classify(e: &std::io::Error) -> (&'static str, String) {
    let m = e.to_string();
    if let Some(c) = CODES.iter().find(|c| m.starts_with(c.code)) {
        return (c.code, m[c.code.len()..].trim_start().to_string());
    }
    let code = match e.kind() {
        std::io::ErrorKind::NotFound => "BW-E010",
        std::io::ErrorKind::PermissionDenied => "BW-E020",
        std::io::ErrorKind::InvalidData | std::io::ErrorKind::UnexpectedEof => "BW-E014",
        _ => "BW-E015",
    };
    (code, m)
}

/// end the run: message on stderr with the code and what to do, event in the run log, exit code 1
pub fn fail(code: &str, msg: &str) -> ! {
    let c = find(code);
    eprintln!("error {code}: {msg}");
    if let Some(c) = c {
        eprintln!("  what to do: {}", c.fix);
    }
    crate::runlog::error(code, msg);
    crate::runlog::finish(false, vec![]);
    std::process::exit(1)
}

/// panics become BW-E099 with their place in the code, in the log and on stderr
pub fn install_panic_hook() {
    let prev = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let at = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
        let msg = info.payload().downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| info.payload().downcast_ref::<String>().cloned()).unwrap_or_default();
        crate::runlog::error("BW-E099", &format!("{msg} at {at}"));
        prev(info);
    }));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codes_unique_and_documented() {
        let doc = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/docs/manual/errors.md")).unwrap();
        let mut seen = std::collections::HashSet::new();
        for c in CODES {
            assert!(seen.insert(c.code), "{} twice", c.code);
            assert!(doc.contains(&format!("## {}", c.code)), "{} missing in docs/manual/errors.md", c.code);
        }
    }

    /// every code the program can raise is in the table, and nothing ends a run without a code
    #[test]
    fn codes_in_source_known() {
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/src");
        for e in std::fs::read_dir(dir).unwrap() {
            let p = e.unwrap().path();
            if p.extension().map_or(true, |x| x != "rs") {
                continue;
            }
            let s = std::fs::read_to_string(&p).unwrap();
            for (i, _) in s.match_indices("\"BW-E") {
                let code = &s[i + 1..(i + 8).min(s.len())];
                if !code[4..].bytes().all(|b| b.is_ascii_digit()) {
                    continue;
                }
                assert!(find(code).is_some(), "{} in {} not in CODES", code, p.display());
            }
            if !p.ends_with("errors.rs") {
                assert!(!s.contains(concat!("util::", "die(")), "{} still ends a run without a code", p.display());
            }
        }
    }

    #[test]
    fn classify_keeps_own_code() {
        let (c, m) = classify(&err("BW-E018", "no read pair"));
        assert_eq!((c, m.as_str()), ("BW-E018", "no read pair"));
        let (c, _) = classify(&std::io::Error::new(std::io::ErrorKind::NotFound, "x"));
        assert_eq!(c, "BW-E010");
    }
}
