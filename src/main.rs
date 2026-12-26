//! brca12-wgs 2.0: BRCA1/BRCA2 germline analysis from whole-genome sequencing in
//! one program, without external tools. Research use only (RUO).
mod aln;
mod annot;
mod assemble;
mod caller;
mod cancer;
mod coverage;
mod errors;
mod exon_cnv;
mod exons;
mod fastq;
mod hgvs;
mod lift;
mod liftblocks;
mod charts;
mod html;
mod mcp;
mod output;
mod reads;
mod readstats;
mod refseq;
mod report;
mod runlog;
mod sv;
mod panel;
mod phase;
mod tract;
mod util;
mod update;

const TOOL: update::Tool = update::Tool { name: "brca12-wgs", package: "brca12-wgs-2", repo: "pjlabsdev/brca12-wgs", no_update: "BRCA12_NO_UPDATE", lang: "BRCA12_LANG", version: env!("CARGO_PKG_VERSION") };

use std::io::{self, BufRead};

const USAGE: &str = "brca12-wgs 2.0.0 (research use only)

usage:
  brca12-wgs INPUT.bam|INPUT.cram OUTPREFIX [--exons BED] [--regions BED] [--reference REF.fa]
  brca12-wgs R1.fastq.gz R2.fastq.gz OUTPREFIX [--threads N]
      no reference genome needed: the GRCh38 sequence the analysis reads (gene regions +/- 250 kb,
      decoys, genome-unique 31-mers, MD5 of every contig) is built into the program, also for CRAM;
      --reference GRCh38.fa gives the same result
      paired whole-genome FASTQ: the reads of BRCA1/BRCA2 are found by genome-unique 31-mers,
      aligned inside the program (own aligner) to OUTPREFIX.bam, then analysed as below
      the analysis: writes OUTPREFIX.tsv (one line per gene), OUTPREFIX.variants.tsv (one line per
      small variant with HGVS, ClinVar and gnomAD), OUTPREFIX.exons.tsv (one line per exon with its
      certainty) and OUTPREFIX.json (schema genome.brca12.v2); see docs/output-2.md
      a run also writes its log PREFIX.log.jsonl and PREFIX.log.txt (schema genome.log.v1);
      --trace chr17:43064827,BRCA2_ex11 (or BRCA12_TRACE) follows positions, genes or exons in detail
  brca12-wgs html PREFIX.json
      the result page PREFIX.html again from PREFIX.json
  brca12-wgs report PREFIX.json [--text de|en]
      the report part for Genome PREFIX.report.json (genome.report.v1) again; --text prints it as text
  brca12-wgs mcp
      MCP server over stdio for Claude and other agents: start runs, read status, results and log
  brca12-wgs diag PREFIX
      PREFIX.diag.tar with the run log and the program version (no reads, no results) for a bug report
  brca12-wgs update [--check]
      newer release from GitHub into the folder of this program (--check: only look, exit code 10 = newer)
  brca12-wgs coverage <BAM|CRAM> [--reference REF.fa] [--exons EXONS.bed] [--min-mapq 20]
      exon depth like mosdepth (MAPQ filter, flags 0x704 skipped, mate overlap once):
      name, mean depth and bases >= 10/20/30x per exon, tab-separated on stdout
  brca12-wgs exons <BAM|CRAM> [--reference REF.fa] [--exons EXONS.bed] [--regions REGIONS.bed]
      exon table (depth, >= 10/20/30x, share of reads with MAPQ < 20, dosage against the chromosome
      median, status), chromosome medians and low-coverage intervals as JSON (1.1 schema)
  brca12-wgs readqc <BAM|CRAM> [--reference REF.fa] [--regions REGIONS.bed] [--padding 200]
      read statistics over the calling regions (gene regions +/- padding) like samtools stats
  brca12-wgs call <BAM|CRAM> OUT.vcf [--reference REF.fa] [--regions BED] [--padding 200] [--sample NAME] [--repeats FILE.tsv]
      SNVs and indels in the gene regions (+/- padding) with the own caller, as VCF; --repeats: how
      sure the length of every repeat is
  brca12-wgs annotate <VCF> [--reference REF.fa]
      HGVS c./p. and consequence on the MANE Select transcripts for every allele of a VCF
  brca12-wgs depth <BAM|CRAM> <chrom:start-end> [--reference REF.fa] [--min-mapq 20] [--no-mate-overlap]
      per-base depth (1-based positions), like mosdepth per-base or (--no-mate-overlap) samtools depth -a
  brca12-wgs build-refpack GRCh38.fa OUT.pack.gz [--regions BED]
      the built-in reference pack (assets/grch38_brca12.pack.gz) from a GRCh38 FASTA with .fai
";

fn arg(args: &[String], key: &str) -> Option<String> {
    args.iter().position(|a| a == key).and_then(|i| args.get(i + 1)).cloned()
}

/// exon and gene-region BEDs carried in the binary (used when --exons / --regions are not given)
const EXONS_BED: &str = include_str!("../assets/brca12_exons.bed");
const REGIONS_BED: &str = include_str!("../assets/brca12_regions.bed");

fn read_bed(path: &str) -> io::Result<Vec<(String, u64, u64, String)>> {
    let text = match path {
        "assets/brca12_exons.bed" => EXONS_BED.to_string(),
        "assets/brca12_regions.bed" => REGIONS_BED.to_string(),
        p => std::fs::read_to_string(p).map_err(|e| io::Error::other(format!("{p}: {e}")))?,
    };
    let mut out = vec![];
    for line in text.lines() {
        let line = line.to_string();
        if line.is_empty() || line.starts_with('#') || line.starts_with("track") {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 3 {
            continue;
        }
        let name = f.get(3).copied().unwrap_or("").to_string();
        out.push((f[0].to_string(), f[1].parse().unwrap_or(0), f[2].parse().unwrap_or(0), name));
    }
    Ok(out)
}

fn cmd_coverage(args: &[String]) -> io::Result<()> {
    let input = args.first().filter(|a| !a.starts_with("--")).cloned().ok_or_else(|| io::Error::other("input BAM/CRAM missing"))?;
    let reference = arg(args, "--reference");
    let exons = arg(args, "--exons").unwrap_or_else(|| "assets/brca12_exons.bed".into());
    let min_mapq: u8 = arg(args, "--min-mapq").and_then(|v| v.parse().ok()).unwrap_or(20);
    let bed = read_bed(&exons)?;
    let flt = coverage::Filter { min_mapq, ..coverage::MOSDEPTH };
    // one window per contig over all its exons: each read is fetched once
    let mut chroms: Vec<String> = bed.iter().map(|b| b.0.clone()).collect();
    chroms.dedup();
    for chrom in chroms {
        let rows: Vec<_> = bed.iter().filter(|b| b.0 == chrom).collect();
        let s = rows.iter().map(|b| b.1).min().unwrap();
        let e = rows.iter().map(|b| b.2).max().unwrap();
        let d = coverage::depth(&input, reference.as_deref(), &chrom, s, e, flt)?;
        for b in rows {
            let st = coverage::interval_stats(&chrom, b.1, b.2, &b.3, &d, s, &[10, 20, 30]);
            let th: Vec<String> = st.at_least.iter().map(|(_, n)| n.to_string()).collect();
            println!("{}\t{}\t{}\t{}\t{:.2}\t{}", st.chrom, st.start, st.end, st.name, st.mean, th.join("\t"));
        }
    }
    Ok(())
}

fn cmd_depth(args: &[String]) -> io::Result<()> {
    let input = args.first().cloned().ok_or_else(|| io::Error::other("input BAM/CRAM missing"))?;
    let region = args.get(1).cloned().ok_or_else(|| io::Error::other("region chrom:start-end missing"))?;
    let (chrom, range) = region.rsplit_once(':').ok_or_else(|| io::Error::other("region must be chrom:start-end"))?;
    let (s, e) = range.split_once('-').ok_or_else(|| io::Error::other("region must be chrom:start-end"))?;
    let (s, e): (u64, u64) = (s.replace(',', "").parse().map_err(io::Error::other)?, e.replace(',', "").parse().map_err(io::Error::other)?);
    let min_mapq: u8 = arg(args, "--min-mapq").and_then(|v| v.parse().ok()).unwrap_or(20);
    let mut flt = coverage::Filter { min_mapq, ..coverage::MOSDEPTH };
    if args.iter().any(|a| a == "--no-mate-overlap") {
        flt.mate_overlap_once = false;
    }
    let d = coverage::depth(&input, arg(args, "--reference").as_deref(), chrom, s - 1, e, flt)?;
    for (i, v) in d.iter().enumerate() {
        println!("{chrom}\t{}\t{v}", s + i as u64);
    }
    Ok(())
}

fn cmd_exons(args: &[String]) -> io::Result<()> {
    let input = args.first().filter(|a| !a.starts_with("--")).cloned().ok_or_else(|| io::Error::other("input BAM/CRAM missing"))?;
    let reference = arg(args, "--reference");
    let exons = read_bed(&arg(args, "--exons").unwrap_or_else(|| "assets/brca12_exons.bed".into()))?;
    let regions = read_bed(&arg(args, "--regions").unwrap_or_else(|| "assets/brca12_regions.bed".into()))?;
    let contigs = reads::contigs(&input, reference.as_deref())?;
    let len = |c: &str| contigs.iter().find(|(n, _)| n == c).map(|&(_, l)| l);
    let v = exons::table(&input, reference.as_deref(), &exons, &regions, &len, &exons::DEFAULT)?;
    println!("{}", serde_json::to_string_pretty(&v).map_err(io::Error::other)?);
    Ok(())
}

fn cmd_readqc(args: &[String]) -> io::Result<()> {
    let input = args.first().filter(|a| !a.starts_with("--")).cloned().ok_or_else(|| io::Error::other("input BAM/CRAM missing"))?;
    let reference = arg(args, "--reference");
    guard37(&input, reference.as_deref());
    let pad: u64 = arg(args, "--padding").and_then(|v| v.parse().ok()).unwrap_or(200);
    let mut regs: Vec<(String, u64, u64)> = read_bed(&arg(args, "--regions").unwrap_or_else(|| "assets/brca12_regions.bed".into()))?
        .into_iter()
        .map(|(c, s, e, _)| (c, s.saturating_sub(pad), e + pad))
        .collect();
    regs.sort();
    let v = readstats::region_stats(&input, reference.as_deref(), &regs)?;
    println!("{}", serde_json::to_string_pretty(&v).map_err(io::Error::other)?);
    Ok(())
}

/// everything that can be known before the first read is checked here (as in hla-wgs), so that a
/// wrong path, a missing index or a read-only folder is reported at once and not after minutes
fn preflight(inputs: &[&str], reference: Option<&str>, out: &str) {
    let need = |p: &str, what: &str| match std::fs::metadata(p) {
        Err(e) => errors::fail(if what.starts_with("reference") { "BW-E017" } else { "BW-E010" }, &format!("{what} not found: {p} ({e})")),
        Ok(m) if m.is_file() && m.len() == 0 => errors::fail("BW-E011", &format!("{what} is empty: {p}")),
        Ok(m) if m.is_dir() => errors::fail("BW-E012", &format!("{what} is a folder, not a file: {p}")),
        Ok(_) => {}
    };
    for p in inputs {
        let l = p.to_ascii_lowercase();
        need(p, if l.contains(".fq") || l.contains(".fastq") { "FASTQ" } else { "input file" });
        let cands: Vec<String> = if l.ends_with(".cram") {
            vec![format!("{p}.crai")]
        } else if l.ends_with(".bam") {
            vec![format!("{p}.bai"), format!("{p}.csi"), format!("{}.bai", &p[..p.len() - 4])]
        } else {
            vec![]
        };
        if !cands.is_empty() && !cands.iter().any(|c| std::path::Path::new(c).is_file()) {
            errors::fail("BW-E013", &format!("index not found for {p}: expected {}", cands.join(" or ")));
        }
    }
    match reference {
        Some(r) => {
            need(r, "reference FASTA");
            need(&format!("{r}.fai"), "reference FASTA index (.fai)");
        }
        // without --reference the built-in GRCh38 pack is used (also for CRAM: src/refseq.rs); the
        // input must be aligned to GRCh38
        None => {
            for p in inputs.iter().filter(|p| { let l = p.to_ascii_lowercase(); l.ends_with(".bam") || l.ends_with(".cram") }) {
                let contigs = match reads::contigs(p, None) {
                    Ok(c) => c,
                    Err(e) if e.to_string().starts_with("BW-E019") => errors::fail("BW-E019", e.to_string().trim_start_matches("BW-E019 ")),
                    Err(_) => continue,
                };
                if lift::enabled() && lift::is37(&reads::raw_contigs(p, None).unwrap_or_default()) {
                    continue;
                }
                {
                    for (c, l) in refseq::GRCH38 {
                        if let Some((n, have)) = contigs.iter().find(|x| x.0 == c || x.0 == c.trim_start_matches("chr")) {
                            if *have != l {
                                errors::fail("BW-E019", &format!("{p}: {n} has {have} bp, GRCh38 {c} has {l} bp (GRCh37 {}): the input is aligned to another assembly", lift::GRCH37.iter().find(|x| x.0 == c).map(|x| x.1).unwrap_or(0)));
                            }
                        }
                    }
                }
            }
        }
    }
    if let Some(dir) = std::path::Path::new(out).parent().filter(|d| !d.as_os_str().is_empty()) {
        if let Err(e) = std::fs::create_dir_all(dir) {
            errors::fail("BW-E020", &format!("cannot create the output folder {}: {e}", dir.display()));
        }
    }
    let probe = format!("{out}.tsv");
    let existed = std::path::Path::new(&probe).exists();
    match std::fs::OpenOptions::new().append(true).create(true).open(&probe) {
        Ok(_) => {
            if !existed {
                let _ = std::fs::remove_file(&probe);
            }
        }
        Err(e) => errors::fail("BW-E020", &format!("cannot write results to {probe}: {e}")),
    }
}

fn cmd_run(args: &[String]) -> io::Result<()> {
    // in a terminal: offer a newer release before the run (BRCA12_NO_UPDATE=1 switches it off)
    update::on_start(&TOOL);
    let pos: Vec<&String> = {
        let mut v = vec![];
        let mut i = 0;
        while i < args.len() {
            if args[i].starts_with("--") { i += 2; continue; }
            v.push(&args[i]);
            i += 1;
        }
        v
    };
    let is_fq = |p: &str| {
        let l = p.to_ascii_lowercase();
        [".fq", ".fastq", ".fq.gz", ".fastq.gz"].iter().any(|x| l.ends_with(x))
    };
    let reference = arg(args, "--reference");
    // run log PREFIX.log.jsonl / PREFIX.log.txt (genome.log.v1) from here on
    let fastq_in = matches!(pos.as_slice(), [a, b, _, ..] if is_fq(a) && is_fq(b));
    let out_prefix = match pos.as_slice() {
        [_, _, p, ..] if fastq_in => p.as_str(),
        [_, p, ..] => p.as_str(),
        _ => "",
    };
    if !out_prefix.is_empty() {
        // the output folder first, so that also a failed check of the inputs is in the log
        if let Some(dir) = std::path::Path::new(out_prefix).parent().filter(|d| !d.as_os_str().is_empty()) {
            if let Err(e) = std::fs::create_dir_all(dir) {
                errors::fail("BW-E020", &format!("cannot create the output folder {}: {e}", dir.display()));
            }
        }
        if let Err(e) = runlog::start(out_prefix) {
            errors::fail("BW-E020", &format!("cannot write the run log {out_prefix}.log.jsonl: {e}"));
        }
        let inputs: Vec<serde_json::Value> = pos[..if fastq_in { 2 } else { 1 }].iter().map(|p| runlog::file_info(p)).collect();
        let threads = arg(args, "--threads").and_then(|v| v.parse::<usize>().ok()).unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4));
        runlog::header(
            if fastq_in { "fastq" } else { "aligned" },
            &std::env::args().collect::<Vec<_>>(),
            serde_json::json!({"threads": threads, "exons": arg(args, "--exons").unwrap_or("built-in MANE Select exons".into()),
                               "regions": arg(args, "--regions").unwrap_or("built-in gene regions".into()), "calling_padding": 200,
                               "trace": arg(args, "--trace")}),
            inputs,
            reference.as_deref().map(|r| serde_json::json!({"fasta": runlog::file_info(r), "fai": runlog::file_info(&format!("{r}.fai"))})).unwrap_or_else(refseq::pack_info),
        );
    }
    // paired FASTQ: R1 R2 OUTPREFIX -> the reads of BRCA1/BRCA2 are aligned to OUTPREFIX.bam first
    match pos.as_slice() {
        [a, b, p, ..] if is_fq(a) && is_fq(b) => preflight(&[a.as_str(), b.as_str()], reference.as_deref(), p),
        [i, p, ..] => preflight(&[i.as_str()], reference.as_deref(), p),
        _ => {}
    }
    let fq_bam;
    let (input, prefix) = match pos.as_slice() {
        [a, b, p, ..] if is_fq(a) && is_fq(b) => {
            let reference = refseq::choose(reference.clone());
            let reference = reference.as_str();
            let regions = read_bed(&arg(args, "--regions").unwrap_or_else(|| "assets/brca12_regions.bed".into()))?;
            if let Some(dir) = std::path::Path::new(p.as_str()).parent() {
                if !dir.as_os_str().is_empty() { std::fs::create_dir_all(dir)?; }
            }
            let threads = arg(args, "--threads").and_then(|v| v.parse().ok()).unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4));
            rayon::ThreadPoolBuilder::new().num_threads(threads).build_global().ok();
            let st = runlog::begin("align");
            fq_bam = fastq::to_bam(a, b, reference, &regions, p, threads)?;
            st.end(serde_json::json!({"bam": format!("{p}.bam")}));
            (fq_bam.as_str(), p.as_str())
        }
        [i, p, ..] => (i.as_str(), p.as_str()),
        _ => return Err(io::Error::other("usage: brca12-wgs INPUT.bam|INPUT.cram OUTPREFIX [--reference REF.fa]  or  brca12-wgs R1.fastq.gz R2.fastq.gz OUTPREFIX")),
    };
    let exons_bed = read_bed(&arg(args, "--exons").unwrap_or_else(|| "assets/brca12_exons.bed".into()))?;
    let regions = read_bed(&arg(args, "--regions").unwrap_or_else(|| "assets/brca12_regions.bed".into()))?;
    if let Some(dir) = std::path::Path::new(prefix).parent() {
        if !dir.as_os_str().is_empty() { std::fs::create_dir_all(dir)?; }
    }
    let t0 = std::time::Instant::now();
    if lift::input_is37(input, reference.as_deref()) {
        refseq::force_builtin();
        runlog::decision("read", "input", "GRCh37 input lifted to GRCh38", "chr13/chr17 have their GRCh37 lengths; reads are moved along ungapped blocks between the two sequences (BRCA12_LIFT37)", serde_json::json!({"assembly": "GRCh37"}));
    }
    output::run(&output::Run { input, reference: reference.as_deref(), prefix, exons: &exons_bed, regions: &regions,
                               calling_padding: 200, settings: &exons::DEFAULT })?;
    // report part for Genome (genome.report.v1), from PREFIX.json and the log header
    let st = runlog::begin("report_part");
    let part = report::write(prefix).map_err(|e| errors::err("BW-E020", e))?;
    st.end(serde_json::json!({"file": part.rsplit(['/', '\\']).next().unwrap_or(&part)}));
    let mut outputs: Vec<String> = ["html", "tsv", "variants.tsv", "exons.tsv", "sv.tsv", "json", "report.json"].iter().map(|x| format!("{prefix}.{x}")).collect();
    if *caller::LOW_GQ {
        outputs.insert(5, format!("{prefix}.repeats.tsv"));
    }
    if fastq_in {
        outputs.insert(0, format!("{prefix}.bam"));
    }
    runlog::finish(true, outputs.iter().map(|o| o.rsplit(['/', '\\']).next().unwrap_or(o).to_string()).collect());
    eprintln!("brca12-wgs: {prefix}.html, {prefix}.tsv, {prefix}.variants.tsv, {prefix}.exons.tsv, {prefix}.sv.tsv, {prefix}.json, {prefix}.report.json ({:.1} s)", t0.elapsed().as_secs_f64());
    Ok(())
}

/// GRCh37 input in a single step (call, sv, readqc, exon-cnv): the reads are lifted to GRCh38, so
/// the sequence comes from the built-in GRCh38 pack, as in `run`; a FASTA given only decodes CRAM
fn guard37(input: &str, reference: Option<&str>) {
    if lift::input_is37(input, reference) {
        refseq::force_builtin();
    }
}

/// `build-refpack GRCh38.fa OUT.pack.gz`: the built-in reference pack (src/refseq.rs)
fn cmd_build_refpack(args: &[String]) -> io::Result<()> {
    let (Some(r), Some(o)) = (args.first(), args.get(1)) else {
        return Err(io::Error::other("usage: brca12-wgs build-refpack GRCh38.fa OUT.pack.gz [--regions BED] [--grch37 hs37d5.fa --hg19 hg19.fa]"));
    };
    let regions = read_bed(&arg(args, "--regions").unwrap_or_else(|| "assets/brca12_regions.bed".into()))?;
    rayon::ThreadPoolBuilder::new().build_global().ok();
    let g37 = match (arg(args, "--grch37"), arg(args, "--hg19")) {
        (Some(a), Some(b)) => Some((a, b)),
        (None, None) => None,
        _ => return Err(io::Error::other("--grch37 hs37d5.fa and --hg19 hg19.fa go together")),
    };
    fastq::build_refpack(r, &regions, o, g37.as_ref().map(|(a, b)| (a.as_str(), b.as_str())))
}

fn cmd_call(args: &[String]) -> io::Result<()> {
    let input = args.first().cloned().ok_or_else(|| io::Error::other("input BAM/CRAM missing"))?;
    let out = args.get(1).cloned().ok_or_else(|| io::Error::other("output VCF missing"))?;
    let reference = refseq::choose(arg(args, "--reference"));
    guard37(&input, refseq::for_reads(&reference));
    let pad: u64 = arg(args, "--padding").and_then(|v| v.parse().ok()).unwrap_or(200);
    let regions = read_bed(&arg(args, "--regions").unwrap_or_else(|| "assets/brca12_regions.bed".into()))?;
    let sample = arg(args, "--sample").unwrap_or_else(|| {
        std::path::Path::new(&input).file_stem().and_then(|s| s.to_str()).unwrap_or("sample").to_string()
    });
    let mut regs: Vec<_> = regions.iter().map(|(c, s, e, _)| (c.clone(), s.saturating_sub(pad), e + pad)).collect();
    regs.sort();
    let t0 = std::time::Instant::now();
    let (mut calls, mut repeats) = (vec![], vec![]);
    for (c, s, e) in &regs {
        let (v, r) = caller::call_region(&input, &reference, c, *s, *e, &caller::DEFAULT)?;
        calls.extend(v);
        repeats.extend(r);
    }
    if let Some(p) = arg(args, "--repeats") {
        caller::write_repeats(&p, &repeats)?;
    }
    let contigs = reads::contigs(&input, refseq::for_reads(&reference))?;
    caller::write_vcf(&out, &sample, &contigs, &calls)?;
    eprintln!("brca12-wgs call: {} variants -> {out} ({:.1} s)", calls.len(), t0.elapsed().as_secs_f64());
    Ok(())
}

/// HGVS c./p. and consequence for every allele of a VCF (validation against Ensembl VEP)
fn cmd_annotate(args: &[String]) -> io::Result<()> {
    let input = args.first().cloned().ok_or_else(|| io::Error::other("input VCF missing"))?;
    let reference = refseq::choose(arg(args, "--reference"));
    let txs = hgvs::Tx::load(&reference)?;
    println!("id\tchrom\tpos\tref\talt\tgene\texon\tintron\tconsequence\thgvs_c\thgvs_p");
    for line in io::BufReader::new(std::fs::File::open(&input)?).lines() {
        let line = line?;
        if line.starts_with('#') { continue; }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 5 { continue; }
        let pos: u64 = f[1].parse().map_err(io::Error::other)?;
        for alt in f[4].split(',') {
            let a = hgvs::annotate(&txs, f[0], pos, f[3].as_bytes(), alt.as_bytes()).unwrap_or_default();
            let d = |o: &Option<String>| o.clone().unwrap_or("-".into());
            println!("{}\t{}\t{}\t{}\t{alt}\t{}\t{}\t{}\t{}\t{}\t{}", f[2], f[0], f[1], f[3], if a.gene.is_empty() { "-" } else { &a.gene },
                     d(&a.exon), d(&a.intron), if a.consequence.is_empty() { "-" } else { &a.consequence }, d(&a.hgvs_c), d(&a.hgvs_p));
        }
    }
    Ok(())
}

/// exon copy number alone (depths and the HMM result as JSON); --depths-only prints the depths
fn cmd_exon_cnv(args: &[String]) -> io::Result<()> {
    let input = args.first().filter(|a| !a.starts_with("--")).cloned().ok_or_else(|| io::Error::other("input BAM/CRAM missing"))?;
    let p = exon_cnv::panel();
    guard37(&input, arg(args, "--reference").as_deref());
    let d = exon_cnv::depths(&input, arg(args, "--reference").as_deref(), &p)?;
    if args.iter().any(|a| a == "--depths-only") {
        let mut keys: Vec<&String> = d.keys().collect();
        keys.sort();
        for k in keys {
            println!("{k}\t{}", d[k].map(|x| format!("{x:.6}")).unwrap_or("-".into()));
        }
        return Ok(());
    }
    println!("{}", serde_json::to_string_pretty(&exon_cnv::call(&p, &d, None)).map_err(io::Error::other)?);
    Ok(())
}

/// structural-variant and insertion signatures of the gene regions as JSON (1.1 field names)
fn cmd_sv(args: &[String]) -> io::Result<()> {
    let input = args.first().filter(|a| !a.starts_with("--")).cloned().ok_or_else(|| io::Error::other("input BAM/CRAM missing"))?;
    let reference = refseq::choose(arg(args, "--reference"));
    guard37(&input, refseq::for_reads(&reference));
    let regions = read_bed(&arg(args, "--regions").unwrap_or_else(|| "assets/brca12_regions.bed".into()))?;
    let v = sv::signals(&input, &reference, &regions)?;
    println!("{}", serde_json::to_string_pretty(&v).map_err(io::Error::other)?);
    Ok(())
}

/// the result page again from PREFIX.json (as hla-wgs html), e.g. after an update of the page
fn cmd_html(args: &[String]) -> io::Result<()> {
    let j = args.first().ok_or_else(|| io::Error::other("usage: brca12-wgs html PREFIX.json"))?;
    let rep: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(j).map_err(|e| io::Error::other(format!("cannot read {j}: {e}")))?)
        .map_err(|e| io::Error::other(format!("{j} is not a result file: {e}")))?;
    if rep["schema"] != output::SCHEMA {
        return Err(io::Error::other(format!("{j} is not a brca12-wgs 2 result file (schema {})", rep["schema"])));
    }
    let prefix = j.trim_end_matches(".json");
    std::fs::write(format!("{prefix}.html"), html::render(&rep))?;
    eprintln!("brca12-wgs: {prefix}.html");
    Ok(())
}

/// debug: bases of every read at one position (flags, strand, MAPQ, base, base quality)
fn cmd_pileup(args: &[String]) -> io::Result<()> {
    let input = args.first().cloned().ok_or_else(|| io::Error::other("input BAM/CRAM missing"))?;
    let pos = args.get(1).cloned().ok_or_else(|| io::Error::other("chrom:pos missing"))?;
    let (chrom, p) = pos.rsplit_once(':').ok_or_else(|| io::Error::other("chrom:pos"))?;
    let p: u64 = p.parse::<u64>().map_err(io::Error::other)? - 1;
    let mut counts: std::collections::BTreeMap<String, u32> = Default::default();
    reads::fetch(&input, arg(args, "--reference").as_deref(), &format!("{chrom}:{}-{}", p + 1, p + 1), &mut |r: &reads::Read| {
        let (mut rp, mut qp) = (r.start, 0usize);
        let mut base = None;
        for &(op, n) in &r.cigar {
            let n = n as u64;
            match op {
                reads::Op::Match => { if p >= rp && p < rp + n { let i = qp + (p - rp) as usize; base = Some(((r.seq[i] as char).to_string(), r.qual[i])); break; } rp += n; qp += n as usize; }
                reads::Op::Ins | reads::Op::SoftClip => qp += n as usize,
                reads::Op::Del | reads::Op::Skip => { if p >= rp && p < rp + n { base = Some(("-".into(), 0)); break; } rp += n; }
                _ => {}
            }
        }
        if let Some((b, q)) = base {
            let strand = if r.flags & 0x10 != 0 { "rev" } else { "fwd" };
            println!("{}	{}	{strand}	mapq={}	{b}	bq={q}	start={}", String::from_utf8_lossy(&r.name), r.flags, r.mapq, r.start + 1);
            if r.flags & 0x704 == 0 && r.mapq >= 20 { *counts.entry(format!("{b} {strand}")).or_default() += 1; }
        }
    })?;
    eprintln!("{counts:?}");
    Ok(())
}

fn main() {
    errors::install_panic_hook();
    let args: Vec<String> = std::env::args().skip(1).collect();
    // elements followed in detail: --trace chr17:43064827,BRCA2_ex11 or BRCA12_TRACE
    let trace: Vec<String> = arg(&args, "--trace").or_else(|| std::env::var("BRCA12_TRACE").ok())
        .map(|v| v.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect()).unwrap_or_default();
    runlog::set_trace(trace);
    let res = match args.first().map(|s| s.as_str()) {
        Some("coverage") => cmd_coverage(&args[1..]),
        Some("depth") => cmd_depth(&args[1..]),
        Some("exons") => cmd_exons(&args[1..]),
        Some("readqc") => cmd_readqc(&args[1..]),
        Some("call") => cmd_call(&args[1..]),
        Some("pileup") => cmd_pileup(&args[1..]),
        Some("annotate") => cmd_annotate(&args[1..]),
        Some("exon-cnv") => cmd_exon_cnv(&args[1..]),
        Some("sv") => cmd_sv(&args[1..]),
        Some("build-refpack") => cmd_build_refpack(&args[1..]),
        Some("html") => cmd_html(&args[1..]),
        Some("mcp") => {
            mcp::run();
            Ok(())
        }
        Some("report") => {
            report::run(&args[1..]);
            Ok(())
        }
        Some("diag") => {
            runlog::diag(&args[1..]);
            Ok(())
        }
        // newer release from GitHub into the folder of this program (--check: only look)
        Some("update") => {
            update::run(&TOOL, &args[1..]);
            Ok(())
        }
        Some("--version") | Some("-V") => {
            println!("brca12-wgs {}", env!("CARGO_PKG_VERSION"));
            Ok(())
        }
        Some(a) if !a.starts_with('-') && args.len() >= 2 => cmd_run(&args),
        _ => {
            eprint!("{USAGE}");
            std::process::exit(2);
        }
    };
    if let Err(e) = res {
        let (code, msg) = errors::classify(&e);
        errors::fail(code, &msg);
    }
}
