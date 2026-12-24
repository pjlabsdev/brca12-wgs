//! Result files, built like the hla-wgs output: `PREFIX.tsv` (one line per gene), `PREFIX.exons.tsv`
//! (one line per exon with its certainty), `PREFIX.json` (schema genome.brca12.v2). The HTML page is
//! made from PREFIX.json at the end. Columns that a version does not determine yet are `-` in the
//! TSV files and `null` in the JSON (listed in `analysed`). Research use only.
use crate::annot::Tables;
use crate::caller;
use crate::exon_cnv;
use crate::exons::{self, Settings};
use crate::hgvs;
use crate::readstats;
use crate::sv;
use crate::reads;
use serde_json::{Value, json};
use std::fs::File;
use std::io::{self, Write};

pub const SCHEMA: &str = "genome.brca12.v2";
pub const GENES: [(&str, &str, &str); 2] = [
    ("BRCA1", "NM_007294.4", "ENST00000357654"),
    ("BRCA2", "NM_000059.4", "ENST00000380152"),
];

type Bed = Vec<(String, u64, u64, String)>;

fn dash(v: &Value) -> String {
    match v {
        Value::Null => "-".into(),
        Value::String(s) if s.is_empty() => "-".into(),
        Value::String(s) => s.clone(),
        Value::Array(a) if a.is_empty() => "-".into(),
        Value::Array(a) => a.iter().map(dash).collect::<Vec<_>>().join(","),
        other => other.to_string(),
    }
}

/// gene summary as 1.1: exon depth and >= 20x share weighted by exon length (from the rounded exon values)
fn gene_summary(exons: &[Value], gene: &str) -> (usize, Option<f64>, Option<f64>, Vec<String>) {
    let rows: Vec<&Value> = exons.iter().filter(|e| e["gene"] == gene).collect();
    if rows.is_empty() {
        return (0, None, None, vec![]);
    }
    let total: f64 = rows.iter().map(|e| e["length"].as_f64().unwrap_or(0.0)).sum();
    let mean: f64 = rows.iter().map(|e| e["meanDepth"].as_f64().unwrap_or(0.0) * e["length"].as_f64().unwrap_or(0.0)).sum::<f64>() / total;
    let pct20: f64 = rows.iter().map(|e| e["pct20x"].as_f64().unwrap_or(0.0) * e["length"].as_f64().unwrap_or(0.0)).sum::<f64>() / total;
    let uncertain = rows.iter().filter(|e| e["status"] != "ok").map(|e| e["label"].as_str().unwrap_or("").to_string()).collect();
    (rows.len(), Some(exons::round(mean, 1)), Some(exons::round(pct20, 1)), uncertain)
}

/// One sentence per gene: what was found and how completely the gene was checked (English, German).
/// `result` is pathogenic / candidate / none once the variant analysis exists; until then None.
pub fn statement(gene: &str, result: Option<&str>, depth: Option<f64>, pct20: Option<f64>, uncertain: &[String], findings: &[(String, String)]) -> Value {
    let cov_en = match (depth, pct20) {
        (Some(d), Some(p)) => format!("exons {d:.1}x, {p:.1} % of exon bases >= 20x"),
        _ => "exon coverage not determined".into(),
    };
    let cov_de = match (depth, pct20) {
        (Some(d), Some(p)) => format!("Exons {d:.1}x, {p:.1} % der Exonbasen >= 20x"),
        _ => "Exonabdeckung nicht bestimmt".into(),
    };
    let unc_en = if uncertain.is_empty() { "all exons checked".to_string() } else { format!("uncertain: {}", uncertain.join(", ")) };
    let unc_de = if uncertain.is_empty() { "alle Exons geprüft".to_string() } else { format!("unsicher: {}", uncertain.join(", ")) };
    let list_en = findings.iter().map(|f| f.0.clone()).collect::<Vec<_>>().join("; ");
    let list_de = findings.iter().map(|f| f.1.clone()).collect::<Vec<_>>().join("; ");
    let (en, de) = match result {
        Some("pathogenic") => (format!("{gene}: pathogenic variant found: {list_en} (confirmation in an accredited laboratory needed)"),
                               format!("{gene}: pathogene Variante gefunden: {list_de} (Bestätigung in einem akkreditierten Labor nötig)")),
        Some("candidate") => (format!("{gene}: finding that needs confirmation: {list_en}"), format!("{gene}: Befund, der bestätigt werden muss: {list_de}")),
        Some("not_assessable") => (format!("{gene}: not assessable, the coverage of the exons is too low"),
                                   format!("{gene}: nicht beurteilbar, die Abdeckung der Exons ist zu gering")),
        Some(_) => (format!("{gene}: no pathogenic variant found"), format!("{gene}: keine pathogene Variante gefunden")),
        None => (format!("{gene}: variants not analysed yet (coverage only)"), format!("{gene}: Varianten noch nicht ausgewertet (nur Abdeckung)")),
    };
    json!({"en": format!("{en}; {cov_en}; {unc_en}"), "de": format!("{de}; {cov_de}; {unc_de}")})
}

/// What "no pathogenic variant found" leaves open in a gene: (code, English, German). Without the exon
/// copy number a deleted or duplicated exon would go unseen; the same holds for a small variant in an
/// exon with too few reads, or where the reads do not settle the sequence.
fn open_points(cnv_on: bool, uncertain_exons: bool, undecided_coding: bool) -> Vec<(&'static str, &'static str, &'static str)> {
    let mut v = vec![];
    if !*caller::LOW_GQ {
        return v;
    }
    if !cnv_on {
        v.push(("exon_copy_number", "exon deletions and duplications (exon copy number not determined)", "Exon-Deletionen und -Duplikationen (Exon-Kopienzahl nicht bestimmt)"));
    }
    if uncertain_exons {
        v.push(("uncertain_exons", "variants in the uncertain exons", "Varianten in den unsicheren Exons"));
    }
    if undecided_coding {
        v.push(("undecided_coding", "variants at coding places the reads do not decide", "Varianten an kodierenden Stellen, die die Reads nicht entscheiden"));
    }
    v
}

/// below these (coding depth, share of exon bases >= 20x) a gene without finding is not assessable
pub const MIN_ASSESSABLE_DEPTH: f64 = 15.0;
pub const MIN_ASSESSABLE_PCT20: f64 = 80.0;

/// loss-of-function consequences (ENIGMA PVS1 territory)
const LOF: [&str; 5] = ["frameshift_variant", "stop_gained", "splice_donor_variant", "splice_acceptor_variant", "start_lost"];

/// one called allele with its annotation (a multi-allelic record gives two rows)
pub struct VariantRow {
    pub gene: String,
    pub in_gene: bool,
    pub chrom: String,
    pub pos: u64,
    pub r#ref: String,
    pub alt: String,
    pub genotype: String,
    pub zygosity: &'static str,
    pub filter: String,
    pub qual: f64,
    pub gq: u32,
    pub depth: u32,
    pub ref_reads: u32,
    pub alt_reads: u32,
    pub ann: hgvs::Annotation,
    pub clinvar: Option<crate::annot::ClinVar>,
    pub gnomad_present: bool,
    pub gnomad: Option<crate::annot::Gnomad>,
    pub class: &'static str,
}

impl VariantRow {
    pub fn lof(&self) -> bool {
        self.ann.consequence.split(',').any(|c| LOF.contains(&c))
    }
}

/// the tool's hint per variant (no ACMG classification): pathogenic = ClinVar pathogenic or likely
/// pathogenic (not conflicting); candidate = loss of function, not benign in ClinVar, gnomAD FAF95
/// below 0.1 %; benign = ClinVar benign/likely benign or FAF95 >= 0.1 % (ENIGMA BA1); otherwise other
fn classify(cv: Option<&crate::annot::ClinVar>, faf: Option<f64>, lof: bool) -> &'static str {
    if cv.is_some_and(|c| c.plp()) {
        "pathogenic"
    } else if cv.is_some_and(|c| c.benign()) || faf.is_some_and(|f| f >= 0.001) {
        "benign"
    } else if lof {
        "candidate"
    } else {
        "other"
    }
}

/// small variants of the gene regions (+/- padding) with HGVS, consequence, ClinVar and gnomAD
pub fn variants(input: &str, reference: &str, regions: &Bed, padding: u64, tables: &Tables) -> io::Result<(Vec<VariantRow>, Vec<caller::Repeat>)> {
    let txs = hgvs::Tx::load(reference)?;
    let mut regs: Vec<(String, u64, u64)> = regions.iter().map(|(c, s, e, _)| (c.clone(), s.saturating_sub(padding), e + padding)).collect();
    regs.sort();
    let (mut rows, mut repeats) = (vec![], vec![]);
    for (c, s, e) in &regs {
        let (calls, found) = caller::call_region(input, reference, c, *s, *e, &caller::DEFAULT)?;
        repeats.extend(found);
        for call in calls {
            let pos = call.allele.pos + 1;
            let mut alts = vec![(call.allele.alt.clone(), 1u8)];
            if let Some(a2) = &call.alt2 {
                alts.push((a2.clone(), 2u8));
            }
            for (alt, idx) in alts {
                let ann = hgvs::annotate(&txs, &call.chrom, pos, &call.allele.r#ref, &alt).unwrap_or_default();
                let cv = tables.clinvar(&call.chrom, pos, &call.allele.r#ref, &alt).cloned();
                let (present, gn) = tables.gnomad(&call.chrom, pos, &call.allele.r#ref, &alt);
                let gn = gn.cloned();
                let in_gene = regions.iter().any(|(rc, rs, re, _)| rc == &call.chrom && pos > *rs && pos <= *re);
                let lof = ann.consequence.split(',').any(|c| LOF.contains(&c));
                let class = classify(cv.as_ref(), gn.as_ref().and_then(|g| g.faf95), lof);
                let zyg = if call.gt.0 == call.gt.1 { "homozygous" } else if call.alt2.is_some() { "heterozygous (two different alleles)" } else { "heterozygous" };
                rows.push(VariantRow {
                    gene: if ann.gene.is_empty() { "-".into() } else { ann.gene.clone() },
                    in_gene,
                    chrom: call.chrom.clone(),
                    pos,
                    r#ref: String::from_utf8_lossy(&call.allele.r#ref).into_owned(),
                    alt: String::from_utf8_lossy(&alt).into_owned(),
                    genotype: format!("{}/{}", call.gt.0, call.gt.1),
                    zygosity: zyg,
                    filter: call.filter.clone(),
                    qual: (call.qual * 100.0).round() / 100.0,
                    gq: call.gq,
                    depth: call.dp,
                    ref_reads: call.ad.0,
                    alt_reads: call.ad.1,
                    ann,
                    clinvar: cv,
                    gnomad_present: present,
                    gnomad: gn,
                    class,
                });
                let _ = idx;
            }
        }
    }
    rows.sort_by(|a, b| (a.chrom.as_str(), a.pos, a.alt.as_str()).cmp(&(b.chrom.as_str(), b.pos, b.alt.as_str())));
    Ok((rows, repeats))
}

const VARIANT_COLUMNS: &str = "gene\tchrom\tpos\tref\talt\tgenotype\tzygosity\tfilter\tqual\tgq\tdepth\tref_reads\talt_reads\tallele_fraction\thgvs_c\thgvs_p\tconsequence\texon\tintron\tclinvar_id\tclinvar_significance\tclinvar_review\tclinvar_stars\tgnomad_present\tgnomad_faf95\tgnomad_population\tgnomad_dataset\tclass\tin_gene_region";

fn af(v: &VariantRow) -> Option<f64> {
    let t = v.ref_reads + v.alt_reads;
    if t == 0 { None } else { Some(exons::round(v.alt_reads as f64 / t as f64, 3)) }
}

fn write_variants(path: &str, rows: &[VariantRow]) -> io::Result<()> {
    let mut f = File::create(path)?;
    writeln!(f, "{VARIANT_COLUMNS}")?;
    let d = |o: &Option<String>| o.clone().unwrap_or("-".into());
    for v in rows {
        let cv = v.clinvar.as_ref();
        let gn = v.gnomad.as_ref();
        writeln!(
            f,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            v.gene, v.chrom, v.pos, v.r#ref, v.alt, v.genotype, v.zygosity, v.filter, v.qual, v.gq, v.depth, v.ref_reads, v.alt_reads,
            af(v).map(|x| x.to_string()).unwrap_or("-".into()),
            d(&v.ann.hgvs_c), d(&v.ann.hgvs_p), if v.ann.consequence.is_empty() { "-".into() } else { v.ann.consequence.clone() },
            d(&v.ann.exon), d(&v.ann.intron),
            cv.map(|c| c.id.clone()).unwrap_or("-".into()), cv.map(|c| c.significance.clone()).unwrap_or("-".into()),
            cv.map(|c| c.review.clone()).unwrap_or("-".into()), cv.map(|c| c.stars().to_string()).unwrap_or("-".into()),
            if v.gnomad_present { "yes" } else { "no" },
            gn.and_then(|g| g.faf95).map(|x| x.to_string()).unwrap_or("-".into()),
            gn.map(|g| g.population.clone()).unwrap_or("-".into()), gn.map(|g| g.dataset.clone()).unwrap_or("-".into()),
            v.class, if v.in_gene { "yes" } else { "no" }
        )?;
    }
    Ok(())
}

fn variant_json(v: &VariantRow) -> Value {
    json!({
        "gene": v.gene, "chrom": v.chrom, "pos": v.pos, "ref": v.r#ref, "alt": v.alt, "genotype": v.genotype,
        "zygosity": v.zygosity, "filter": v.filter, "qual": v.qual, "gq": v.gq, "depth": v.depth,
        "ref_reads": v.ref_reads, "alt_reads": v.alt_reads, "allele_fraction": af(v),
        "hgvs_c": v.ann.hgvs_c, "hgvs_p": v.ann.hgvs_p, "consequence": v.ann.consequence.split(',').filter(|c| !c.is_empty()).collect::<Vec<_>>(),
        "exon": v.ann.exon, "intron": v.ann.intron,
        "clinvar": v.clinvar.as_ref().map(|c| json!({"id": c.id, "significance": c.significance, "review": c.review, "stars": c.stars()})),
        "gnomad": {"present": v.gnomad_present, "faf95": v.gnomad.as_ref().and_then(|g| g.faf95),
                   "population": v.gnomad.as_ref().map(|g| g.population.clone()), "dataset": v.gnomad.as_ref().map(|g| g.dataset.clone()),
                   "non_cancer": v.gnomad.as_ref().map(|g| g.non_cancer)},
        "class": v.class, "in_gene_region": v.in_gene,
    })
}

/// English and German name of a known allele (1.1 labels are German)
fn known_label(de: &str) -> (String, String) {
    let en = match de {
        l if l.starts_with("zusätzliche 126-bp-Kopie") => "extra 126 bp copy upstream of BRCA1 exon 1 (common allele)",
        l if l.starts_with("bekannte intronische Alu-Insertion") => "known intronic Alu insertion in BRCA2 (common allele)",
        l if l.starts_with("bekannte intronische 980-bp-Deletion") => "known intronic 980 bp deletion in BRCA1 (rare allele)",
        l if l.starts_with("BRCA2 c.156_157insAlu") => "BRCA2 c.156_157insAlu (founder allele, exon 3)",
        l if l.starts_with("BRCA1 Duplikation Exon 13") => "BRCA1 duplication of exon 13 (legacy numbering; founder allele)",
        l if l.starts_with("BRCA1 Deletion Exon 13") => "BRCA1 deletion of exon 13 (legacy numbering; 3,835 bp, founder allele)",
        l => l,
    };
    (en.to_string(), de.to_string())
}

/// one structural-variant or insertion signature, in the v2 form
pub struct SvRow {
    pub gene: String,
    pub kind_en: String,
    pub kind_de: String,
    pub chrom: String,
    pub start: i64,
    pub end: i64,
    pub length: Option<i64>,
    pub exons: Vec<String>,
    pub evidence: String,
    pub zygosity: String,
    pub class: &'static str, // pathogenic / candidate / known_common / signal
    pub raw: Value,
}

fn sv_rows(raw: &[Value], exons_bed: &Bed) -> Vec<SvRow> {
    let has = |v: &Value, s: &str| v["signature"].as_array().is_some_and(|a| a.iter().any(|x| x == s));
    raw.iter()
        .map(|v| {
            let gene = v["gene"].as_str().unwrap_or("").to_string();
            let chrom = v["chrom"].as_str().unwrap_or("").to_string();
            let (start, end) = (v["pos"].as_i64().unwrap_or(0), v["end"].as_i64().unwrap_or(0));
            let exons: Vec<String> = exons_bed
                .iter()
                .filter(|(c, s, e, n)| c == &chrom && (*s as i64) < end && (*e as i64) >= start && n.starts_with(&gene))
                .map(|(_, _, _, n)| exons::exon_label(n).2)
                .collect();
            let known = has(v, "known allele");
            let (kind_en, kind_de) = if known {
                let (en, de) = known_label(v["label"].as_str().unwrap_or(""));
                (format!("known allele: {en}"), format!("bekanntes Allel: {de}"))
            } else if has(v, "read-pair deletion") {
                ("deletion (read pairs, split reads)".into(), "Deletion (Lesepaare, geteilte Lesungen)".into())
            } else if has(v, "inversion") {
                ("inversion (read pairs, split reads)".into(), "Inversion (Lesepaare, geteilte Lesungen)".into())
            } else if has(v, "tandem duplication") {
                ("tandem duplication (outward read pairs)".into(), "Tandemduplikation (nach außen gerichtete Lesepaare)".into())
            } else if has(v, "tandem copy") {
                ("extra tandem repeat copy (clipped reads)".into(), "zusätzliche Tandemkopie (abgeschnittene Leseenden)".into())
            } else if has(v, "Alu") {
                ("Alu insertion signature (clipped reads)".into(), "Alu-Insertionssignatur (abgeschnittene Leseenden)".into())
            } else {
                ("insertion signature (clipped reads)".into(), "Insertionssignatur (abgeschnittene Leseenden)".into())
            };
            let length = ["deletedLength", "duplicatedLength", "invertedLength", "insertedLength"]
                .iter()
                .filter_map(|k| v[*k].as_i64())
                .find(|&x| x > 0);
            let mut evidence: Vec<String> = v["evidence"].as_array().map(|a| a.iter().filter_map(|x| x.as_str().map(String::from)).collect()).unwrap_or_default();
            for (k, what) in [("discordantPairs", "discordant pairs"), ("outwardPairs", "outward pairs"), ("splitReads", "split reads"),
                              ("clippedReadsLeftJunction", "clipped reads left"), ("clippedReadsRightJunction", "clipped reads right")] {
                if let Some(n) = v[k].as_i64().filter(|&n| n > 0) {
                    evidence.push(format!("{n} {what}"));
                }
            }
            if let Some(rr) = v["realignedReads"].as_str() {
                evidence.push(format!("realigned reads: {rr}"));
            }
            let common = known && v["clinicalSignificance"] != "pathogenic";
            let class = if v["clinicalSignificance"] == "pathogenic" {
                "pathogenic"
            } else if common {
                "known_common"
            } else if !exons.is_empty() {
                "candidate"
            } else {
                "signal"
            };
            SvRow {
                gene, kind_en, kind_de, chrom, start, end, length, exons,
                evidence: evidence.join("; "),
                zygosity: v["zygosity"].as_str().unwrap_or("unknown").to_string(),
                class, raw: v.clone(),
            }
        })
        .collect()
}

fn write_sv(path: &str, rows: &[SvRow]) -> io::Result<()> {
    let mut f = File::create(path)?;
    writeln!(f, "gene\ttype\tchrom\tstart\tend\tlength\taffected_exons\tzygosity\tevidence\tclass\ttype_de")?;
    for r in rows {
        writeln!(f, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", r.gene, r.kind_en, r.chrom, r.start, r.end,
                 r.length.map(|x| x.to_string()).unwrap_or("-".into()),
                 if r.exons.is_empty() { "-".into() } else { r.exons.join(", ") }, r.zygosity,
                 if r.evidence.is_empty() { "-".into() } else { r.evidence.clone() }, r.class, r.kind_de)?;
    }
    Ok(())
}

fn sv_json(r: &SvRow) -> Value {
    json!({"gene": r.gene, "type": {"en": r.kind_en, "de": r.kind_de}, "chrom": r.chrom, "start": r.start, "end": r.end,
           "length": r.length, "affected_exons": r.exons, "zygosity": r.zygosity, "evidence": r.evidence, "class": r.class,
           "details": r.raw})
}

pub struct Run<'a> {
    pub input: &'a str,
    pub reference: Option<&'a str>,
    pub prefix: &'a str,
    pub exons: &'a Bed,
    pub regions: &'a Bed,
    pub calling_padding: u64,
    pub settings: &'a Settings,
}

/// an automatic decision: into the run log and into PREFIX.json (shown on the Details tab)
fn decide(list: &mut Vec<Value>, step: &str, subject: &str, what: &str, reason: &str, values: Value) {
    crate::runlog::decision(step, subject, what, reason, values.clone());
    list.push(json!({"step": step, "subject": subject, "decision": what, "reason": reason, "values": values}));
}

pub fn run(r: &Run) -> io::Result<Value> {
    use crate::runlog;
    let mut decisions: Vec<Value> = vec![];
    let contigs = reads::contigs(r.input, r.reference)?;
    let len = |c: &str| contigs.iter().find(|(n, _)| n == c).map(|&(_, l)| l);
    let step = runlog::begin("coverage");
    let table = exons::table(r.input, r.reference, r.exons, r.regions, &len, r.settings)?;
    for e in table["exonCoverage"].as_array().into_iter().flatten().filter(|e| e["status"] != "ok") {
        decide(&mut decisions, "coverage", &format!("{} {}", e["gene"].as_str().unwrap_or(""), e["label"].as_str().unwrap_or("")), "uncertain",
               &e["reasonsEN"].as_array().map(|a| a.iter().filter_map(|x| x.as_str()).collect::<Vec<_>>().join("; ")).unwrap_or_default(),
               json!({"mean_depth": e["meanDepth"], "pct20x": e["pct20x"], "low_mapq_fraction": e["lowMapqFraction"]}));
    }
    step.end(json!({"exons": table["exonCoverage"].as_array().map(|a| a.len()), "low_coverage_intervals": table["lowCoverageIntervals"].as_array().map(|a| a.len())}));
    let step = runlog::begin("read_qc");
    let mut calling: Vec<(String, u64, u64)> =
        r.regions.iter().map(|(c, s, e, _)| (c.clone(), s.saturating_sub(r.calling_padding), e + r.calling_padding)).collect();
    calling.sort();
    let qc = readstats::region_stats(r.input, r.reference, &calling)?;
    if qc["readsInRegions"].as_u64().unwrap_or(0) == 0 {
        return Err(crate::errors::err(
            "BW-E018",
            "no reads in the BRCA1/BRCA2 regions: truncated or empty file, a reference other than GRCh38, or other chromosome names",
        ));
    }
    step.end(json!({"reads_in_regions": qc["readsInRegions"], "duplicate_pct": qc["duplicatePct"], "mapq0_pct": qc["mapq0Pct"]}));
    let exon_rows: Vec<Value> = table["exonCoverage"].as_array().cloned().unwrap_or_default();
    let low: Vec<Value> = table["lowCoverageIntervals"].as_array().cloned().unwrap_or_default();
    let sample = std::path::Path::new(r.prefix).file_name().and_then(|n| n.to_str()).unwrap_or("sample").to_string();
    // small variants with annotation (needs the reference FASTA)
    let reference = r.reference.unwrap_or(crate::refseq::BUILTIN);
    let tables = Tables::load();
    let step = runlog::begin("small_variants");
    let (vrows, repeats) = variants(r.input, reference, r.regions, r.calling_padding, &tables)?;
    write_variants(&format!("{}.variants.tsv", r.prefix), &vrows)?;
    if *caller::LOW_GQ {
        caller::write_repeats(&format!("{}.repeats.tsv", r.prefix), &repeats)?;
    }
    for v in vrows.iter().filter(|v| v.in_gene && (v.class == "pathogenic" || v.class == "candidate")) {
        decide(&mut decisions, "annotation", &format!("{}:{} {}>{}", v.chrom, v.pos, v.r#ref, v.alt), &v.class.to_string(),
               &format!("ClinVar {}; consequence {}; filter {}", v.clinvar.as_ref().map(|c| c.significance.as_str()).unwrap_or("not listed"), v.ann.consequence, v.filter),
               json!({"genotype": v.genotype, "depth": v.depth, "alt_reads": v.alt_reads, "gq": v.gq}));
    }
    step.end(json!({"alleles": vrows.len(), "pass": vrows.iter().filter(|v| v.filter == "PASS").count(),
                    "pathogenic": vrows.iter().filter(|v| v.class == "pathogenic").count(), "candidate": vrows.iter().filter(|v| v.class == "candidate").count()}));
    let step = runlog::begin("exon_copy_number");
    // exon copy number (needs the panel's control windows, i.e. a whole-genome BAM/CRAM); allele
    // balance from the own heterozygous SNV calls, as 1.1 did with HaplotypeCaller
    let cnv_panel = exon_cnv::panel();
    let cnv_depths = exon_cnv::depths(r.input, r.reference, &cnv_panel)?;
    let snvs: Vec<(String, u64, u32, u32)> = vrows
        .iter()
        .filter(|v| v.filter == "PASS" && v.genotype == "0/1" && v.r#ref.len() == 1 && v.alt.len() == 1)
        .map(|v| (v.chrom.clone(), v.pos, v.ref_reads, v.alt_reads))
        .collect();
    let cnv = exon_cnv::call(&cnv_panel, &cnv_depths, Some(&exon_cnv::allele_counts(&cnv_panel, &snvs)));
    // GC gate: a coverage profile that does not fit the panel makes the exon copy number not assessable
    let cnv = exon_cnv::gate(cnv, &exon_cnv::gc(reference, &cnv_panel)?);
    let cnv_on = cnv["enabled"] == true;
    if !cnv_on {
        decide(&mut decisions, "exon_copy_number", "sample", "not determined", cnv["reason"].as_str().unwrap_or(""),
               json!({"gc_slope_per_10pct": cnv["gc_slope_per_10pct"], "gc_slope_limit": cnv["gc_slope_limit"],
                      "withheld_calls": cnv["withheld_calls"].as_array().map(|a| a.len()).unwrap_or(0)}));
    }
    for c in cnv["calls"].as_array().into_iter().flatten() {
        decide(&mut decisions, "exon_copy_number", &format!("{} {}", c["gene"].as_str().unwrap_or(""),
               c["affected_exons"].as_array().map(|a| a.iter().filter_map(|x| x.as_str()).collect::<Vec<_>>().join(", ")).unwrap_or_default()),
               &format!("{} (copy number {})", c["type"].as_str().unwrap_or(""), c["copy_number"]), "quality >= minimum quality of the panel",
               json!({"quality": c["quality"], "mean_log2_deviation": c["mean_log2_deviation"]}));
    }
    step.end(json!({"enabled": cnv_on, "calls": cnv["calls"].as_array().map(|a| a.len()), "hints": cnv["hints"].as_array().map(|a| a.len()),
                    "gc_slope_per_10pct": cnv["gc_slope_per_10pct"]}));
    // structural variants and insertion signatures (1.1 insertion_signals with read-pair SVs)
    let step = runlog::begin("structural_variants");
    let svs = sv_rows(&sv::signals(r.input, reference, r.regions)?, r.exons);
    write_sv(&format!("{}.sv.tsv", r.prefix), &svs)?;
    for x in svs.iter().filter(|x| x.class != "signal") {
        decide(&mut decisions, "structural_variants", &format!("{} {}:{}-{}", x.gene, x.chrom, x.start, x.end), &x.class.to_string(), &x.kind_en, json!({}));
    }
    step.end(json!({"rows": svs.len(), "pathogenic": svs.iter().filter(|x| x.class == "pathogenic").count(),
                    "candidate": svs.iter().filter(|x| x.class == "candidate").count()}));
    let step = runlog::begin("write_results");
    let cnv_exon = |gene: &Value, exon: &Value| -> Option<&Value> {
        let name = format!("{}_ex{:02}", gene.as_str().unwrap_or(""), exon.as_u64().unwrap_or(0));
        cnv["exons"].as_array().and_then(|a| a.iter().find(|e| e["exon"] == name.as_str()))
    };

    // PREFIX.exons.tsv
    let mut fe = File::create(format!("{}.exons.tsv", r.prefix))?;
    writeln!(fe, "gene\texon\tlabel\tchrom\tstart\tend\tlength\tmean_depth\tpct10x\tpct20x\tpct30x\tlow_mapq_fraction\tdosage_ratio\tcnv_log2_deviation\tcnv_copy_number\tcnv_p_two_copies\tstatus\treasons")?;
    let mut exons_json = vec![];
    for e in &exon_rows {
        let status = if e["status"] == "ok" { "ok" } else { "uncertain" };
        let ce = cnv_exon(&e["gene"], &e["exon"]).cloned().unwrap_or(Value::Null);
        let reasons: Vec<String> = e["reasonsEN"].as_array().map(|a| a.iter().filter_map(|x| x.as_str().map(String::from)).collect()).unwrap_or_default();
        writeln!(
            fe,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            dash(&e["gene"]), dash(&e["exon"]), dash(&e["label"]), dash(&e["chrom"]), dash(&e["start"]), dash(&e["end"]),
            dash(&e["length"]), dash(&e["meanDepth"]), dash(&e["pct10x"]), dash(&e["pct20x"]), dash(&e["pct30x"]),
            dash(&e["lowMapqFraction"]), dash(&e["dosageRatio"]),
            dash(&ce["log2_deviation"]), dash(&ce["copy_number"]), dash(&ce["p_two_copies"]),
            status, if reasons.is_empty() { "-".into() } else { reasons.join("; ") }
        )?;
        exons_json.push(json!({
            "gene": e["gene"], "exon": e["exon"], "label": e["label"], "chrom": e["chrom"], "start": e["start"], "end": e["end"],
            "length": e["length"], "mean_depth": e["meanDepth"], "pct10x": e["pct10x"], "pct20x": e["pct20x"], "pct30x": e["pct30x"],
            "low_mapq_fraction": e["lowMapqFraction"], "dosage_ratio": e["dosageRatio"], "status": status,
            "reasons": {"en": e["reasonsEN"], "de": e["reasons"]},
            "copy_number": if ce.is_null() { Value::Null } else {
                json!({"log2_deviation": ce["log2_deviation"], "z": ce["z"], "copy_number": ce["copy_number"],
                       "p_two_copies": ce["p_two_copies"], "het_sites": ce["het_sites"]}) },
        }));
    }

    // PREFIX.tsv: one line per gene
    let mut fg = File::create(format!("{}.tsv", r.prefix))?;
    writeln!(fg, "gene\ttranscript\tresult\tsmall_variants\tclinvar_plp\tloss_of_function\texon_copy_number\tcnv_candidates\tstructural_variants\tcoding_depth\tpct20x\tuncertain_exons\tlow_coverage_bp\tstatement")?;
    let mut genes_json = vec![];
    for (gene, nm, enst) in GENES {
        let (n, depth, pct20, uncertain) = gene_summary(&exon_rows, gene);
        let low_g: Vec<&Value> = low.iter().filter(|i| i["gene"] == gene).collect();
        let low_bp: u64 = low_g.iter().map(|i| i["length"].as_u64().unwrap_or(0)).sum();
        // variant result of the gene: PASS calls inside the gene region
        let mine: Vec<&VariantRow> = vrows.iter().filter(|v| v.gene == gene && v.in_gene).collect();
        let pass: Vec<&&VariantRow> = mine.iter().filter(|v| v.filter == "PASS").collect();
        let plp: Vec<&&VariantRow> = pass.iter().filter(|v| v.class == "pathogenic").copied().collect();
        let lof: Vec<&&VariantRow> = pass.iter().filter(|v| v.lof() && v.class != "benign").copied().collect();
        let cand: Vec<&&VariantRow> = mine.iter().filter(|v| v.class == "candidate" || (v.class == "pathogenic" && v.filter != "PASS")).collect();
        // without a finding, "none" needs enough coverage of the exons; otherwise not assessable
        let enough = depth.is_some_and(|d| d >= MIN_ASSESSABLE_DEPTH) && pct20.is_some_and(|p| p >= MIN_ASSESSABLE_PCT20);
        let gene_cnv: Vec<&Value> = cnv["calls"].as_array().map(|a| a.iter().filter(|c| c["gene"] == gene).collect()).unwrap_or_default();
        let cnv_text = |c: &Value, de: bool| -> String {
            let exons: Vec<&str> = c["affected_exons"].as_array().map(|a| a.iter().filter_map(|x| x.as_str()).collect()).unwrap_or_default();
            let del = c["type"] == "deletion";
            if de {
                format!("Exon-{}: {} (Kopienzahl {}, Qualität {}; Bestätigung z. B. mit MLPA nötig)",
                        if del { "Deletion" } else { "Duplikation" }, exons.join(", "), c["copy_number"], c["quality"])
            } else {
                format!("exon {}: {} (copy number {}, quality {}; confirmation e.g. by MLPA needed)",
                        if del { "deletion" } else { "duplication" }, exons.join(", "), c["copy_number"], c["quality"])
            }
        };
        let gene_sv: Vec<&SvRow> = svs.iter().filter(|x| x.gene == gene).collect();
        let sv_plp: Vec<&&SvRow> = gene_sv.iter().filter(|x| x.class == "pathogenic").collect();
        let sv_cand: Vec<&&SvRow> = gene_sv.iter().filter(|x| x.class == "candidate").collect();
        let result = if !plp.is_empty() || !sv_plp.is_empty() {
            "pathogenic"
        } else if !cand.is_empty() || !gene_cnv.is_empty() || !sv_cand.is_empty() {
            "candidate"
        } else if enough {
            "none"
        } else {
            "not_assessable"
        };
        let why = match result {
            "pathogenic" => format!("{} pathogenic small variant(s) with PASS, {} pathogenic structural variant(s)", plp.len(), sv_plp.len()),
            "candidate" => format!("{} candidate variant(s), {} exon copy-number call(s), {} candidate structural variant(s)", cand.len(), gene_cnv.len(), sv_cand.len()),
            "none" => format!("no finding, exons covered enough (depth >= {MIN_ASSESSABLE_DEPTH}x and >= {MIN_ASSESSABLE_PCT20} % of bases >= 20x)"),
            _ => format!("no finding, but exons covered too little (needs depth >= {MIN_ASSESSABLE_DEPTH}x and >= {MIN_ASSESSABLE_PCT20} % of bases >= 20x)"),
        };
        decide(&mut decisions, "result", gene, result, &why, json!({"coding_depth": depth, "pct20x": pct20, "uncertain_exons": uncertain.len()}));
        let shown: Vec<&&VariantRow> = if result == "pathogenic" { plp.clone() } else { cand.clone() };
        let findings: Vec<(String, String)> = shown.iter().map(|v| {
            let name = format!("{}{}", v.ann.hgvs_c.clone().unwrap_or(format!("{}:{}{}>{}", v.chrom, v.pos, v.r#ref, v.alt)),
                               v.ann.hgvs_p.as_ref().map(|p| format!(" p.({})", p.split_once(":p.").map(|x| x.1).unwrap_or(p))).unwrap_or_default());
            let (zen, zde) = match v.zygosity { "homozygous" => ("homozygous", "homozygot"), _ => ("heterozygous", "heterozygot") };
            let fl = if v.filter == "PASS" { String::new() } else { format!(", filter {}", v.filter) };
            (format!("{name}, {zen}{fl}"), format!("{name}, {zde}{fl}"))
        }).collect();
        let mut findings = findings;
        for x in sv_plp.iter().chain(sv_cand.iter()) {
            let ex = if x.exons.is_empty() { String::new() } else { format!(", {}", x.exons.join(", ")) };
            findings.push((format!("{} at {}:{}-{}{ex} (confirmation by an orthogonal method needed)", x.kind_en, x.chrom, x.start, x.end),
                           format!("{} bei {}:{}-{}{ex} (Bestätigung mit orthogonaler Methode nötig)", x.kind_de, x.chrom, x.start, x.end)));
        }
        for c in &gene_cnv {
            findings.push((cnv_text(c, false), cnv_text(c, true)));
        }
        let ecn = if !cnv_on {
            "-".to_string()
        } else if gene_cnv.is_empty() {
            "none".to_string()
        } else {
            gene_cnv.iter().map(|c| cnv_text(c, false)).collect::<Vec<_>>().join("; ")
        };
        let mut st = statement(gene, Some(result), depth, pct20, &uncertain, &findings);
        // a place in a coding exon (with the splice sites, 2 bases) that the reads do not settle
        let coding = hgvs::coding(gene);
        let touches = |s: u64, e: u64| coding.iter().any(|&(a, b)| s <= b + 2 && e + 2 >= a);
        let undecided_coding = mine.iter().any(|v| v.filter != "PASS" && v.class != "benign" && touches(v.pos, v.pos + v.r#ref.len() as u64 - 1))
            || repeats.iter().any(|x| !x.certain() && regions_gene(r.regions, x).as_deref() == Some(gene) && touches(x.start + 1, x.end));
        let open = if result == "none" { open_points(cnv_on, !uncertain.is_empty(), undecided_coding) } else { vec![] };
        if !open.is_empty() {
            let list = |de: bool| open.iter().map(|o| if de { o.2 } else { o.1 }).collect::<Vec<_>>().join("; ");
            // "checked" would say too much here
            st = json!({"en": format!("{}; not ruled out: {}", st["en"].as_str().unwrap_or("").replace("all exons checked", "all exons covered enough"), list(false)),
                        "de": format!("{}; nicht ausgeschlossen: {}", st["de"].as_str().unwrap_or("").replace("alle Exons geprüft", "alle Exons ausreichend abgedeckt"), list(true))});
        }
        writeln!(
            fg,
            "{gene}\t{nm}\t{result}\t{}\t{}\t{}\t{ecn}\t-\t{}\t{}\t{}\t{}\t{low_bp}\t{}",
            pass.len(), plp.len(), lof.len(),
            {
                let shown: Vec<String> = gene_sv.iter().filter(|x| x.class != "signal").map(|x| x.kind_en.clone()).collect();
                if shown.is_empty() { "none".to_string() } else { shown.join("; ") }
            },
            depth.map(|d| format!("{d:.1}")).unwrap_or("-".into()),
            pct20.map(|d| format!("{d:.1}")).unwrap_or("-".into()),
            if uncertain.is_empty() { "-".into() } else { uncertain.join(",") },
            st["en"].as_str().unwrap_or("-"),
        )?;
        let mut gene_json = json!({
            "gene": gene, "transcript": {"refseq": nm, "ensembl": enst}, "result": result, "statement": st,
            "small_variants": pass.len(), "clinvar_plp": plp.len(), "loss_of_function": lof.len(),
            "exon_copy_number": if cnv_on { json!(gene_cnv) } else { Value::Null }, "cnv_candidates": null, "structural_variants": gene_sv.iter().map(|x| sv_json(x)).collect::<Vec<_>>(),
            "coverage": {"exon_count": n, "coding_mean_depth": depth, "pct20x": pct20, "uncertain_exons": uncertain,
                         "low_coverage_bp": low_bp,
                         "low_coverage_intervals": low_g.iter().map(|i| json!({"chrom": i["chrom"], "start": i["start"], "end": i["end"], "length": i["length"], "min_depth": i["minDepth"]})).collect::<Vec<_>>()},
        });
        if *caller::LOW_GQ {
            gene_json["not_ruled_out"] = json!(open.iter().map(|o| json!({"code": o.0, "en": o.1, "de": o.2})).collect::<Vec<_>>());
        }
        genes_json.push(gene_json);
    }

    let st = r.settings;
    let mut rep = json!({
        "tool": "brca12-wgs", "version": env!("CARGO_PKG_VERSION"), "schema": SCHEMA,
        "sample": sample,
        "input": input_info(r),
        "analysis_time": std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0),
        "research_use_only": true,
        "analysed": if cnv_on { json!(["coverage", "read_qc", "small_variants", "annotation", "exon_copy_number", "structural_variants", "insertion_signals"]) }
                    else { json!(["coverage", "read_qc", "small_variants", "annotation", "structural_variants", "insertion_signals"]) },
        "not_yet_analysed": if cnv_on { json!(["cnv"]) } else { json!(["exon_copy_number", "cnv"]) },
        "exon_copy_number": cnv,
        "annotation_sources": {"transcripts": "MANE Select v1 (BRCA1 NM_007294.4 / ENST00000357654, BRCA2 NM_000059.4 / ENST00000380152)",
                               "clinvar": tables.clinvar_version, "gnomad": tables.gnomad_version},
        "thresholds": {"min_mapq": 20, "min_exon_depth": st.min_exon_depth, "min_exon_pct20x": st.min_exon_pct20,
                       "max_low_mapq_fraction": st.max_low_mapq, "low_coverage_depth": st.low_depth,
                       "calling_padding": r.calling_padding, "chromosome_window": st.window},
        "read_qc": {
            "reads_in_regions": qc["readsInRegions"], "mapped_pct": qc["mappedPct"], "properly_paired_pct": qc["properlyPairedPct"],
            "duplicate_pct": qc["duplicatePct"], "mapq0_pct": qc["mapq0Pct"], "median_insert_size": qc["medianInsertSize"],
            "mean_insert_size": qc["meanInsertSize"], "error_rate": qc["errorRate"], "average_read_length": qc["averageReadLength"],
            "average_base_quality": qc["averageBaseQuality"],
        },
        "chromosome_median": table["chromMedian"],
        "genes": genes_json,
        "variants": vrows.iter().map(variant_json).collect::<Vec<_>>(),
        "exons": exons_json,
        "decisions": decisions,
    });
    if *caller::LOW_GQ {
        rep["repeats"] = repeats_json(&repeats, r.regions);
    }
    // per cancer type: what the gene results mean (sources in assets/cancer_associations.json)
    let status: Vec<(&str, &str, bool)> = rep["genes"]
        .as_array()
        .map(|a| a.iter().map(|g| (if g["gene"] == "BRCA1" { "BRCA1" } else { "BRCA2" }, g["result"].as_str().map(|x| match x {
            "pathogenic" => "pathogenic", "candidate" => "candidate", "not_assessable" => "not_assessable", _ => "none" }).unwrap_or("none"),
            g["not_ruled_out"].as_array().is_some_and(|o| !o.is_empty()))).collect())
        .unwrap_or_default();
    rep["cancer_risks"] = crate::cancer::risks(&status);
    let mut fj = File::create(format!("{}.json", r.prefix))?;
    writeln!(fj, "{}", serde_json::to_string_pretty(&rep).map_err(io::Error::other)?)?;
    std::fs::write(format!("{}.html", r.prefix), crate::html::render(&rep))?;
    step.end(json!({"files": 6 + *caller::LOW_GQ as u32}));
    Ok(rep)
}

/// the repeats the reads do not decide, with what they show (all repeats: PREFIX.repeats.tsv)
fn regions_gene(regions: &Bed, x: &caller::Repeat) -> Option<String> {
    regions.iter().find(|(c, s, e, _)| *c == x.chrom && x.start < *e && x.end > *s).map(|b| b.3.clone())
}

fn repeats_json(repeats: &[caller::Repeat], regions: &Bed) -> Value {
    let uncertain: Vec<Value> = repeats
        .iter()
        .filter(|x| !x.certain())
        .map(|x| {
            let gene = regions_gene(regions, x);
            let (en, de) = x.reason();
            json!({"gene": gene, "chrom": x.chrom, "start": x.start + 1, "end": x.end, "repeat": x.unit, "reference_length": x.end - x.start,
                   "lengths": x.len, "reads": x.support, "gq": if x.len.is_some() { json!(x.gq.round()) } else { Value::Null },
                   "second_best_lengths": x.second, "reason": {"en": en, "de": de}})
        })
        .collect();
    json!({"checked": repeats.len(), "certain": repeats.len() - uncertain.len(), "uncertain": uncertain})
}

/// input files, reference and assembly; GRCh37 input with the reads lifted and left out (src/lift.rs)
fn input_info(r: &Run) -> Value {
    let mut v = json!({"files": [r.input], "reference": r.reference.unwrap_or(crate::refseq::BUILTIN)});
    if crate::lift::input_is37(r.input, r.reference) {
        let (lifted, left_out) = crate::lift::counts();
        v["assembly"] = json!("GRCh37");
        v["lift"] = json!({"to": "GRCh38", "chain": "ungapped blocks between GRCh38 and GRCh37 on chr13 and chr17", "reads_lifted": lifted, "reads_left_out": left_out, "pairs_split_by_block_border": crate::lift::mates_kept()});
        crate::runlog::decision("read", "input", "GRCh37 reads lifted", "reads across a block border are left out", json!({"reads_lifted": lifted, "reads_left_out": left_out}));
    } else {
        v["assembly"] = json!("GRCh38");
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    /// "nothing found" names what it leaves open, and only then
    #[test]
    fn nothing_found_names_what_is_open() {
        assert!(open_points(true, false, false).is_empty());
        let codes = |v: Vec<(&'static str, &'static str, &'static str)>| v.iter().map(|o| o.0).collect::<Vec<_>>();
        assert_eq!(codes(open_points(false, false, false)), ["exon_copy_number"]);
        assert_eq!(codes(open_points(false, true, true)), ["exon_copy_number", "uncertain_exons", "undecided_coding"]);
        let part = |open: bool| crate::cancer::risks(&[("BRCA1", "none", open), ("BRCA2", "none", false)])["cancers"][0]["genes"][0]["interpretation"]["en"].as_str().unwrap().to_string();
        assert!(part(true).contains("incomplete") && !part(false).contains("incomplete"));
    }

    /// the coding parts: ATG to stop codon, without the UTRs of the first and last coding exon
    #[test]
    fn coding_parts() {
        for (gene, lo, hi) in [("BRCA1", 43045678, 43124096), ("BRCA2", 32316461, 32398770)] {
            let c = hgvs::coding(gene);
            assert_eq!((c.iter().map(|x| x.0).min(), c.iter().map(|x| x.1).max()), (Some(lo), Some(hi)), "{gene}");
        }
    }
}
