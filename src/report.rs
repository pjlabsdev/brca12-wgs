//! `PREFIX.report.json`: the report part of an analysis (schema `genome.report.v1`, as kir-wgs and
//! hla-wgs). It holds the presentation of the result, derived only from `PREFIX.json` (and, when it is
//! there, the header of the run log): head, key findings, result tables and a chart as data, run
//! quality, method, validation, limits and references. Texts are message keys with arguments; the
//! messages in German and English (Fluent syntax) travel in the part, so either language can be set
//! without a new run. The overall report of Genome assembles such parts and computes nothing itself.
use serde_json::{Map, Value, json};

pub const SCHEMA: &str = "genome.report.v1";
/// DOI of all versions (Zenodo concept DOI)
pub const DOI: &str = "10.5281/zenodo.24173638";

/// validation of 2.0 (docs/validation-2.md; a test checks that the numbers stand there)
pub struct Val {
    pub id: &'static str,
    pub key: &'static str,
    pub args: &'static [(&'static str, u64)],
}
pub const VALIDATION: [Val; 3] = [
    Val { id: "giab_hg001", key: "val-giab", args: &[("snv_tp", 269), ("snv_n", 269), ("indel_tp", 49), ("indel_n", 49)] },
    Val { id: "hprc_39", key: "val-hprc", args: &[("samples", 39), ("snv_tp", 590), ("snv_n", 590), ("snv_fp", 0)] },
    Val { id: "carriers", key: "val-carriers", args: &[("found", 6), ("n", 6)] },
];

/// (key, German, English); `{ $name }` is an argument
const MSG: &[(&str, &str, &str)] = &[
    ("title", "BRCA1 und BRCA2", "BRCA1 and BRCA2"),
    ("ruo", "Nur für Forschung (RUO). Kein Medizinprodukt. Jeder Befund braucht vor einer medizinischen Entscheidung eine Bestätigung in einem akkreditierten Labor (Sanger, MLPA).", "Research use only (RUO). Not a medical device. Every finding needs confirmation in an accredited laboratory (Sanger, MLPA) before any medical decision."),
    ("sec-findings", "Kernaussagen", "Key findings"),
    ("sec-results", "Ergebnisse", "Results"),
    ("sec-quality", "Qualität des Laufs", "Run quality"),
    ("sec-method", "Methode", "Method"),
    ("sec-validation", "Validierungsstand", "Validation"),
    ("sec-limits", "Grenzen", "Limits"),
    ("sec-references", "Literatur", "References"),
    ("gene-pathogenic", "{ $gene }: pathogene Variante gefunden ({ $what })", "{ $gene }: pathogenic variant found ({ $what })"),
    ("gene-candidate", "{ $gene }: Befund, der bestätigt werden muss ({ $what })", "{ $gene }: finding that needs confirmation ({ $what })"),
    ("gene-none", "{ $gene }: keine pathogene Variante gefunden", "{ $gene }: no pathogenic variant found"),
    ("gene-none-open", "{ $gene }: keine pathogene Variante gefunden. Nicht ausgeschlossen: { $open }", "{ $gene }: no pathogenic variant found. Not ruled out: { $open }"),
    ("open-cnv", "Exon-Deletionen und -Duplikationen", "exon deletions and duplications"),
    ("open-exons", "Varianten in den unsicheren Exons", "variants in the uncertain exons"),
    ("open-cnv-exons", "Exon-Deletionen und -Duplikationen; Varianten in den unsicheren Exons", "exon deletions and duplications; variants in the uncertain exons"),
    ("open-coding", "Varianten an kodierenden Stellen, die die Reads nicht entscheiden", "variants at coding places the reads do not decide"),
    ("open-cnv-coding", "Exon-Deletionen und -Duplikationen; Varianten an kodierenden Stellen, die die Reads nicht entscheiden", "exon deletions and duplications; variants at coding places the reads do not decide"),
    ("open-exons-coding", "Varianten in den unsicheren Exons; Varianten an kodierenden Stellen, die die Reads nicht entscheiden", "variants in the uncertain exons; variants at coding places the reads do not decide"),
    ("open-cnv-exons-coding", "Exon-Deletionen und -Duplikationen; Varianten in den unsicheren Exons; Varianten an kodierenden Stellen, die die Reads nicht entscheiden", "exon deletions and duplications; variants in the uncertain exons; variants at coding places the reads do not decide"),
    ("gene-not-assessable", "{ $gene }: nicht beurteilbar, die Exons sind zu gering abgedeckt", "{ $gene }: not assessable, the exons are covered too little"),
    ("cnv-not-assessable", "Exon-Kopienzahl nicht beurteilbar: { $reason }", "Exon copy number not assessable: { $reason }"),
    ("cnv-reason-gc", "die Exon-Tiefe hängt vom GC-Gehalt ab", "the exon depth depends on the GC content"),
    ("cnv-reason-controls", "Kontrollfenster fehlen in der Eingabe", "control windows missing in the input"),
    ("uncertain-places", "Unsicher: Varianten, deren Genotyp die Reads nicht sicher belegen: { $variants }; Wiederholungen, deren Länge sie nicht entscheiden: { $repeats }", "Uncertain: variants whose genotype the reads do not settle: { $variants }; repeats whose length they do not decide: { $repeats }"),
    ("col-gene", "Gen", "Gene"),
    ("col-result", "Ergebnis", "Result"),
    ("col-small", "Kleine Varianten (PASS)", "Small variants (PASS)"),
    ("col-small-uncertain", "Unsichere Varianten", "Uncertain variants"),
    ("col-plp", "ClinVar pathogen", "ClinVar pathogenic"),
    ("col-lof", "Funktionsverlust", "Loss of function"),
    ("col-depth", "Tiefe Exons", "Exon depth"),
    ("col-pct20", "Exonbasen >= 20x (%)", "Exon bases >= 20x (%)"),
    ("col-uncertain", "Unsichere Exons", "Uncertain exons"),
    ("col-variant", "Variante", "Variant"),
    ("col-class", "Einstufung", "Class"),
    ("col-genotype", "Genotyp", "Genotype"),
    ("col-clinvar", "ClinVar", "ClinVar"),
    ("col-filter", "Filter", "Filter"),
    ("col-gq", "Genotypqualität (GQ)", "Genotype quality (GQ)"),
    ("col-reads", "Reads mit Variante / gesamt", "Reads with variant / all"),
    ("col-place", "Ort (GRCh38)", "Place (GRCh38)"),
    ("col-repeat", "Wiederholung", "Repeat"),
    ("col-ref-length", "Länge Referenz (bp)", "Reference length (bp)"),
    ("col-lengths", "Länge je Allel (bp)", "Length per allele (bp)"),
    ("col-second", "Nächstbeste Antwort (bp)", "Next best answer (bp)"),
    ("table-uncertain-variants", "Varianten mit unsicherem Genotyp", "Variants with an uncertain genotype"),
    ("table-uncertain-repeats", "Wiederholungen, die die Reads nicht entscheiden", "Repeats the reads do not decide"),
    ("table-genes", "Ergebnis je Gen", "Result per gene"),
    ("table-findings", "Befunde (pathogen oder zu bestätigen)", "Findings (pathogenic or to confirm)"),
    ("chart-exons", "Exons nach Status", "Exons by status"),
    ("chart-exons-x", "Gen und Status", "Gene and status"),
    ("chart-exons-y", "Exons", "Exons"),
    ("qc-depth", "Tiefe der kodierenden Exons, { $gene }", "Depth of the coding exons, { $gene }"),
    ("qc-depth-req", "mindestens 15x und mindestens 80 % der Exonbasen bei 20x, sonst nicht beurteilbar", "at least 15x and at least 80 % of exon bases at 20x, otherwise not assessable"),
    ("qc-cnv", "Exon-Kopienzahl bestimmt", "Exon copy number determined"),
    ("qc-cnv-req", "Kontrollfenster vorhanden und Abdeckung unabhängig vom GC-Gehalt (Steigung höchstens 0,2 log2 je 10 % GC)", "control windows present and coverage independent of GC content (slope at most 0.2 log2 per 10 % GC)"),
    ("qc-reads", "Reads in den Genregionen", "Reads in the gene regions"),
    ("qc-dup", "Anteil Duplikate (%)", "Duplicate share (%)"),
    ("qc-info", "zur Information", "for information"),
    ("method-text", "Ein Programm ohne externe Werkzeuge: Aus FASTQ werden die Reads der Genregionen über genomweit eindeutige 31-mere gefunden und mit einem eigenen Aligner ausgerichtet; BAM und CRAM werden direkt gelesen. Kleine Varianten ruft ein eigener Aufrufer (Pair-HMM über Haplotypen aus Alignment und lokaler Assemblierung). Die Annotation folgt den MANE-Select-Transkripten mit ClinVar und gnomAD. Die Exon-Kopienzahl wird mit 80 Referenzgenomen verglichen, Strukturvarianten aus Read-Paaren, geteilten Reads und bekannten Allelen. Ein Gen ohne Befund gilt nur bei ausreichender Abdeckung als ohne Befund.", "One program without external tools: from FASTQ the reads of the gene regions are found by genome-unique 31-mers and aligned with an own aligner; BAM and CRAM are read directly. Small variants come from an own caller (pair HMM over haplotypes from the alignments and local assembly). Annotation follows the MANE Select transcripts with ClinVar and gnomAD. Exon copy number is compared with 80 reference genomes, structural variants come from read pairs, split reads and known alleles. A gene without finding counts as such only with enough coverage."),
    ("method-paper", "Software und Bericht: { $link }", "Software and report: { $link }"),
    ("val-giab", "GIAB HG001 (30x), Genregionen: SNV { $snv_tp } von { $snv_n }, Indels { $indel_tp } von { $indel_n } gefunden", "GIAB HG001 (30x), gene regions: SNVs { $snv_tp } of { $snv_n }, indels { $indel_tp } of { $indel_n } found"),
    ("val-hprc", "{ $samples } HPRC-Genome mit assemblierten Haplotypen, Exons ±20 bp: SNV { $snv_tp } von { $snv_n } gefunden, { $snv_fp } falsch", "{ $samples } HPRC genomes with assembled haplotypes, exons ±20 bp: SNVs { $snv_tp } of { $snv_n } found, { $snv_fp } false"),
    ("val-carriers", "Bekannte Trägerinnen und Träger pathogener Varianten (1000 Genomes): { $found } von { $n } erkannt", "Known carriers of pathogenic variants (1000 Genomes): { $found } of { $n } detected"),
    ("limit-cnv", "Exon-Deletionen und -Duplikationen werden aus der Tiefe einer Einzelprobe geschätzt und brauchen eine Bestätigung (MLPA).", "Exon deletions and duplications are estimated from the depth of a single sample and need confirmation (MLPA)."),
    ("limit-homopolymer", "Indel-Längen in langen Homopolymeren können falsch sein.", "Indel lengths in long homopolymers can be wrong."),
    ("limit-other", "Andere Gene, mosaike Varianten und Varianten in schlecht abgedeckten Bereichen werden nicht erfasst.", "Other genes, mosaic variants and variants in poorly covered regions are not covered."),
    ("limit-uncertain", "Unsichere Exons in dieser Probe: { $exons }.", "Uncertain exons in this sample: { $exons }."),
    ("limit-repeats", "In langen Wiederholungen gilt eine Stelle auch bei hoher Genotypqualität (GQ) als unsicher, weil kurze Reads sie nicht ganz überspannen oder die Länge dort beim Vervielfältigen verrutscht.", "In long repeats a place counts as uncertain even with a high genotype quality (GQ), because short reads do not span it whole or its length slips in amplification."),
];

fn tx(key: &str, args: Value) -> Value {
    if args.as_object().map_or(true, |m| m.is_empty()) { json!({"key": key}) } else { json!({"key": key, "args": args}) }
}

/// all messages of one language in Fluent syntax
pub fn ftl(de: bool) -> String {
    MSG.iter().map(|(k, d, e)| format!("{k} = {}\n", if de { d } else { e })).collect()
}

/// a message with its arguments, from the Fluent text of the part (one line per message)
pub fn resolve(ftl: &str, t: &Value) -> String {
    let key = t["key"].as_str().unwrap_or("");
    let Some(mut s) = ftl.lines().find_map(|l| l.strip_prefix(key).and_then(|r| r.strip_prefix(" = ")).map(|x| x.to_string())) else {
        return format!("[{key}]");
    };
    if let Some(args) = t["args"].as_object() {
        for (k, v) in args {
            let v = if v.is_object() { resolve(ftl, v) } else { v.as_str().map(|x| x.to_string()).unwrap_or_else(|| v.to_string()) };
            s = s.replace(&format!("{{ ${k} }}"), &v);
        }
    }
    s
}

fn s(v: &Value) -> String {
    v.as_str().unwrap_or("").to_string()
}

pub fn crc(bytes: &[u8]) -> String {
    let mut c = flate2::Crc::new();
    c.update(bytes);
    format!("{:08x}", c.sum())
}

/// the header of the run log next to the result, when there is one, and its last time stamp
pub fn log_info(prefix: &str) -> (Option<Value>, Option<f64>) {
    let Ok(t) = std::fs::read_to_string(format!("{prefix}.log.jsonl")) else { return (None, None) };
    let ev: Vec<Value> = t.lines().filter_map(|l| serde_json::from_str(l).ok()).collect();
    let head = ev.iter().find(|e| e["kind"] == "header").cloned();
    let end = ev.iter().filter_map(|e| e["t"].as_f64()).fold(None, |a: Option<f64>, x| Some(a.map_or(x, |a| a.max(x))));
    (head, end)
}

/// read PREFIX.json and check that it is a brca12-wgs 2 result
pub fn load(prefix: &str) -> Result<(Vec<u8>, Value), String> {
    let raw = std::fs::read(format!("{prefix}.json")).map_err(|e| format!("{prefix}.json: {e}"))?;
    let rep: Value = serde_json::from_slice(&raw).map_err(|e| format!("{prefix}.json: {e}"))?;
    if rep["schema"] != crate::output::SCHEMA {
        return Err(format!("{prefix}.json is not a brca12-wgs 2 result"));
    }
    Ok((raw, rep))
}

/// short name of a variant: HGVS c. (and p.) or the position
fn vname(v: &Value) -> String {
    let c = v["hgvs_c"].as_str().map(|x| x.to_string()).unwrap_or_else(|| format!("{}:{} {}>{}", s(&v["chrom"]), v["pos"], s(&v["ref"]), s(&v["alt"])));
    match v["hgvs_p"].as_str() {
        Some(p) => format!("{c} p.({})", p.split_once(":p.").map(|x| x.1).unwrap_or(p).trim_start_matches('(').trim_end_matches(')')),
        None => c,
    }
}

/// the report part from the result `PREFIX.json` (read from `prefix`)
pub fn build(prefix: &str) -> Result<Value, String> {
    let (raw, rep) = load(prefix)?;
    let empty = vec![];
    let genes = rep["genes"].as_array().unwrap_or(&empty);
    let variants = rep["variants"].as_array().unwrap_or(&empty);
    let exons = rep["exons"].as_array().unwrap_or(&empty);
    let sample = std::path::Path::new(prefix).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let file = format!("{sample}.json");
    let (head_log, runtime) = log_info(prefix);
    let src = &rep["annotation_sources"];
    let head = json!({
        "title": tx("title", json!({})),
        "tool": "brca12-wgs",
        "version": rep["version"],
        "commit": head_log.as_ref().map(|h| h["commit"].clone()).unwrap_or(json!(option_env!("BRCA12_WGS_COMMIT"))),
        "sample": sample,
        "inputs": head_log.as_ref().map(|h| h["inputs"].clone()).unwrap_or(json!([])),
        "data": [{"name": "MANE Select", "version": src["transcripts"]}, {"name": "ClinVar", "version": src["clinvar"]}, {"name": "gnomAD", "version": src["gnomad"]}],
        "runtime_s": runtime.map(|t| (t * 10.0).round() / 10.0),
        "result": {"file": file, "schema": rep["schema"], "crc32": crc(&raw)},
        "notice": tx("ruo", json!({})),
    });

    // what the reads do not settle: variants in the gene regions without PASS, and the undecided repeats.
    // Without "repeats" in the result (BRCA12_LOW_GQ=0, results before it) the part stays as it was.
    let marked = rep["repeats"].is_object();
    let unsure: Vec<&Value> = variants.iter().filter(|v| marked && v["in_gene_region"] == true && v["filter"] != "PASS").collect();
    let undecided = rep["repeats"]["uncertain"].as_array().unwrap_or(&empty);

    // key findings: the result of each gene, what stays uncertain, then the exon copy number when it
    // could not be judged
    let mut findings = vec![];
    for (gi, g) in genes.iter().enumerate() {
        let gene = s(&g["gene"]);
        let mine: Vec<&Value> = variants.iter().filter(|v| v["gene"] == gene.as_str() && v["in_gene_region"] == true && (v["class"] == "pathogenic" || v["class"] == "candidate")).collect();
        let mut what: Vec<String> = mine.iter().map(|v| vname(v)).collect();
        what.extend(g["exon_copy_number"].as_array().into_iter().flatten().map(|c| format!("exon {} {}", s(&c["type"]), c["affected_exons"].as_array().map(|a| a.iter().map(s).collect::<Vec<_>>().join(", ")).unwrap_or_default())));
        what.extend(g["structural_variants"].as_array().into_iter().flatten().filter(|x| x["class"] == "pathogenic" || x["class"] == "candidate").map(|x| s(&x["type"]["en"])));
        let codes: Vec<&str> = g["not_ruled_out"].as_array().into_iter().flatten().filter_map(|o| o["code"].as_str()).collect();
        let open: Vec<&str> = [("exon_copy_number", "cnv"), ("uncertain_exons", "exons"), ("undecided_coding", "coding")].iter().filter(|o| codes.contains(&o.0)).map(|o| o.1).collect();
        let (key, level) = match g["result"].as_str() {
            Some("pathogenic") => ("gene-pathogenic", "certain"),
            Some("candidate") => ("gene-candidate", "partial"),
            Some("not_assessable") => ("gene-not-assessable", "none"),
            // "nothing found" is only as sure as what it rests on
            _ if !open.is_empty() => ("gene-none-open", "partial"),
            _ => ("gene-none", "certain"),
        };
        findings.push(json!({"id": format!("result-{gene}"), "text": tx(key, if key == "gene-none-open" { json!({"gene": gene, "open": tx(&format!("open-{}", open.join("-")), json!({}))}) } else { json!({"gene": gene, "what": what.join("; ")}) }), "certainty": {"level": level},
                             "source": {"file": file, "path": format!("genes[{gi}]")}}));
    }
    if !unsure.is_empty() || !undecided.is_empty() {
        findings.push(json!({"id": "uncertain-places", "text": tx("uncertain-places", json!({"variants": unsure.len(), "repeats": undecided.len()})), "certainty": {"level": "partial"},
                             "source": {"file": file, "path": "repeats"}}));
    }
    let cnv = &rep["exon_copy_number"];
    if cnv["enabled"] != true {
        let reason = if cnv["gc_slope_per_10pct"].is_number() { "cnv-reason-gc" } else { "cnv-reason-controls" };
        findings.push(json!({"id": "exon-copy-number", "text": tx("cnv-not-assessable", json!({"reason": tx(reason, json!({}))})), "certainty": {"level": "none"},
                             "source": {"file": file, "path": "exon_copy_number"}}));
    }

    // results: genes, findings, exons by status
    let col = |ks: &[&str]| ks.iter().map(|k| tx(k, json!({}))).collect::<Vec<_>>();
    let mut gcols = vec!["col-gene", "col-result", "col-small", "col-plp", "col-lof", "col-depth", "col-pct20", "col-uncertain"];
    if marked {
        gcols.insert(3, "col-small-uncertain");
    }
    let grows: Vec<Value> = genes.iter().map(|g| {
        let mut row = vec![g["gene"].clone(), g["result"].clone(), g["small_variants"].clone(), g["clinvar_plp"].clone(), g["loss_of_function"].clone(),
            g["coverage"]["coding_mean_depth"].clone(), g["coverage"]["pct20x"].clone(), json!(g["coverage"]["uncertain_exons"].as_array().map(|a| a.len()).unwrap_or(0))];
        if marked {
            row.insert(3, json!(unsure.iter().filter(|v| v["gene"] == g["gene"]).count()));
        }
        json!(row)
    }).collect();
    let frows: Vec<Value> = variants.iter().filter(|v| v["in_gene_region"] == true && (v["class"] == "pathogenic" || v["class"] == "candidate"))
        .map(|v| {
            // a pathogenic allele that fails a filter makes the gene a candidate (output::run): same here
            let class = if v["class"] == "pathogenic" && v["filter"].as_str().is_some_and(|f| f != "PASS") { json!("candidate") } else { v["class"].clone() };
            json!([v["gene"], vname(v), class, v["genotype"], v["clinvar"]["significance"]])
        }).collect();
    let mut xs = vec![];
    let mut ys = vec![];
    for gene in ["BRCA1", "BRCA2"] {
        for st in ["ok", "uncertain"] {
            xs.push(json!(format!("{gene} {st}")));
            ys.push(json!(exons.iter().filter(|e| e["gene"] == gene && e["status"] == st).count()));
        }
    }
    let mut results = vec![
        json!({"id": "genes", "kind": "table", "title": tx("table-genes", json!({})), "columns": col(&gcols), "rows": grows}),
        json!({"id": "findings", "kind": "table", "title": tx("table-findings", json!({})), "columns": col(&["col-gene", "col-variant", "col-class", "col-genotype", "col-clinvar"]), "rows": frows}),
        json!({"id": "exons", "kind": "chart", "title": tx("chart-exons", json!({})), "chart": {"type": "bar", "x": {"label": tx("chart-exons-x", json!({})), "values": xs}, "y": {"label": tx("chart-exons-y", json!({})), "values": ys}}}),
    ];
    if !unsure.is_empty() {
        let rows: Vec<Value> = unsure.iter().map(|v| json!([v["gene"], vname(v), v["genotype"], v["gq"], format!("{} / {}", v["alt_reads"], v["depth"]), v["filter"], v["clinvar"]["significance"]])).collect();
        results.push(json!({"id": "uncertain_variants", "kind": "table", "title": tx("table-uncertain-variants", json!({})),
            "columns": col(&["col-gene", "col-variant", "col-genotype", "col-gq", "col-reads", "col-filter", "col-clinvar"]), "rows": rows}));
    }
    if !undecided.is_empty() {
        let two = |v: &Value| v.as_array().map(|a| json!(a.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" / "))).unwrap_or(Value::Null);
        let rows: Vec<Value> = undecided.iter().map(|x| json!([x["gene"], format!("{}:{}-{}", s(&x["chrom"]), x["start"], x["end"]), x["repeat"], x["reference_length"], two(&x["lengths"]), two(&x["second_best_lengths"]), x["gq"]])).collect();
        results.push(json!({"id": "uncertain_repeats", "kind": "table", "title": tx("table-uncertain-repeats", json!({})),
            "columns": col(&["col-gene", "col-place", "col-repeat", "col-ref-length", "col-lengths", "col-second", "col-gq"]), "rows": rows}));
    }

    let th_depth = crate::output::MIN_ASSESSABLE_DEPTH;
    let th_pct = crate::output::MIN_ASSESSABLE_PCT20;
    let mut quality: Vec<Value> = genes.iter().map(|g| {
        let d = g["coverage"]["coding_mean_depth"].as_f64();
        let p = g["coverage"]["pct20x"].as_f64();
        json!({"id": format!("depth_{}", s(&g["gene"])), "label": tx("qc-depth", json!({"gene": g["gene"]})), "value": d,
               "ok": d.zip(p).map(|(d, p)| d >= th_depth && p >= th_pct), "requirement": tx("qc-depth-req", json!({}))})
    }).collect();
    quality.push(json!({"id": "exon_copy_number", "label": tx("qc-cnv", json!({})), "value": cnv["enabled"], "ok": cnv["enabled"].as_bool(), "requirement": tx("qc-cnv-req", json!({}))}));
    quality.push(json!({"id": "reads", "label": tx("qc-reads", json!({})), "value": rep["read_qc"]["reads_in_regions"], "ok": Value::Null, "requirement": tx("qc-info", json!({}))}));
    quality.push(json!({"id": "duplicates", "label": tx("qc-dup", json!({})), "value": rep["read_qc"]["duplicate_pct"], "ok": Value::Null, "requirement": tx("qc-info", json!({}))}));
    let all_ok = quality.iter().all(|q| q["ok"].as_bool() != Some(false));
    let validation: Vec<Value> = VALIDATION.iter().map(|v| {
        let args: Map<String, Value> = v.args.iter().map(|(k, n)| (k.to_string(), json!(n))).collect();
        json!({"id": v.id, "text": tx(v.key, Value::Object(args)), "source": "docs/validation-2.md"})
    }).collect();
    let mut limits: Vec<Value> = ["limit-cnv", "limit-homopolymer", "limit-other"].iter().map(|k| json!({"text": tx(k, json!({})), "sample": false})).collect();
    let unc: Vec<String> = genes.iter().flat_map(|g| g["coverage"]["uncertain_exons"].as_array().cloned().unwrap_or_default().into_iter().map(move |e| format!("{} {}", s(&g["gene"]), s(&e)))).collect();
    if !unc.is_empty() {
        limits.push(json!({"text": tx("limit-uncertain", json!({"exons": unc.join(", ")})), "sample": true}));
    }
    if !unsure.is_empty() || !undecided.is_empty() {
        limits.push(json!({"text": tx("limit-repeats", json!({})), "sample": true}));
    }
    let refs = vec![
        json!({"id": "brca12-wgs", "apa": format!("Jungwirth, P. (2026). brca12-wgs: BRCA1/BRCA2 germline analysis from whole-genome sequencing (Version {}) [Computer software]. Zenodo.", s(&rep["version"])), "doi": DOI}),
        json!({"id": "mane", "apa": "Morales, J., Pujar, S., Loveland, J. E., et al. (2022). A joint NCBI and EMBL-EBI transcript set for clinical genomics and research. Nature, 604, 310–315.", "doi": "10.1038/s41586-022-04558-8"}),
        json!({"id": "clinvar", "apa": "Landrum, M. J., Lee, J. M., Benson, M., et al. (2018). ClinVar: improving access to variant interpretations and supporting evidence. Nucleic Acids Research, 46(D1), D1062–D1067.", "doi": "10.1093/nar/gkx1153"}),
        json!({"id": "gnomad", "apa": "Karczewski, K. J., Francioli, L. C., Tiao, G., et al. (2020). The mutational constraint spectrum quantified from variation in 141,456 humans. Nature, 581, 434–443.", "doi": "10.1038/s41586-020-2308-7"}),
        json!({"id": "enigma", "apa": "Parsons, M. T., de la Hoya, M., Richardson, M. E., et al. (2024). Evidence-based recommendations for gene-specific ACMG/AMP variant classification from the ClinGen ENIGMA BRCA1 and BRCA2 Variant Curation Expert Panel. American Journal of Human Genetics, 111(9), 2044–2058.", "doi": "10.1016/j.ajhg.2024.07.013"}),
        json!({"id": "giab", "apa": "Wagner, J., Olson, N. D., Harris, L., et al. (2022). Benchmarking challenging small variants with linked and long reads. Cell Genomics, 2(5), 100128.", "doi": "10.1016/j.xgen.2022.100128"}),
    ];
    let link = format!("https://doi.org/{DOI}");
    let mut part = Map::new();
    part.insert("schema".into(), json!(SCHEMA));
    part.insert("head".into(), head);
    part.insert("findings".into(), json!(findings));
    part.insert("results".into(), json!(results));
    part.insert("quality".into(), json!({"ok": all_ok, "items": quality}));
    part.insert("method".into(), json!({"text": tx("method-text", json!({})), "paper": {"text": tx("method-paper", json!({"link": link})), "doi": DOI, "url": crate::html::SOURCE}}));
    part.insert("validation".into(), json!(validation));
    part.insert("limits".into(), json!(limits));
    part.insert("references".into(), json!(refs));
    part.insert("messages".into(), json!({"de": ftl(true), "en": ftl(false)}));
    let body = serde_json::to_string(&Value::Object(part.clone())).unwrap();
    part.insert("checksum".into(), json!({"algorithm": "crc32", "scope": "the part as compact JSON without this field", "value": crc(body.as_bytes())}));
    Ok(Value::Object(part))
}

/// write `PREFIX.report.json`
pub fn write(prefix: &str) -> Result<String, String> {
    let part = build(prefix)?;
    let out = format!("{prefix}.report.json");
    std::fs::write(&out, serde_json::to_string_pretty(&part).unwrap() + "\n").map_err(|e| format!("{out}: {e}"))?;
    Ok(out)
}

/// the part as plain text in one language (what a report shows, without layout)
pub fn text(part: &Value, de: bool) -> String {
    let m = s(&part["messages"][if de { "de" } else { "en" }]);
    let r = |t: &Value| resolve(&m, t);
    let h = &part["head"];
    let mut o = format!("{} · {} · brca12-wgs {} ({})\n{}\n", r(&h["title"]), s(&h["sample"]), s(&h["version"]), s(&h["commit"]), r(&h["notice"]));
    let empty = vec![];
    let list = |v: &Value| v.as_array().unwrap_or(&empty).clone();
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-findings"}))));
    for f in list(&part["findings"]) {
        o.push_str(&format!("- {}\n", r(&f["text"])));
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-results"}))));
    for x in list(&part["results"]) {
        match x["kind"].as_str() {
            Some("table") => {
                o.push_str(&format!("{}\n  {}\n", r(&x["title"]), list(&x["columns"]).iter().map(|c| r(c)).collect::<Vec<_>>().join(" | ")));
                for row in list(&x["rows"]) {
                    o.push_str(&format!("  {}\n", list(&row).iter().map(|v| v.as_str().map(|s| s.to_string()).unwrap_or_else(|| if v.is_null() { "-".into() } else { v.to_string() })).collect::<Vec<_>>().join(" | ")));
                }
            }
            Some("chart") => o.push_str(&format!("{}: {}\n", r(&x["title"]), list(&x["chart"]["x"]["values"]).iter().zip(list(&x["chart"]["y"]["values"])).map(|(a, b)| format!("{}: {b}", a.as_str().unwrap_or(""))).collect::<Vec<_>>().join(", "))),
            _ => {}
        }
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-quality"}))));
    for q in list(&part["quality"]["items"]) {
        let mark = match q["ok"].as_bool() { Some(true) => "ok", Some(false) => "!!", None => "  " };
        o.push_str(&format!("{mark} {}: {} ({})\n", r(&q["label"]), if q["value"].is_null() { "-".into() } else { q["value"].as_str().map(|x| x.to_string()).unwrap_or_else(|| q["value"].to_string()) }, r(&q["requirement"])));
    }
    o.push_str(&format!("\n{}\n{}\n{}\n", r(&json!({"key": "sec-method"})), r(&part["method"]["text"]), r(&part["method"]["paper"]["text"])));
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-validation"}))));
    for v in list(&part["validation"]) {
        o.push_str(&format!("- {}\n", r(&v["text"])));
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-limits"}))));
    for l in list(&part["limits"]) {
        o.push_str(&format!("- {}\n", r(&l["text"])));
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-references"}))));
    for x in list(&part["references"]) {
        let link = x["doi"].as_str().map(|d| format!("https://doi.org/{d}")).unwrap_or_else(|| s(&x["url"]));
        o.push_str(&format!("- {} {link}\n", s(&x["apa"])));
    }
    o
}

/// `brca12-wgs report PREFIX.json [--text de|en]`
pub fn run(a: &[String]) {
    let Some(j) = a.first() else { crate::errors::fail("BW-E001", "usage: brca12-wgs report PREFIX.json [--text de|en]") };
    let prefix = j.strip_suffix(".json").unwrap_or(j);
    if !std::path::Path::new(&format!("{prefix}.json")).is_file() {
        crate::errors::fail("BW-E021", &format!("{prefix}.json not found"));
    }
    let out = write(prefix).unwrap_or_else(|e| if e.contains("not a brca12-wgs") || e.contains(".json:") { crate::errors::fail("BW-E021", &e) } else { crate::errors::fail("BW-E020", &e) });
    match a.iter().position(|x| x == "--text") {
        Some(i) => {
            let part: Value = serde_json::from_str(&std::fs::read_to_string(&out).unwrap()).unwrap();
            print!("{}", text(&part, a.get(i + 1).map_or(false, |l| l == "de")));
        }
        None => eprintln!("brca12-wgs: {out}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn vars(s: &str) -> Vec<String> {
        let mut v: Vec<String> = s.match_indices("{ $").map(|(i, _)| s[i + 3..].split(' ').next().unwrap().to_string()).collect();
        v.sort();
        v
    }

    /// both languages have every message with the same arguments
    #[test]
    fn messages_complete() {
        let mut seen = std::collections::HashSet::new();
        for (k, d, e) in MSG {
            assert!(seen.insert(*k), "{k} twice");
            assert_eq!(vars(d), vars(e), "{k}: arguments differ between German and English");
            assert!(!d.is_empty() && !e.is_empty());
        }
    }

    /// the validation numbers stand in docs/validation-2.md
    #[test]
    fn validation_numbers_documented() {
        let doc = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/docs/validation-2.md")).unwrap().replace('\r', "");
        let row = |region: &str, ty: &str| -> Vec<u64> {
            let l = doc.lines().find(|l| l.starts_with(&format!("| {region} | {ty} |"))).unwrap_or_else(|| panic!("row {region} {ty} missing"));
            l.split('|').skip(3).filter_map(|x| x.trim().parse().ok()).collect()
        };
        // HG001 table comes first in the document: truth, TP, FP, FN
        let snv = row("gene loci", "SNV");
        assert_eq!((snv[0], snv[1]), (269, 269));
        let ind = row("gene loci", "indel");
        assert_eq!((ind[0], ind[1]), (49, 49));
        assert!(doc.contains("| exons +/- 20 bp | SNV | 590 | 590 | 0 | 0 |"), "HPRC exon SNVs");
        assert!(doc.contains("on six carriers: each variant was\nfound"), "carriers");
    }

    /// a part from a small result: every key resolves in both languages, the checksum holds
    #[test]
    fn part_from_result() {
        let dir = std::env::temp_dir().join(format!("brca12-wgs-report-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("S1");
        let p = p.to_str().unwrap();
        let rep = json!({"schema": crate::output::SCHEMA, "tool": "brca12-wgs", "version": "9.9.9",
            "annotation_sources": {"transcripts": "MANE", "clinvar": "2026-11-08", "gnomad": "4.1"},
            "read_qc": {"reads_in_regions": 1000, "duplicate_pct": 5.0},
            "exon_copy_number": {"enabled": false, "gc_slope_per_10pct": 0.6},
            "genes": [
                {"gene": "BRCA1", "result": "none", "small_variants": 10, "clinvar_plp": 0, "loss_of_function": 0, "exon_copy_number": null, "structural_variants": [],
                 "coverage": {"coding_mean_depth": 30.0, "pct20x": 97.0, "uncertain_exons": ["Exon 6 (Legacy 7)"]}},
                {"gene": "BRCA2", "result": "pathogenic", "small_variants": 12, "clinvar_plp": 1, "loss_of_function": 1, "exon_copy_number": null, "structural_variants": [],
                 "coverage": {"coding_mean_depth": 12.0, "pct20x": 60.0, "uncertain_exons": []}}],
            "variants": [{"gene": "BRCA2", "chrom": "chr13", "pos": 32340300, "ref": "A", "alt": "T", "hgvs_c": "NM_000059.4:c.7063G>T", "hgvs_p": "NP_000050.3:p.(Glu2355Ter)",
                          "class": "pathogenic", "genotype": "0/1", "in_gene_region": true, "clinvar": {"significance": "Pathogenic"}}],
            "exons": [{"gene": "BRCA1", "status": "ok"}, {"gene": "BRCA1", "status": "uncertain"}, {"gene": "BRCA2", "status": "ok"}]});
        std::fs::write(format!("{p}.json"), rep.to_string()).unwrap();
        let part = build(p).unwrap();
        let mut body = part.clone();
        let sum = body.as_object_mut().unwrap().remove("checksum").unwrap();
        assert_eq!(sum["value"], crc(serde_json::to_string(&body).unwrap().as_bytes()));
        for de in [true, false] {
            let t = text(&part, de);
            assert!(!t.contains("{ $") && !t.contains("[gene") && !t.contains("[cnv"), "unresolved text:\n{t}");
        }
        let en = text(&part, false);
        assert!(en.contains("BRCA2: pathogenic variant found (NM_000059.4:c.7063G>T p.(Glu2355Ter))"), "{en}");
        assert!(en.contains("BRCA1: no pathogenic variant found"), "{en}");
        assert!(en.contains("Exon copy number not assessable: the exon depth depends on the GC content"), "{en}");
        assert!(en.contains("Exons by status: BRCA1 ok: 1, BRCA1 uncertain: 1, BRCA2 ok: 1, BRCA2 uncertain: 0"), "{en}");
        assert_eq!(part["quality"]["ok"], false);
        // a result without "repeats" (BRCA12_LOW_GQ=0) says nothing about uncertain places
        assert!(!en.contains("Uncertain variants") && !en.contains("Uncertain: "), "{en}");
        assert_eq!(part["results"].as_array().unwrap().len(), 3);
        let de = text(&part, true);
        assert!(de.contains("BRCA2: pathogene Variante gefunden") && de.contains("Exon-Kopienzahl nicht beurteilbar"), "{de}");
        // what the reads do not settle stands in the part: key finding, number per gene, both tables
        let mut unsure = rep.clone();
        unsure["variants"].as_array_mut().unwrap().push(json!({"gene": "BRCA2", "chrom": "chr13", "pos": 32349216, "ref": "CA", "alt": "C", "hgvs_c": "NM_000059.4:c.7007+2343del", "hgvs_p": null,
            "class": "benign", "genotype": "0/1", "filter": "GQ", "gq": 21, "alt_reads": 14, "depth": 19, "in_gene_region": true, "clinvar": null}));
        unsure["variants"][0]["filter"] = json!("PASS");
        unsure["repeats"] = json!({"checked": 9, "certain": 7, "uncertain": [
            {"gene": "BRCA2", "chrom": "chr13", "start": 32349217, "end": 32349239, "repeat": "A", "reference_length": 23, "lengths": [22, 23], "second_best_lengths": [23, 23], "gq": 21.0},
            {"gene": "BRCA1", "chrom": "chr17", "start": 43100502, "end": 43100710, "repeat": "TA", "reference_length": 209, "lengths": null, "second_best_lengths": null, "gq": null}]});
        unsure["genes"][0]["not_ruled_out"] = json!([{"code": "exon_copy_number"}, {"code": "uncertain_exons"}]);
        std::fs::write(format!("{p}.json"), unsure.to_string()).unwrap();
        let part = build(p).unwrap();
        let en = text(&part, false);
        assert!(en.contains("Uncertain: variants whose genotype the reads do not settle: 1; repeats whose length they do not decide: 2"), "{en}");
        assert!(en.contains("  BRCA2 | NM_000059.4:c.7007+2343del | 0/1 | 21 | 14 / 19 | GQ | -"), "{en}");
        assert!(en.contains("  BRCA2 | chr13:32349217-32349239 | A | 23 | 22 / 23 | 23 / 23 | 21.0"), "{en}");
        assert!(en.contains("  BRCA1 | chr17:43100502-43100710 | TA | 209 | - | - | -"), "{en}");
        assert!(text(&part, true).contains("nicht sicher belegen: 1; "));
        let level = |id: &str| part["findings"].as_array().unwrap().iter().find(|f| f["id"] == id).map(|f| f["certainty"]["level"].clone());
        assert_eq!(level("uncertain-places"), Some(json!("partial")));
        assert_eq!(level("result-BRCA1"), Some(json!("partial")), "what is not ruled out limits \"nothing found\"");
        assert!(en.contains("BRCA1: no pathogenic variant found. Not ruled out: exon deletions and duplications; variants in the uncertain exons"), "{en}");
        for t in part["results"].as_array().unwrap().iter().filter(|t| t["kind"] == "table") {
            for row in t["rows"].as_array().unwrap() {
                assert_eq!(row.as_array().unwrap().len(), t["columns"].as_array().unwrap().len(), "{}", t["id"]);
            }
        }
        assert_eq!((&part["results"][0]["rows"][0][3], &part["results"][0]["rows"][1][3]), (&json!(0), &json!(1)));
        std::fs::remove_dir_all(&dir).ok();
    }
}
