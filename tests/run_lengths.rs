//! the numbers in validation/run_lengths/README.md and the CHANGELOG are those of the result table

fn read(p: &str) -> String {
    std::fs::read_to_string(p).unwrap().replace('\r', "")
}

#[test]
fn texts_have_the_numbers_of_the_table() {
    let (readme, log) = (read("validation/run_lengths/README.md"), read("CHANGELOG.md"));
    // (samples, caller) -> wrong and stated as certain, wrong and marked as uncertain
    let mut wrong = std::collections::BTreeMap::new();
    for l in read("validation/run_lengths/results/certainty.tsv").lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        if f[3] == "gene_loci" {
            let v = wrong.entry((f[0].to_string(), f[2].to_string())).or_insert([0u32; 2]);
            v[(f[5] == "uncertain") as usize] += f[7].parse::<u32>().unwrap() + f[9].parse::<u32>().unwrap();
        }
    }
    assert_eq!(wrong.len(), 8);
    for ((s, c), [a, b]) in &wrong {
        let c = if c == "gatk" { "GATK" } else { c };
        assert!(readme.lines().any(|l| l.starts_with(&format!("| {s}")) && l.ends_with(&format!("| {c} | {a} | {b} | {} |", a + b))), "{s} {c} {a} {b}");
    }
    let w = |s: &str, c: &str| wrong[&(s.to_string(), c.to_string())];
    for (s, name) in [("check", "92 check"), ("development", "130 development")] {
        let (m, n) = (w(s, "main"), w(s, "new"));
        assert!(log.contains(&format!("{} to {} on {name} genomes", m[0] + m[1], n[0] + n[1])), "{s}");
    }
    let (c, d) = ((w("check", "main"), w("check", "new")), (w("development", "main"), w("development", "new")));
    assert!(log.contains(&format!("{} to {} and {} to {}", c.0[0], c.1[0], d.0[0], d.1[0])));
    let (m, n) = (w("GIAB", "main"), w("GIAB", "new"));
    assert!(m[0] == n[0] && log.contains(&format!("stay at {} and uncertain ones go from {} to {}", n[0], m[1], n[1])));
}
