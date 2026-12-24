//! the numbers in validation/fewer_errors/README.md and the CHANGELOG are those of the result tables

fn read(p: &str) -> String {
    std::fs::read_to_string(p).unwrap().replace('\r', "")
}

#[test]
fn texts_have_the_numbers_of_the_tables() {
    let (readme, log) = (read("validation/fewer_errors/README.md"), read("CHANGELOG.md"));
    let table = read("validation/fewer_errors/results/hprc.tsv");
    let mut sum = std::collections::HashMap::new();
    for f in table.lines().skip(1).map(|l| l.split('\t').collect::<Vec<_>>()).filter(|f| f[3] == "gene_loci") {
        assert!(readme.contains(&format!("{} / {} / {}", f[5], f[6], f[7])), "{f:?}");
        *sum.entry((f[0].to_string(), f[2].to_string())).or_insert(0) += f[6].parse::<u32>().unwrap() + f[7].parse::<u32>().unwrap();
    }
    let e = |s: &str, c: &str| sum[&(s.to_string(), c.to_string())];
    for s in ["check", "development"] {
        assert!(log.contains(&format!("{} to {} on", e(s, "main"), e(s, "new"))), "{s}");
        assert!(log.contains(&format!("{})", e(s, "gatk"))), "{s}");
    }
    let giab = read("validation/fewer_errors/results/giab.tsv");
    let g = |state: &str, ty: &str| -> u32 {
        giab.lines().map(|l| l.split('\t').collect::<Vec<_>>()).filter(|f| f[0].starts_with("GIAB") && f[3] == state && f[4] == ty).map(|f| f[6].parse::<u32>().unwrap() + f[7].parse::<u32>().unwrap()).sum()
    };
    assert!(log.contains(&format!("indel errors {} to {}, SNV errors {} to {}", g("main", "INDEL"), g("new", "INDEL"), g("main", "SNV"), g("new", "SNV"))));
    for l in read("validation/fewer_errors/results/runs_check.tsv").lines().skip(1) {
        assert!(readme.contains(&format!(" {} |", l.rsplit('\t').next().unwrap())), "{l}");
    }
}
