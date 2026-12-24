//! the numbers in validation/certainty/README.md and the CHANGELOG are those of the result table

fn read(p: &str) -> String {
    std::fs::read_to_string(p).unwrap().replace('\r', "")
}

#[test]
fn texts_have_the_numbers_of_the_table() {
    let (readme, log) = (read("validation/certainty/README.md"), read("CHANGELOG.md"));
    // (samples, caller, stated) -> right calls, wrong calls, found, missed
    let mut sum = std::collections::HashMap::new();
    for l in read("validation/certainty/results/certainty.tsv").lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        if f[3] == "gene_loci" {
            let v = sum.entry((f[0].to_string(), f[2].to_string(), f[5].to_string())).or_insert([0u32; 4]);
            for (x, y) in v.iter_mut().zip(&f[6..10]) {
                *x += y.parse::<u32>().unwrap();
            }
        }
    }
    let get = |s: &str, c: &str, stated: &str| sum[&(s.to_string(), c.to_string(), stated.to_string())];
    let wrong = |s: &str, c: &str, stated: &str| get(s, c, stated)[1] + get(s, c, stated)[3];
    for (s, c) in sum.keys().map(|k| (&k.0, &k.1)) {
        let (a, b) = (wrong(s, c, "certain"), wrong(s, c, "uncertain"));
        assert!(readme.lines().any(|l| l.contains(&format!("| {c} | {a} | {b} |"))), "{s} {c} {a} {b}");
    }
    for s in ["check", "development", "GIAB"] {
        assert!(log.contains(&format!("{} to {} on", wrong(s, "main", "certain"), wrong(s, "new", "certain"))), "{s}");
    }
    let (sure, marked) = (get("check", "new", "certain")[0], get("check", "new", "uncertain")[0]);
    let share = format!("{:.1} %", 100.0 * marked as f64 / (sure + marked) as f64);
    assert!(readme.contains(&share) && log.contains(&share), "{share}");
}
