//! Charts of the result page (SVG, drawn from PREFIX.json): gene map with exons, findings and
//! copy-number events; depth per exon; exon copy number as log2 deviation; allele fraction of the
//! variants. Every axis has a line, round ticks and a title with its unit (pjtools checklist); the
//! status of an exon is shown by colour and by pattern, never by colour alone.
use serde_json::Value;

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

/// round tick step (1, 2 or 5 times a power of ten) for about `n` ticks up to `max`
pub fn tick_step(max: f64, n: f64) -> f64 {
    let raw = (max / n).max(1e-9);
    let p = 10f64.powf(raw.log10().floor());
    for m in [1.0, 2.0, 5.0, 10.0] {
        if m * p >= raw {
            return m * p;
        }
    }
    10.0 * p
}

fn fmt_tick(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 { format!("{}", v.round() as i64) } else { format!("{v:.1}") }
}

/// y axis with line, ticks, grid lines and a rotated title; returns the SVG and the scale
struct Axis {
    lo: f64,
    hi: f64,
    top: f64,
    bottom: f64,
}

impl Axis {
    fn y(&self, v: f64) -> f64 {
        self.bottom - (v - self.lo) / (self.hi - self.lo) * (self.bottom - self.top)
    }
    fn draw(&self, left: f64, right: f64, step: f64, title: &str) -> String {
        let mut s = format!("<line class=\"axl\" x1=\"{left}\" y1=\"{:.1}\" x2=\"{left}\" y2=\"{:.1}\"/>", self.top, self.bottom);
        let mut v = (self.lo / step).ceil() * step;
        while v <= self.hi + 1e-9 {
            let y = self.y(v);
            s.push_str(&format!("<line class=\"grid\" x1=\"{left}\" y1=\"{y:.1}\" x2=\"{right}\" y2=\"{y:.1}\"/><line class=\"axl\" x1=\"{:.1}\" y1=\"{y:.1}\" x2=\"{left}\" y2=\"{y:.1}\"/><text class=\"ax\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{}</text>",
                left - 4.0, left - 7.0, y + 4.0, fmt_tick(v)));
            v += step;
        }
        s.push_str(&format!("<text class=\"axt\" transform=\"translate(12 {:.1}) rotate(-90)\" text-anchor=\"middle\">{}</text>", (self.top + self.bottom) / 2.0, esc(title)));
        s
    }
}

fn exons_of<'a>(rep: &'a Value, gene: &str) -> Vec<&'a Value> {
    let mut v: Vec<&Value> = rep["exons"].as_array().map(|a| a.iter().filter(|e| e["gene"] == gene).collect()).unwrap_or_default();
    v.sort_by_key(|e| e["exon"].as_u64().unwrap_or(0));
    v
}

fn short_label(e: &Value) -> String {
    e["exon"].as_u64().map(|n| n.to_string()).unwrap_or_default()
}

/// gene map: the exons on the genome (5' to 3' of the gene from left to right), coloured by status,
/// with the findings (triangles) and exon copy-number calls and structural variants (bars) on top
pub fn gene_map(rep: &Value, gene: &str, de: bool) -> String {
    let ex = exons_of(rep, gene);
    if ex.is_empty() {
        return String::new();
    }
    let minus = gene == "BRCA1";
    let lo = ex.iter().filter_map(|e| e["start"].as_u64()).min().unwrap_or(0) as f64;
    let hi = ex.iter().filter_map(|e| e["end"].as_u64()).max().unwrap_or(1) as f64;
    let (w, l, r) = (960.0, 20.0, 20.0);
    let pw = w - l - r;
    // gene direction left to right: BRCA1 lies on the minus strand
    let x = |p: f64| if minus { l + (hi - p) / (hi - lo) * pw } else { l + (p - lo) / (hi - lo) * pw };
    let (ty, th) = (58.0, 22.0);
    let h = 150.0;
    let mut s = format!("<svg viewBox=\"0 0 {w} {h}\" width=\"{w}\" role=\"img\" aria-label=\"{}\">",
        esc(&format!("{} {gene}", if de { "Genkarte" } else { "Gene map" })));
    s.push_str(&format!("<line class=\"intron\" x1=\"{l}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"/>", ty + th / 2.0, l + pw, ty + th / 2.0));
    for e in &ex {
        let (a, b) = (e["start"].as_f64().unwrap_or(0.0), e["end"].as_f64().unwrap_or(0.0));
        let (x1, x2) = (x(a).min(x(b)), x(a).max(x(b)));
        let ok = e["status"] == "ok";
        let title = format!("{} {} · {:.1}x · {}", gene, e["label"].as_str().unwrap_or(""), e["mean_depth"].as_f64().unwrap_or(0.0),
            if ok { if de { "sicher" } else { "ok" } } else if de { "unsicher" } else { "uncertain" });
        s.push_str(&format!("<g><title>{}</title><rect class=\"exb {}\" x=\"{x1:.1}\" y=\"{ty}\" width=\"{:.1}\" height=\"{th}\"/></g>", esc(&title), if ok { "ok" } else { "unc" }, (x2 - x1).max(2.0)));
    }
    // exon numbers under the boxes, thinned where they would collide
    let mut last = f64::NEG_INFINITY;
    for e in &ex {
        let c = (x(e["start"].as_f64().unwrap_or(0.0)) + x(e["end"].as_f64().unwrap_or(0.0))) / 2.0;
        if (c - last).abs() >= 18.0 {
            s.push_str(&format!("<text class=\"ax\" x=\"{c:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>", ty + th + 14.0, short_label(e)));
            last = c;
        }
    }
    // events: exon copy number and structural variants as bars above, small-variant findings as triangles
    let g = rep["genes"].as_array().and_then(|a| a.iter().find(|x| x["gene"] == gene));
    let mut ev_y = 30.0;
    if let Some(g) = g {
        for c in g["exon_copy_number"].as_array().into_iter().flatten() {
            let (a, b) = (c["start"].as_f64().unwrap_or(0.0), c["end"].as_f64().unwrap_or(0.0));
            let (x1, x2) = (x(a).min(x(b)), x(a).max(x(b)));
            s.push_str(&format!("<g><title>{}</title><rect class=\"evb cnv\" x=\"{x1:.1}\" y=\"{ev_y}\" width=\"{:.1}\" height=\"8\"/></g>",
                esc(&format!("{} {} · {} {}", c["type"].as_str().unwrap_or(""), c["affected_exons"].as_array().map(|a| a.iter().filter_map(|x| x.as_str()).collect::<Vec<_>>().join(", ")).unwrap_or_default(), if de { "Kopienzahl" } else { "copy number" }, c["copy_number"])), (x2 - x1).max(3.0)));
            ev_y -= 10.0;
        }
        for v in g["structural_variants"].as_array().into_iter().flatten().filter(|v| v["class"] == "pathogenic" || v["class"] == "candidate") {
            let (a, b) = (v["start"].as_f64().unwrap_or(0.0), v["end"].as_f64().unwrap_or(0.0));
            let (x1, x2) = (x(a.max(lo)).min(x(b.min(hi))), x(a.max(lo)).max(x(b.min(hi))));
            s.push_str(&format!("<g><title>{}</title><rect class=\"evb sv\" x=\"{x1:.1}\" y=\"{ev_y}\" width=\"{:.1}\" height=\"8\"/></g>",
                esc(v["type"][if de { "de" } else { "en" }].as_str().unwrap_or("")), (x2 - x1).max(3.0)));
            ev_y -= 10.0;
        }
    }
    for v in rep["variants"].as_array().into_iter().flatten().filter(|v| v["gene"] == gene && v["in_gene_region"] == true && (v["class"] == "pathogenic" || v["class"] == "candidate")) {
        let p = v["pos"].as_f64().unwrap_or(0.0);
        if p < lo || p > hi {
            continue;
        }
        let cx = x(p);
        s.push_str(&format!("<g><title>{}</title><path class=\"fnd {}\" d=\"M{:.1} {:.1} l-6 -11 h12 z\"/></g>",
            esc(v["hgvs_c"].as_str().unwrap_or("")), v["class"].as_str().unwrap_or(""), cx, ty - 2.0));
    }
    // scale: kb along the gene
    let len_kb = (hi - lo) / 1000.0;
    let step = tick_step(len_kb, 6.0);
    let ay = ty + th + 28.0;
    s.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{ay}\" x2=\"{:.1}\" y2=\"{ay}\"/>", l + pw));
    let mut k = 0.0;
    while k <= len_kb + 1e-9 {
        let xx = l + k / len_kb * pw;
        s.push_str(&format!("<line class=\"axl\" x1=\"{xx:.1}\" y1=\"{ay}\" x2=\"{xx:.1}\" y2=\"{:.1}\"/><text class=\"ax\" x=\"{xx:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>", ay + 4.0, ay + 16.0, fmt_tick(k)));
        k += step;
    }
    s.push_str(&format!("<text class=\"axt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text></svg>", l + pw / 2.0, h - 2.0,
        esc(if de { "ABSTAND VOM ERSTEN EXON IN LESERICHTUNG DES GENS (KB)" } else { "DISTANCE FROM THE FIRST EXON IN GENE DIRECTION (KB)" })));
    s
}

/// mean depth of every exon as bars, with the 20x line below which an exon counts as uncertain
pub fn depth_chart(rep: &Value, gene: &str, de: bool) -> String {
    let ex = exons_of(rep, gene);
    if ex.is_empty() {
        return String::new();
    }
    let max = ex.iter().filter_map(|e| e["mean_depth"].as_f64()).fold(20.0, f64::max);
    let step = tick_step(max, 5.0);
    let hi = (max / step).ceil() * step;
    let (w, h, l, r, t, b) = (960.0, 230.0, 52.0, 40.0, 12.0, 48.0);
    let ax = Axis { lo: 0.0, hi, top: t, bottom: h - b };
    let pw = w - l - r;
    let bw = pw / ex.len() as f64;
    let mut s = format!("<svg viewBox=\"0 0 {w} {h}\" width=\"{w}\" role=\"img\" aria-label=\"{}\">", esc(&format!("{} {gene}", if de { "Tiefe je Exon" } else { "Depth per exon" })));
    s.push_str(&ax.draw(l, l + pw, step, if de { "MITTLERE TIEFE (x)" } else { "MEAN DEPTH (x)" }));
    for (i, e) in ex.iter().enumerate() {
        let d = e["mean_depth"].as_f64().unwrap_or(0.0);
        let ok = e["status"] == "ok";
        let x0 = l + i as f64 * bw + bw * 0.15;
        let y0 = ax.y(d);
        s.push_str(&format!("<g><title>{}</title><rect class=\"bar {}\" x=\"{x0:.1}\" y=\"{y0:.1}\" width=\"{:.1}\" height=\"{:.1}\"/></g><text class=\"ax\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>",
            esc(&format!("{} {} · {d:.1}x · {:.1} % ≥20x", gene, e["label"].as_str().unwrap_or(""), e["pct20x"].as_f64().unwrap_or(0.0))),
            if ok { "ok" } else { "unc" }, bw * 0.7, (ax.y(0.0) - y0).max(0.5), x0 + bw * 0.35, h - b + 14.0, short_label(e)));
    }
    let y20 = ax.y(20.0);
    s.push_str(&format!("<line class=\"thr\" x1=\"{l}\" y1=\"{y20:.1}\" x2=\"{:.1}\" y2=\"{y20:.1}\"/><text class=\"vl\" x=\"{:.1}\" y=\"{:.1}\">20x</text>", l + pw, l + pw + 4.0, y20 + 4.0));
    s.push_str(&format!("<text class=\"axt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text></svg>", l + pw / 2.0, h - 6.0, if de { "EXON (MANE SELECT)" } else { "EXON (MANE SELECT)" }));
    s
}

/// exon copy number: log2 deviation from the 80 reference genomes per exon, with the expected lines
/// for one and three copies and the called segments
pub fn cnv_chart(rep: &Value, gene: &str, de: bool) -> String {
    let ex = exons_of(rep, gene);
    // copy number None: withheld (the GC gate rejected the profile), shown as unknown, never as two
    let pts: Vec<(usize, f64, Option<i64>)> = ex.iter().enumerate().filter_map(|(i, e)| {
        let c = &e["copy_number"];
        Some((i, c["log2_deviation"].as_f64()?, c["copy_number"].as_i64()))
    }).collect();
    if pts.is_empty() {
        return String::new();
    }
    let mn = pts.iter().map(|p| p.1).fold(-1.5, f64::min);
    let mx = pts.iter().map(|p| p.1).fold(1.0, f64::max);
    let step = tick_step(mx - mn, 5.0);
    let (lo, hi) = ((mn / step).floor() * step, (mx / step).ceil() * step);
    let (w, h, l, r, t, b) = (960.0, 230.0, 52.0, 70.0, 12.0, 48.0);
    let ax = Axis { lo, hi, top: t, bottom: h - b };
    let pw = w - l - r;
    let bw = pw / ex.len() as f64;
    let mut s = format!("<svg viewBox=\"0 0 {w} {h}\" width=\"{w}\" role=\"img\" aria-label=\"{}\">", esc(&format!("{} {gene}", if de { "Exon-Kopienzahl" } else { "Exon copy number" })));
    s.push_str(&ax.draw(l, l + pw, step, if de { "LOG2-ABWEICHUNG" } else { "LOG2 DEVIATION" }));
    for (v, lab) in [(-1.0, if de { "1 Kopie" } else { "1 copy" }), (1.5f64.log2(), if de { "3 Kopien" } else { "3 copies" })] {
        if v >= lo && v <= hi {
            let y = ax.y(v);
            s.push_str(&format!("<line class=\"thr\" x1=\"{l}\" y1=\"{y:.1}\" x2=\"{:.1}\" y2=\"{y:.1}\"/><text class=\"vl\" x=\"{:.1}\" y=\"{:.1}\">{lab}</text>", l + pw, l + pw + 4.0, y + 4.0));
        }
    }
    let y0 = ax.y(0.0);
    s.push_str(&format!("<line class=\"zero\" x1=\"{l}\" y1=\"{y0:.1}\" x2=\"{:.1}\" y2=\"{y0:.1}\"/>", l + pw));
    for (i, d, cn) in &pts {
        let cx = l + (*i as f64 + 0.5) * bw;
        let cls = match cn { Some(2) => "dot ok", Some(_) => "dot call", None => "dot unk" };
        let cn_txt = match cn { Some(c) => c.to_string(), None => (if de { "nicht bestimmt" } else { "not called" }).to_string() };
        s.push_str(&format!("<g><title>{}</title><circle class=\"{cls}\" cx=\"{cx:.1}\" cy=\"{:.1}\" r=\"4.5\"/></g>",
            esc(&format!("{} {} · log2 {d:.2} · {} {cn_txt}", gene, ex[*i]["label"].as_str().unwrap_or(""), if de { "Kopienzahl" } else { "copy number" })), ax.y(*d)));
    }
    for (i, e) in ex.iter().enumerate() {
        s.push_str(&format!("<text class=\"ax\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>", l + (i as f64 + 0.5) * bw, h - b + 14.0, short_label(e)));
    }
    s.push_str(&format!("<text class=\"axt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">EXON</text></svg>", l + pw / 2.0, h - 6.0));
    s
}

/// histogram of the allele fraction of all PASS variants in the gene regions (bins of 0.05): the
/// genotype follows from it (about 0.5 heterozygous, about 1 homozygous)
pub fn af_chart(rep: &Value, de: bool) -> String {
    let af: Vec<f64> = rep["variants"].as_array().into_iter().flatten()
        .filter(|v| v["filter"] == "PASS").filter_map(|v| v["allele_fraction"].as_f64()).collect();
    if af.is_empty() {
        return String::new();
    }
    let mut bins = [0u32; 20];
    for a in &af {
        bins[((a * 20.0).floor() as usize).min(19)] += 1;
    }
    let max = *bins.iter().max().unwrap() as f64;
    let step = tick_step(max, 5.0);
    let hi = (max / step).ceil() * step;
    let (w, h, l, r, t, b) = (960.0, 220.0, 52.0, 10.0, 12.0, 48.0);
    let ax = Axis { lo: 0.0, hi, top: t, bottom: h - b };
    let pw = w - l - r;
    let bw = pw / 20.0;
    let mut s = format!("<svg viewBox=\"0 0 {w} {h}\" width=\"{w}\" role=\"img\" aria-label=\"{}\">", if de { "Allelanteil der Varianten" } else { "Allele fraction of the variants" });
    s.push_str(&ax.draw(l, l + pw, step, if de { "VARIANTEN" } else { "VARIANTS" }));
    for (i, n) in bins.iter().enumerate() {
        let x0 = l + i as f64 * bw + 1.0;
        let y0 = ax.y(*n as f64);
        s.push_str(&format!("<g><title>{:.2}–{:.2}: {n}</title><rect class=\"bar ok\" x=\"{x0:.1}\" y=\"{y0:.1}\" width=\"{:.1}\" height=\"{:.1}\"/></g>", i as f64 * 0.05, (i + 1) as f64 * 0.05, bw - 2.0, ax.y(0.0) - y0));
    }
    let ay = h - b;
    s.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{ay}\" x2=\"{:.1}\" y2=\"{ay}\"/>", l + pw));
    for k in 0..=10 {
        let v = k as f64 * 0.1;
        let xx = l + v * pw;
        s.push_str(&format!("<line class=\"axl\" x1=\"{xx:.1}\" y1=\"{ay}\" x2=\"{xx:.1}\" y2=\"{:.1}\"/><text class=\"ax\" x=\"{xx:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{v:.1}</text>", ay + 4.0, ay + 16.0));
    }
    s.push_str(&format!("<text class=\"axt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text></svg>", l + pw / 2.0, h - 6.0,
        if de { "ANTEIL DER READS MIT DER VARIANTE (n = " } else { "SHARE OF READS WITH THE VARIANT (n = " }.to_string() + &af.len().to_string() + ")"));
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_ticks() {
        assert_eq!(tick_step(37.0, 5.0), 10.0);
        assert_eq!(tick_step(8.0, 5.0), 2.0);
        assert_eq!(tick_step(0.9, 5.0), 0.2);
        assert_eq!(tick_step(260.0, 5.0), 100.0);
    }
}
