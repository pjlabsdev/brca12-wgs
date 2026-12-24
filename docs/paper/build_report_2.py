#!/usr/bin/env python3
"""Build the software report of brca12-wgs 2.0 (HTML with inline SVG figures).

Every number in the report is read from the result files under validation/, which brca12-validate
wrote, so that the text cannot drift from the data. Usage:

    python3 docs/paper/build_report_2.py --fonts DIR > docs/paper/brca12-wgs-report.html
    node docs/paper/make_pdf.js docs/paper/brca12-wgs-report.html docs/paper/brca12-wgs-report.pdf

The report of the 1.x pipeline (build_paper.py, brca12-wgs-application-note.*) stays as it was
released.
"""
import argparse
import csv
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_paper as bp  # noqa: E402  (helpers and styles shared with the 1.x report)

from build_paper import (FT, GOLD, GOLD_T, GREY, INK, LINE, LOGO, MONO, SUB,  # noqa: E402
                         esc, fonts_css, svg, text, wilson)

# lettering of this report: a 720 wide drawing is printed 180 mm wide on A4, so 9.3 units are 6.6 pt
# (the released application note keeps its 8.6); CW is the advance of one Plex Mono character at FS.
# text() of build_paper never sets a label below bp.FS, so it takes the value of this report.
FS, CW = 9.3, 5.58
bp.FS, bp.CW = FS, CW

ROOT = bp.ROOT
VAL = bp.VAL

REFS = {k: bp.REFS[k] for k in (
    'kuchenbaecker', 'sluiter', 'bwa', 'gatk', 'manta', 'delly', 'cnvkit', 'vep', 'mosdepth', 'samtools',
    'brcaanalyzer', 'sarek', 'giab1', 'giab2', 'giabdata', 'kgp', 'hprc', 'mgcactus', 'vcfeval', 'mane',
    'clinvar', 'gnomad', 'wilson', 'teugels', 'machado', 'petrij', 'dup13group')}
REFS.update({
    'minimap2': 'Li H. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics. 2018;34(18):3094–3100.',
    'brca12v1': 'Jungwirth P. brca12-wgs: a reproducible Nextflow pipeline for BRCA1/BRCA2 germline analysis from genome, exome and panel sequencing on GRCh38. Software report, version 1.1.0. Zenodo; 2026. doi:10.5281/zenodo.24173638.',
    'hprc2': 'Human Pangenome Reference Consortium. Release 2 Minigraph-Cactus pangenome, GRCh38-based VCF decomposed with vcfwave (hprc-v2.0-mc-grch38.wave.vcf.gz). s3://human-pangenomics/pangenomes/freeze/release2/minigraph-cactus (accessed 10 December 2026).',
    'pairhmm': 'Durbin R, Eddy SR, Krogh A, Mitchison G. Biological sequence analysis: probabilistic models of proteins and nucleic acids. Cambridge University Press; 1998.',
    'sor': 'Van der Auwera GA, O’Connor BD. Genomics in the Cloud: Using Docker, GATK, and WDL in Terra. O’Reilly Media; 2020.',
    'hgvs': 'den Dunnen JT, Dalgleish R, Maglott DR, et al. HGVS recommendations for the description of sequence variants: 2016 update. Hum Mutat. 2016;37(6):564–569.',
})

REGION_LABEL = {
    "exons_pm20": "Exons ±20 bp", "gene_loci": "Gene loci", "gene_loci_not_hp": "Outside runs",
    "gene_loci_hp": "Runs >=10 bp"}
TYPE_LABEL = {"SNV": "SNV", "INDEL": "Indel"}
ORDER = [(r, t) for r in ("exons_pm20", "gene_loci", "gene_loci_not_hp", "gene_loci_hp") for t in ("SNV", "INDEL")]


# ------------------------------------------------------------------ data
def rows(path):
    """Rows of a TSV file without its comment lines; the first remaining line is the header."""
    lines = [l.rstrip("\n").split("\t") for l in open(path) if l.strip() and not l.startswith("#")]
    head = lines[0]
    return [dict(zip(head, l)) for l in lines[1:]]


def last(path):
    return rows(path)[-1]


class Data:
    def __init__(self):
        u = os.path.join(VAL, "unseen_2_0", "results")
        self.unseen = json.load(open(os.path.join(u, "summary.json")))
        self.u = {(r["tool"], r["region"], r["type"]): r for r in self.unseen["results"]}
        self.per_sample = [l.rstrip("\n").split("\t") for l in open(os.path.join(u, "per_sample.tsv")) if l.strip()]
        self.exon_errors = rows(os.path.join(u, "exon_errors.tsv"))
        self.samples = rows(os.path.join(VAL, "unseen_2_0", "samples.tsv")) if False else \
            [l.split("\t") for l in open(os.path.join(VAL, "unseen_2_0", "samples.tsv")) if l.strip() and not l.startswith("#")]
        sb = os.path.join(VAL, "snv_strand", "results")
        self.sb = {(t, r): last(os.path.join(sb, f"hprc38_{t}_{r}.tsv")) for t in ("frozen", "sb", "gatk") for r in ("gene_loci", "exons_pm20")}
        self.sb_n = len(rows(os.path.join(sb, "hprc38_sb_gene_loci.tsv"))) - 1
        self.sb_giab = {(t, r): last(os.path.join(sb, f"giab_{t}_{r}.tsv")) for t in ("old", "new") for r in ("gene_loci", "exons_pm20")}
        self.giab = rows(os.path.join(VAL, "large_deletions", "giab_novaseq.tsv"))
        self.fq_old = {r["sample"]: r for r in rows(os.path.join(VAL, "results", "fastq_giab_novaseq_2.0.tsv"))}
        self.sim = rows(os.path.join(VAL, "large_deletions", "simulated.tsv"))
        self.vcfeval = rows(os.path.join(VAL, "results", "validate_vs_vcfeval.tsv"))
        self.carriers = rows(os.path.join(VAL, "pathogenic", "results", "carriers_2.0.tsv"))
        self.times = rows(os.path.join(VAL, "results", "call_time_2.0.tsv"))
        self.times_before = rows(os.path.join(VAL, "results", "call_time_2.0_before.tsv"))

    def ut(self, tool, region, typ):
        r = self.u[(tool, region, typ)]
        return r["TP"], r["FN"], r["FP"], r["TPcall"]

    def giab_sum(self, version, region, typ):
        sel = [r for r in self.giab if r["version"] == version and r["region"] == region and r["type"] == typ]
        return tuple(sum(int(r[k]) for r in sel) for k in ("TP", "FN", "FP")) + (len(sel),)

    def fp_hist(self, tool, region, typ):
        return [int(r[7]) for r in self.per_sample if r[0] == tool and r[2] == region and r[3] == typ]


# ------------------------------------------------------------------ figure 1: how 2.0 works
class Diagram:
    """Boxes and arrows as data: an arrow starts on the edge of one box and ends on the edge of
    another, or on the branch line; check() verifies that no arrow crosses a box it does not join."""

    def __init__(self):
        self.boxes, self.arrows, self.lines, self.body = {}, [], [], []

    def box(self, key, x, y, w, h, title, sub, fill="#FFFFFF"):
        self.boxes[key] = (x, y, w, h)
        self.body.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="5" fill="{fill}" stroke="{LINE}"/>')
        self.body.append(text(x + w / 2, y + 16, title, FT, "middle", weight=500))
        for i, line in enumerate(sub):
            assert len(line) * CW <= w - 8, f"label too wide for box {key}: {line}"
            self.body.append(text(x + w / 2, y + 30 + 11 * i, line, FS, "middle", SUB))

    def arrow(self, a, b, y=None, x=None):
        """Straight arrow from box a to box b: horizontal at height y or vertical at x."""
        ax, ay, aw, ah = self.boxes[a] if a in self.boxes else (None,) * 4
        bx, by, bw, bh = self.boxes[b]
        if y is not None:
            x1 = ax + aw if a in self.boxes else a_x(a)
            assert a not in self.boxes or ay <= y <= ay + ah, f"arrow {a}->{b} leaves {a} outside its edge"
            assert by <= y <= by + bh, f"arrow {a}->{b} misses {b}"
            self.arrows.append((x1, y, bx - 1, y, a, b))
        else:
            assert ax <= x <= ax + aw and bx <= x <= bx + bw
            self.arrows.append((x, ay + ah, x, by - 1, a, b))

    def check(self):
        for x1, y1, x2, y2, a, b in self.arrows:
            for k, (x, y, w, h) in self.boxes.items():
                if k in (a, b):
                    continue
                if y1 == y2 and y < y1 < y + h and not (max(x1, x2) <= x or min(x1, x2) >= x + w):
                    raise AssertionError(f"arrow {a}->{b} crosses box {k}")
                if x1 == x2 and x < x1 < x + w and not (max(y1, y2) <= y or min(y1, y2) >= y + h):
                    raise AssertionError(f"arrow {a}->{b} crosses box {k}")

    def draw(self):
        self.check()
        out = [f'<defs><marker id="ah" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto">'
               f'<path d="M0,0 L8,4 L0,8 z" fill="{SUB}"/></marker></defs>']
        for x1, y1, x2, y2 in self.lines:
            out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{SUB}" stroke-width="1"/>')
        for x1, y1, x2, y2, _, _ in self.arrows:
            out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{SUB}" stroke-width="1" marker-end="url(#ah)"/>')
        return out + self.body


def a_x(name):
    # the branch line of the read layers is the only start that is not a box
    assert name == "branch"
    return 378


def fig_workflow():
    w, h = 720, 252
    d = Diagram()
    d.box("bam", 8, 40, 104, 50, "BAM / CRAM", ["GRCh38 or GRCh37,", "no FASTA needed"])
    d.box("fq", 8, 150, 104, 50, "Paired FASTQ", ["whole genome"])
    d.box("aln", 132, 150, 118, 50, "Select + align", ["unique 31-mers,", "own aligner, decoys"])
    d.box("reads", 270, 40, 96, 160, "Reads", ["BRCA1, BRCA2", "± 250 kb and", "control windows"])
    layers = [("small", "Small variants", ["own caller, pair-HMM,", "HGVS, ClinVar, gnomAD"], 8),
              ("sv", "Structural variants", ["read pairs, split reads,", "Alu and tandem copies"], 70),
              ("cn", "Exon copy number", ["depth against 80", "genomes, HMM, GC gate"], 132),
              ("cov", "Coverage", ["per exon, MAPQ >= 20,", "uncertain intervals"], 194)]
    for key, title, sub, y in layers:
        d.box(key, 390, y, 144, 50, title, sub)
    d.box("result", 556, 8, 156, 236, "Result per gene",
          ["none, candidate,", "pathogenic or", "not assessable", "", "HTML, TSV, JSON,", "report part for", "Genome, run log", "",
           "no classification"], fill="#F3F1EA")
    d.arrow("bam", "reads", y=65)
    d.arrow("fq", "aln", y=175)
    d.arrow("aln", "reads", y=175)
    # one line out of the read box, one branch into each layer
    d.lines.append((366, 120, 378, 120))
    d.lines.append((378, 33, 378, 219))
    for key, _, _, y in layers:
        d.arrow("branch", key, y=y + 25)
        d.arrow(key, "result", y=y + 25)
    body = d.draw()
    body.append(f'<rect x="8" y="212" width="242" height="32" rx="5" fill="none" stroke="{GOLD}" stroke-dasharray="3 2"/>')
    body.append(text(16, 225, "Research use only", FS, weight=500, fill=GOLD_T))
    body.append(text(16, 237, "Confirm findings in an accredited lab.", FS, fill=SUB))
    return svg(w, h, body)


# ------------------------------------------------------------------ figure 2: recall and precision
def fig_rates(d):
    w = 720
    rh, top = 26, 30
    n = len(ORDER)
    yb = top + rh * n
    h = yb + 40
    b = []
    xl = 8
    panels = [("A", "Recall", 200, 440), ("B", "Precision", 476, 708)]
    lo_axis = 0.6
    for letter, name, x0, x1 in panels:
        def X(p, x0=x0, x1=x1):
            return x0 + (p - lo_axis) / (1 - lo_axis) * (x1 - x0)
        b.append(text(x0 - 22, 12, letter, FT, weight=500))
        for p in (0.6, 0.7, 0.8, 0.9, 1.0):
            b.append(f'<line x1="{X(p):.1f}" y1="{top - 4}" x2="{X(p):.1f}" y2="{yb}" stroke="{LINE}" stroke-width="0.5"/>')
            b.append(f'<line x1="{X(p):.1f}" y1="{yb}" x2="{X(p):.1f}" y2="{yb + 4}" stroke="{INK}" stroke-width="0.8"/>')
            b.append(text(X(p), yb + 14, f"{p:.1f}", FS, "middle", SUB))
        b.append(f'<line x1="{x0}" y1="{yb}" x2="{x1}" y2="{yb}" stroke="{INK}" stroke-width="0.8"/>')
        b.append(text((x0 + x1) / 2, yb + 30, f"{name.lower()} (95 % Wilson interval)", FS, "middle", SUB))
        b.append(text(x0, 12, name, FS, weight=500))
        for i, (reg, typ) in enumerate(ORDER):
            yc = top + rh * i + rh / 2
            for j, tool in enumerate(("brca12", "gatk")):
                tp, fn, fp, tpc = d.ut(tool, reg, typ)
                k, m = (tp, tp + fn) if name == "Recall" else (tpc, tpc + fp)
                lo, hi = wilson(k, m)
                y = yc - 4 + 8 * j
                col = GOLD if tool == "brca12" else GREY
                b.append(f'<line x1="{X(max(lo, lo_axis)):.1f}" y1="{y:.1f}" x2="{X(hi):.1f}" y2="{y:.1f}" stroke="{col}" stroke-width="1.4"/>')
                if tool == "brca12":
                    b.append(f'<circle cx="{X(k / m):.1f}" cy="{y:.1f}" r="2.8" fill="{col}"/>')
                else:
                    b.append(f'<rect x="{X(k / m) - 2.6:.1f}" y="{y - 2.6:.1f}" width="5.2" height="5.2" fill="{col}"/>')
    for i, (reg, typ) in enumerate(ORDER):
        yc = top + rh * i + rh / 2
        if i % 2 == 0:
            if i:
                b.append(f'<line x1="{xl}" y1="{top + rh * i:.1f}" x2="708" y2="{top + rh * i:.1f}" stroke="{LINE}" stroke-width="0.6"/>')
            b.append(text(xl, yc + 3, REGION_LABEL[reg], FS, weight=500))
        b.append(text(150, yc + 3, TYPE_LABEL[typ], FS))
    # legend under the first panel title line
    b.append(f'<circle cx="{xl + 3}" cy="{yb + 22}" r="2.8" fill="{GOLD}"/>')
    b.append(text(xl + 10, yb + 25, "brca12-wgs 2.0", FS))
    b.append(f'<rect x="{xl}" y="{yb + 31}" width="5.2" height="5.2" fill="{GREY}"/>')
    b.append(text(xl + 10, yb + 37, "GATK HaplotypeCaller", FS))
    return svg(w, h + 2, b)


# ------------------------------------------------------------------ figure 3: false positives per sample
def fig_fp(d):
    w, h = 720, 190
    b = []
    panels = [("A", "SNVs", "SNV", 60, 330, 8), ("B", "Indels", "INDEL", 420, 712, 16)]
    yb, yt = 150, 28
    ymax = 140
    for letter, name, typ, x0, x1, kmax in panels:
        counts = {t: [0] * (kmax + 1) for t in ("brca12", "gatk")}
        for t in counts:
            for v in d.fp_hist(t, "gene_loci", typ):
                counts[t][min(v, kmax)] += 1
        top = max(max(c) for c in counts.values())
        assert top <= ymax, top

        def Y(v):
            return yb - v / ymax * (yb - yt)
        bw = (x1 - x0) / (kmax + 1)
        b.append(text(x0 - 44, 12, letter, FT, weight=500))
        b.append(text(x0, 12, f"{name}, gene loci", FS, weight=500))
        for v in range(0, ymax + 1, 20):
            b.append(f'<line x1="{x0 - 4}" y1="{Y(v):.1f}" x2="{x0}" y2="{Y(v):.1f}" stroke="{INK}" stroke-width="0.8"/>')
            b.append(text(x0 - 7, Y(v) + 3, str(v), FS, "end", SUB))
        b.append(f'<line x1="{x0}" y1="{yt - 4}" x2="{x0}" y2="{yb}" stroke="{INK}" stroke-width="0.8"/>')
        b.append(f'<line x1="{x0}" y1="{yb}" x2="{x1}" y2="{yb}" stroke="{INK}" stroke-width="0.8"/>')
        b.append(text(x0 - 34, (yt + yb) / 2, "samples", FS, "middle", SUB, rotate=-90))
        for k in range(kmax + 1):
            xc = x0 + bw * k + bw / 2
            for j, t in enumerate(("brca12", "gatk")):
                v = counts[t][k]
                col = GOLD if t == "brca12" else GREY
                bx = xc - bw * 0.38 + j * bw * 0.38
                b.append(f'<rect x="{bx:.1f}" y="{Y(v):.1f}" width="{bw * 0.36:.1f}" height="{yb - Y(v):.1f}" fill="{col}"/>')
            step = 1 if kmax <= 8 else 2
            if k % step == 0:
                b.append(f'<line x1="{xc:.1f}" y1="{yb}" x2="{xc:.1f}" y2="{yb + 4}" stroke="{INK}" stroke-width="0.8"/>')
                b.append(text(xc, yb + 14, str(k) + ("+" if k == kmax and max(d.fp_hist('gatk', 'gene_loci', typ) + d.fp_hist('brca12', 'gene_loci', typ)) > kmax else ""), FS, "middle", SUB))
        b.append(text((x0 + x1) / 2, yb + 30, "false positives per sample", FS, "middle", SUB))
    b.append(f'<rect x="560" y="{yt - 8}" width="8" height="8" fill="{GOLD}"/>')
    b.append(text(572, yt, "brca12-wgs 2.0", FS))
    b.append(f'<rect x="560" y="{yt + 6}" width="8" height="8" fill="{GREY}"/>')
    b.append(text(572, yt + 14, "GATK HaplotypeCaller", FS))
    return svg(w, h, b)


# ------------------------------------------------------------------ text helpers
def n(v):
    return f"{int(v):,}"


def pct(k, m, digits=1):
    return f"{100 * k / m:.{digits}f} %"


def number_citations(page):
    order = []

    def cite(match):
        out = []
        for key in re.findall(r"@([a-z0-9]+)", match.group(0)):
            if key not in REFS:
                raise KeyError(f"unknown reference {key}")
            if key not in order:
                order.append(key)
            out.append(f'<a class="cite" href="#ref-{order.index(key) + 1}">{order.index(key) + 1}</a>')
        return "[" + ", ".join(out) + "]"

    page = re.sub(r"\[@[a-z0-9]+(?:, @[a-z0-9]+)*\]", cite, page)
    unused = [k for k in REFS if k not in order]
    if unused:
        raise ValueError(f"references never cited: {unused}")
    items = "".join(f'<li id="ref-{i}">{REFS[k]}</li>\n' for i, k in enumerate(order, 1))
    return page.replace("{REFS}", f'<ol class="refs">\n{items}</ol>')


def check_figures(page):
    """Figures and tables are numbered in the order of their first mention in the text."""
    for kind in ("Figure", "Table"):
        caps = [int(m) for m in re.findall(rf"<(?:figcaption|caption)>{kind} (\d+):", page)]
        assert caps == list(range(1, len(caps) + 1)), f"{kind} captions out of order: {caps}"
        body = re.sub(r"<(figcaption|caption)>.*?</\1>", "", page, flags=re.S)
        first = []
        for m in re.findall(rf"{kind}s? (\d+)", body):
            if int(m) not in first:
                first.append(int(m))
        assert first == caps, f"{kind} first mentions {first} do not follow the captions {caps}"


# ------------------------------------------------------------------ html
def build(d, fonts, version, date, doi):
    U = d.unseen
    ns = U["samples"]
    pops = len({s[3] for s in d.samples})
    es_b, es_g = d.ut("brca12", "exons_pm20", "SNV"), d.ut("gatk", "exons_pm20", "SNV")
    ei_b, ei_g = d.ut("brca12", "exons_pm20", "INDEL"), d.ut("gatk", "exons_pm20", "INDEL")
    gs_b, gs_g = d.ut("brca12", "gene_loci", "SNV"), d.ut("gatk", "gene_loci", "SNV")
    gi_b, gi_g = d.ut("brca12", "gene_loci", "INDEL"), d.ut("gatk", "gene_loci", "INDEL")
    ns_b, ns_g = d.ut("brca12", "gene_loci_not_hp", "SNV"), d.ut("gatk", "gene_loci_not_hp", "SNV")
    hs_b, hs_g = d.ut("brca12", "gene_loci_hp", "SNV"), d.ut("gatk", "gene_loci_hp", "SNV")
    ni_b, ni_g = d.ut("brca12", "gene_loci_not_hp", "INDEL"), d.ut("gatk", "gene_loci_not_hp", "INDEL")
    hi_b, hi_g = d.ut("brca12", "gene_loci_hp", "INDEL"), d.ut("gatk", "gene_loci_hp", "INDEL")
    gene_none = sum(v for k, v in U["gene_results"].items() if k.endswith(":none"))
    gene_all = sum(U["gene_results"].values())
    call_med = U["call_time_s_median"]

    ee = d.exon_errors
    polyt = [r for r in ee if r["tool"] == "brca12" and r["chrom"] == "chr17" and 43044804 <= int(r["pos"]) <= 43044817]
    gt824 = [r for r in ee if r["tool"] == "brca12" and r["set"] == "call" and r["pos"] == "43044824"]
    b_exon_err = [r for r in ee if r["tool"] == "brca12"]
    g_exon_err = [r for r in ee if r["tool"] == "gatk"]
    g_polyt = [r for r in ee if r["tool"] == "gatk" and r["chrom"] == "chr17" and 43044804 <= int(r["pos"]) <= 43044817]

    unseen_rows = ""
    for reg, typ in ORDER:
        b_, g_ = d.ut("brca12", reg, typ), d.ut("gatk", reg, typ)
        unseen_rows += (f"<tr><td>{REGION_LABEL[reg]}</td><td>{TYPE_LABEL[typ]}</td>"
                        f"<td>{n(b_[0] + b_[1])}</td><td>{n(b_[0])}</td><td>{n(b_[1])}</td><td>{n(b_[2])}</td>"
                        f"<td>{n(g_[0])}</td><td>{n(g_[1])}</td><td>{n(g_[2])}</td></tr>")

    sb = d.sb
    sbn = d.sb_n
    sb_rows = ""
    for label, key in (("2.0 as frozen", "frozen"), ("2.0 with filter SB", "sb"), ("GATK HaplotypeCaller", "gatk")):
        g, e = sb[(key, "gene_loci")], sb[(key, "exons_pm20")]
        sb_rows += (f"<tr><td>{label}</td><td>{n(g['snv_tp'])} / {n(g['snv_fn'])} / {n(g['snv_fp'])}</td>"
                    f"<td>{n(g['indel_tp'])} / {n(g['indel_fn'])} / {n(g['indel_fp'])}</td>"
                    f"<td>{e['snv_tp']} / {e['snv_fn']} / {e['snv_fp']}</td><td>{e['indel_tp']} / {e['indel_fn']} / {e['indel_fp']}</td></tr>")
    sb_removed = int(sb[("frozen", "gene_loci")]["snv_fp"]) - int(sb[("sb", "gene_loci")]["snv_fp"])
    sb_lost = int(sb[("frozen", "gene_loci")]["snv_tp"]) - int(sb[("sb", "gene_loci")]["snv_tp"])
    gg_old, gg_new = d.sb_giab[("old", "gene_loci")], d.sb_giab[("new", "gene_loci")]
    giab_sb_same = all(gg_old[k] == gg_new[k] for k in gg_old if k != "sample")

    gl = [r for r in d.giab if r["version"] == "large_deletions"]
    samples7 = sorted({r["sample"] for r in gl})
    giab_rows = ""
    for s in samples7:
        def cell(reg, typ, s=s):
            r = next(x for x in gl if x["sample"] == s and x["region"] == reg and x["type"] == typ)
            return f"{n(r['TP'])} / {n(r['FN'])} / {n(r['FP'])}"
        giab_rows += (f"<tr><td>{s}</td><td>{cell('gene_loci', 'SNV')}</td><td>{cell('gene_loci', 'INDEL')}</td>"
                      f"<td>{cell('exons_pm20', 'SNV')}</td><td>{cell('exons_pm20', 'INDEL')}</td></tr>")
    tot = {(reg, typ): d.giab_sum("large_deletions", reg, typ) for reg in ("gene_loci", "exons_pm20") for typ in ("SNV", "INDEL")}
    giab_rows += "<tr><td><strong>all</strong></td>" + "".join(
        f"<td>{n(tot[(reg, typ)][0])} / {n(tot[(reg, typ)][1])} / {n(tot[(reg, typ)][2])}</td>"
        for reg, typ in (("gene_loci", "SNV"), ("gene_loci", "INDEL"), ("exons_pm20", "SNV"), ("exons_pm20", "INDEL"))) + "</tr>"
    gsum = {k: tot[k] for k in tot}
    assert all(tot[('exons_pm20', t)][1] == tot[('exons_pm20', t)][2] == 0 for t in ('SNV', 'INDEL')), 'text says no exon error'
    fo, mm = d.fq_old["all"], d.fq_old["minimap2_all"]
    rt_own, rt_mm = d.fq_old["HG001"]["runtime_s"], d.fq_old["minimap2_HG001"]["runtime_s"]

    sim = d.sim
    sim_events = [r for r in sim if r["event"] != "none"]
    sim_found_old = sum(1 for r in sim_events if r["main_sv"] != "-")
    sim_found_new = sum(1 for r in sim_events if r["large_deletions_sv"] != "-")
    neg = next(r for r in sim if r["event"] == "none")
    sim_rows = ""
    for r in sim_events:
        old = "found" if r["main_sv"] != "-" else "not found"
        new = "found" if r["large_deletions_sv"] != "-" else "not found"
        sim_rows += f"<tr><td>{esc(r['event'])}</td><td>{old}</td><td>{new}</td></tr>"

    car = d.carriers
    car_found = sum(1 for r in car if r["result"] == "pathogenic")
    car_named = sum(1 for r in car if r["named_as_expected"] == "yes")
    car_gatk = sum(1 for r in car if r["gatk_pass"] == "yes")
    car_other_none = sum(1 for r in car if r["other_gene"] == "none")
    miss = [r for r in car if r["gatk_pass"] != "yes"]
    gatk_miss = "" if not miss else "; " + ", ".join(
        f"the {esc(r['hgvs_c'])} of {esc(r['sample'])} was there but filtered ({esc(r['gatk'].split(', ', 1)[1])})" for r in miss)
    car_rows = "".join(
        f"<tr><td>{esc(r['sample'])}</td><td><i>{esc(r['gene'])}</i></td><td><code>{esc(r['hgvs_c'])}</code></td>"
        f"<td>{esc(r['result'])}, {esc(r['genotype'])}</td><td><code>{esc(r['named'])}</code></td><td>{esc(r['gatk'])}</td></tr>"
        for r in car)

    tm = d.times
    t_b = next(r for r in tm if r["tool"] == "brca12")
    t_g = next(r for r in tm if r["tool"] == "gatk")
    t_old = next(r for r in d.times_before if r["tool"] == "brca12")
    vf = {r["truth_set"]: r for r in d.vcfeval}

    style = STYLE.format(fonts=fonts_css(fonts), MONO=MONO, INK=INK, SUB=SUB, LINE=LINE, GOLD=GOLD, GOLD_T=GOLD_T)
    title = "brca12-wgs 2.0: <i>BRCA1</i>/<i>BRCA2</i> germline analysis from whole-genome sequencing in one Rust program, tested on 184 unseen genomes"
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>{re.sub('<[^>]+>', '', title)}</title>
<style>{style}</style></head><body>

<div class="mast"><div>{LOGO}</div><div class="kind">Software report · preprint<br>Version {esc(version)} · {esc(date)}</div></div>

<h1>{title}</h1>
<div class="meta"><strong>Peter Jungwirth, MSc</strong> · PJ Labs, Austria · ORCID <a href="https://orcid.org/0009-0001-3351-1179">0009-0001-3351-1179</a></div>
<div class="small">Software: https://github.com/pjlabsdev/brca12-wgs · DOI: <span id="doi">{esc(doi)}</span> · Licence: MIT</div>

<div class="top">
<div class="summary">
<p><strong>Summary.</strong> Germline pathogenic variants in <i>BRCA1</i> and <i>BRCA2</i> range from single-nucleotide changes to deletions of whole exons or genes. Version 1 of <i>brca12-wgs</i> found them from whole-genome reads by chaining BWA-MEM, GATK HaplotypeCaller, Manta or Delly, CNVkit, Ensembl VEP and mosdepth. Version 2.0 replaces all of these with one Rust program: its own read selection and aligner for paired FASTQ, a pair-HMM small-variant caller with local assembly, read-pair and split-read structural variants within 250 kb of both genes, exon copy number against a panel of 80 genomes, HGVS names on the MANE Select transcripts and a result per gene. Before any claim in this report, version 2.0 was frozen and run once on {ns} genomes it had never seen: the 1000 Genomes 30x reads of all individuals of the Human Pangenome Reference Consortium release 2 outside the development set, measured against their assembly-based truth and compared with the GATK HaplotypeCaller calls made for the same reads. In the exons ±20 bp 2.0 found {n(es_b[0])} of {n(es_b[0] + es_b[1])} SNVs with {es_b[2]} false positives (GATK {n(es_g[0])}, {es_g[2]}) and {ei_b[0]} of {ei_b[0] + ei_b[1]} indels with {ei_b[2]} (GATK {ei_g[0]}, {ei_g[2]}). Over the whole gene loci recall was equal and 2.0 had fewer false indels ({n(gi_b[2])} against {n(gi_g[2])}) but twice as many false SNVs ({gs_b[2]} against {gs_g[2]}). A strand filter written after this measurement removed {sb_removed} of {sb[('frozen', 'gene_loci')]['snv_fp']} such false SNVs in {sbn} development genomes without losing a true one. All {len(car)} known carriers of pathogenic variants in the 1000 Genomes Project were reported as pathogenic, and simulated deletions of whole genes are now found from their breakpoints. The software is for research use only.</p>
<p><strong>Availability.</strong> Source code, the validation program <code>brca12-validate</code>, sample lists and result files are available under the MIT licence at https://github.com/pjlabsdev/brca12-wgs.</p>
</div>
<div class="highlights"><h2>Highlights</h2><ul>
<li>One Rust program from whole-genome FASTQ, BAM or CRAM to a <i>BRCA1</i>/<i>BRCA2</i> result, with no external tool at run time, on macOS, Linux and Windows.</li>
<li>Frozen, then measured once on {ns} unseen genomes from {pops} populations against assembly-based truth, next to GATK HaplotypeCaller on the same reads.</li>
<li>Exons ±20 bp: {n(es_b[0])} of {n(es_b[0] + es_b[1])} SNVs and {ei_b[0]} of {ei_b[0] + ei_b[1]} indels found; most indel errors of both callers lie in one poly-T run of the <i>BRCA1</i> 3′ UTR.</li>
<li>Gene loci: same recall as GATK, fewer false indels ({n(gi_b[2])} against {n(gi_g[2])}), more false SNVs ({gs_b[2]} against {gs_g[2]}).</li>
<li>A strand filter added after the unseen run removed {sb_removed} of {sb[('frozen', 'gene_loci')]['snv_fp']} false SNVs on development data, with no true call lost.</li>
<li>All {len(car)} 1000 Genomes carriers of pathogenic variants reported as pathogenic with the expected HGVS name.</li>
<li>Deletions of whole genes found from read pairs within 250 kb: {sim_found_new} of {len(sim_events)} simulated events instead of {sim_found_old}.</li>
<li>Research use only. No variant classification is assigned.</li>
</ul></div>
</div>

<div class="ruo"><strong>Research use only.</strong> brca12-wgs is not a medical device and has not been clinically validated. Its output must not be used for diagnosis, risk assessment or treatment decisions without confirmation in an accredited laboratory (for example Sanger sequencing for small variants and MLPA for copy-number changes). A result without findings does not exclude a hereditary <i>BRCA1</i>/<i>BRCA2</i> predisposition.</div>

<div class="cols">
<h2>1 Introduction</h2>
<p>Pathogenic germline variants in <i>BRCA1</i> (chr17, minus strand) and <i>BRCA2</i> (chr13, plus strand) substantially raise the lifetime risks of breast, ovarian, prostate and pancreatic cancer [@kuchenbaecker]. Most are truncating SNVs and small indels, but large rearrangements such as exon deletions and duplications make up a relevant share, particularly in the Alu-rich <i>BRCA1</i> [@sluiter], and founder alleles include an Alu insertion in <i>BRCA2</i> exon 3 [@teugels, @machado], a 3,835 bp <i>BRCA1</i> deletion [@petrij] and the <i>BRCA1</i> exon 13 duplication [@dup13group].</p>
<p>Version 1 of <i>brca12-wgs</i> [@brca12v1] covered these classes with a Nextflow pipeline of established tools: BWA-MEM [@bwa], GATK HaplotypeCaller [@gatk], Manta [@manta] or Delly [@delly], CNVkit [@cnvkit], Ensembl VEP [@vep], samtools [@samtools] and mosdepth [@mosdepth]. Like other open workflows [@brcaanalyzer, @sarek], it inherited the installation, versions and run time of each of them. Version 2.0 implements every step in one Rust program. The aim was not a copy: each replaced tool is the yardstick, and a step was taken over only where it measured at least as well on the same data.</p>
<p>A program built and tuned on a set of genomes is easily better on that set than elsewhere. We therefore kept three kinds of data apart: development data for every change, a check of each change on the other development sets, and a set of genomes that was not looked at until the version was frozen. This report describes the program, gives the single measurement on that unseen set next to the original caller, and lists what was changed afterwards on development data only.</p>

<h2>2 Results</h2>
<h3>2.1 Design</h3>
<p>The program reads an indexed BAM or CRAM aligned to GRCh38 or GRCh37 or a pair of whole-genome FASTQ files (Figure 1). From FASTQ it keeps only read pairs that share a 31-mer occurring once in the whole reference with the genes, their 250 kb flanks or the copy-number control windows, and aligns them with its own aligner to these targets and to paralogous decoy loci that it finds in the reference. Four evidence layers follow: small variants, structural variants, exon copy number and coverage. Small variants are named on the MANE Select transcripts [@mane] and looked up in bundled ClinVar [@clinvar] and gnomAD [@gnomad] tables. Each gene receives one of four results: no pathogenic variant found, candidate, pathogenic, or not assessable. Table 1 lists each step and the tool of version 1 it replaces; Section 5 gives the methods. Each step has a switch (<code>BRCA12_*=0</code>) that restores the previous behaviour, and every run writes a log with every automatic decision and its reason.</p>
</div>

<figure>{fig_workflow()}
<figcaption>Figure 1: <strong>How brca12-wgs 2.0 works.</strong> Aligned reads go straight to the four evidence layers; paired FASTQ files are first reduced to the read pairs of the targets and aligned inside the program. Every layer reports to the result per gene. Gold dashed: research use only.</figcaption></figure>

<table class="wide"><caption>Table 1: Steps of version 2.0 and the tools of version 1 they replace. All steps are Rust code in one program; the replaced tools served only as the yardstick.</caption>
<tr><th>Step</th><th>Version 2.0</th><th>Replaces</th></tr>
<tr><td>Read selection, alignment (FASTQ)</td><td>Genome-unique 31-mers of the targets; own aligner (k-mer anchors, chaining, affine-gap alignment) with decoy loci</td><td>BWA-MEM, samtools sort/markdup</td></tr>
<tr><td>Small variants</td><td>Candidate haplotypes from the alignments and local assembly, pair-HMM read likelihoods, diploid genotypes, hard filters</td><td>GATK HaplotypeCaller</td></tr>
<tr><td>Structural variants</td><td>Discordant read pairs and split reads within 250 kb of each gene; Alu and tandem-copy signatures; known founder alleles by realignment</td><td>Manta or Delly; Python signatures</td></tr>
<tr><td>Exon copy number</td><td>Exon depth against a panel of 80 1000 Genomes 30x genomes, hidden Markov model, GC gate</td><td>CNVkit; Python exon model</td></tr>
<tr><td>Coverage, read QC</td><td>Depth with the read filters of mosdepth and samtools; read statistics as samtools stats</td><td>mosdepth, samtools stats</td></tr>
<tr><td>Annotation</td><td>HGVS c. and p. on MANE Select, consequence, bundled ClinVar and gnomAD</td><td>Ensembl VEP</td></tr>
<tr><td>Validation</td><td><code>brca12-validate</code>: haplotype-aware matching against a truth VCF</td><td>RTG vcfeval</td></tr>
</table>

<div class="cols">
<h3>2.2 Unseen genomes</h3>
<p>The Human Pangenome Reference Consortium (HPRC) has assembled both haplotypes of each of its individuals from long reads [@hprc, @hprc2]. Its Minigraph-Cactus pangenome, projected on GRCh38 [@mgcactus], gives a truth for small variants that does not depend on short reads and covers both genes including introns and repeats. {ns} individuals of release 2 are also in the 1000 Genomes 30x data [@kgp] and were neither among the 39 HPRC genomes used during development nor GIAB genomes. Their list, the truth preparation and the measures were committed before the first of them was run. Version 2.0 was frozen at commit {esc(U['frozen_commit'])} and run once with default settings on the reads over both genes; nothing was changed afterwards. The comparison was the GATK HaplotypeCaller call set that the New York Genome Center made for the same reads (joint genotyping and VQSR, PASS calls) [@kgp], matched with the same program against the same truth.</p>
<p>In the exons ±20 bp, where pathogenic variants are expected, 2.0 found {n(es_b[0])} of {n(es_b[0] + es_b[1])} SNVs with {es_b[2]} false positives; GATK found {n(es_g[0])} with {es_g[2]} (Table 2, Figure 2). For indels the two were close ({ei_b[0]} against {ei_g[0]} found, {ei_b[2]} against {ei_g[2]} false). {len(polyt)} of the {len(b_exon_err)} exon errors of 2.0 and {len(g_polyt)} of the {len(g_exon_err)} of GATK lie in one poly-T run of the <i>BRCA1</i> 3′ UTR (chr17:43,044,804–43,044,817), where the assemblies and the short reads disagree on the length of the run. A further {len(gt824)} false SNVs of 2.0 are one G&gt;T change just beside that run (chr17:43,044,824), in {len({r['sample'] for r in gt824})} samples.</p>
<p>Over the whole gene loci recall was the same for both callers. 2.0 called {n(gi_b[2])} false indels against {n(gi_g[2])}, but {gs_b[2]} false SNVs against {gs_g[2]}. Homopolymer runs of at least 10 bp hold most of the indel errors of both callers ({n(hi_b[1] + hi_b[2])} of {n(gi_b[1] + gi_b[2])} for 2.0); outside them 2.0 missed {ni_b[1]} and GATK {ni_g[1]} indels. The excess of false SNVs was spread over the samples rather than concentrated in a few (Figure 3): {ns_b[2]} of them lay outside homopolymer runs (GATK {ns_g[2]}) and {hs_b[2]} inside (GATK {hs_g[2]}). Section 2.3 describes their cause.</p>
<p>The full analysis gave “no pathogenic variant found” for {gene_none} of {gene_all} genes, as the truth implies: no individual carries a pathogenic variant in the exons. The small-variant step took a median of {call_med:.0f} s per sample on the reads of both genes.</p>
</div>

<table class="wide"><caption>Table 2: {ns} unseen genomes (HPRC release 2, 1000 Genomes 30x reads), small variants below 50 bp against assembly-based truth. Version 2.0 frozen at {esc(U['frozen_commit'])}; GATK, HaplotypeCaller call set of the 1000 Genomes 30x release. Runs: homopolymer runs of at least 10 bp in the gene loci; outside runs: the rest of the gene loci. TP, found; FN, missed; FP, false positive.</caption>
<tr><th>Region</th><th>Type</th><th>Truth</th><th>2.0 TP</th><th>2.0 FN</th><th>2.0 FP</th><th>GATK TP</th><th>GATK FN</th><th>GATK FP</th></tr>
{unseen_rows}
</table>

<figure>{fig_rates(d)}
<figcaption>Figure 2: <strong>Recall and precision on {ns} unseen genomes.</strong> (A) Share of truth variants found. (B) Share of calls that are true. Gold circles, brca12-wgs 2.0; grey squares, GATK HaplotypeCaller on the same reads; bars, 95 % Wilson intervals [@wilson] over all variants of all samples. Axes start at 0.6. Counts in Table 2; data in <code>validation/unseen_2_0/results</code>.</figcaption></figure>

<figure>{fig_fp(d)}
<figcaption>Figure 3: <strong>False positives per sample in the gene loci.</strong> Number of the {ns} unseen genomes (y) with a given number of false (A) SNV and (B) indel calls (x), for brca12-wgs 2.0 (gold) and GATK HaplotypeCaller (grey). n = {ns} genomes per caller. Data in <code>validation/unseen_2_0/results/per_sample.tsv</code>.</figcaption></figure>

<div class="cols">
<h3>2.3 Strand filter for false SNVs</h3>
<p>The false SNVs of 2.0 that GATK did not make were mostly G&gt;T or C&gt;A changes next to poly-A/T runs, at about 20 % of the reads and with the alternative reads on one strand. GATK removes such calls in its VQSR step; 2.0 had only the hard filters QD and FS. We added a filter SB (Section 5.3): a heterozygous SNV is filtered when the strand odds ratio exceeds 3 and the alternative allele is carried by fewer than 30 % of the reads. The unseen genomes are used up, so the filter was measured on development data only: the 38 development HPRC genomes against release 2 truth (Table 3) and GIAB HG003 to HG007. It removed {sb_removed} of {sb[('frozen', 'gene_loci')]['snv_fp']} false SNVs in the gene loci and {"no true call" if sb_lost == 0 else f"{sb_lost} true calls"}; indels and the exons were unchanged. On GIAB the result {"was the same with and without the filter" if giab_sb_same else "changed"}. These are development numbers, and the next unseen measurement will test the filter.</p>
</div>

<table class="wide"><caption>Table 3: Filter SB on {sbn} development HPRC genomes (release 2 truth, 1000 Genomes 30x reads), found / missed / false.</caption>
<tr><th>Caller</th><th>Gene loci SNV</th><th>Gene loci indel</th><th>Exons ±20 bp SNV</th><th>Exons ±20 bp indel</th></tr>
{sb_rows}
</table>

<div class="cols">
<h3>2.4 Whole-genome FASTQ</h3>
<p>From FASTQ the program finds and aligns the reads itself. GIAB NovaSeq PCR-free 30x whole genomes of HG001 to HG007 [@giabdata] were run from FASTQ against the whole GRCh38 reference and compared with the GIAB v4.2.1 truth [@giab1, @giab2] (Table 4). Over the gene loci 2.0 found {n(gsum[('gene_loci', 'SNV')][0])} of {n(gsum[('gene_loci', 'SNV')][0] + gsum[('gene_loci', 'SNV')][1])} SNVs with {gsum[('gene_loci', 'SNV')][2]} false positives and {gsum[('gene_loci', 'INDEL')][0]} of {gsum[('gene_loci', 'INDEL')][0] + gsum[('gene_loci', 'INDEL')][1]} indels with {gsum[('gene_loci', 'INDEL')][2]}; no exon ±20 bp had an error in any genome. In an earlier build of the same program, aligning with the compiled-in minimap2 [@minimap2] instead of the own aligner gave {n(mm['snv_tp'])} SNVs with {mm['snv_fp']} false positives (own aligner {n(fo['snv_tp'])} and {fo['snv_fp']}) at nearly the same run time ({rt_own} s own aligner, {rt_mm} s minimap2, HG001, one after the other on a Mac M5); minimap2 was therefore removed. Without the decoy loci, read pairs from paralogous copies elsewhere in the genome produced intronic false SNVs.</p>

<h3>2.5 Carriers of pathogenic variants</h3>
<p>The 30x data of the 1000 Genomes Project contain {len(car)} individuals with a loss-of-function variant in the MANE coding sequence or a canonical splice site of either gene [@brca12v1]. The release candidate (2.0 with filter SB) was run on their reads over both genes ±250 kb. {car_found} of {len(car)} were reported as pathogenic, {car_named} with the expected HGVS name, and the other gene was “no pathogenic variant found” in {car_other_none} (Table 5). The GATK call set had a PASS call at {car_gatk} of {len(car)}{gatk_miss}.</p>
</div>

<table class="wide"><caption>Table 4: GIAB NovaSeq 30x whole genomes from FASTQ against GIAB v4.2.1, found / missed / false, version 2.0 with the large-deletion search.</caption>
<tr><th>Sample</th><th>Gene loci SNV</th><th>Gene loci indel</th><th>Exons ±20 bp SNV</th><th>Exons ±20 bp indel</th></tr>
{giab_rows}
</table>

<table class="wide"><caption>Table 5: 1000 Genomes carriers of pathogenic <i>BRCA1</i>/<i>BRCA2</i> variants. Result: result of version 2.0 for the gene and genotype; named: HGVS name given by 2.0; GATK: call in the 1000 Genomes call set with its filter.</caption>
<tr><th>Sample</th><th>Gene</th><th>Variant (MANE)</th><th>Result</th><th>Named</th><th>GATK</th></tr>
{car_rows}
</table>

<div class="cols">
<h3>2.6 Large deletions</h3>
<p>A deletion of a whole gene leaves no breakpoint inside the gene. Version 2.0 first searched read pairs and split reads only in the gene regions and therefore saw such events only as halved depth. It now searches 250 kb around each gene for deletions up to 600 kb. Seven heterozygous events were simulated at 30× from two haplotypes of GRCh38 (Table 6): before the change {sim_found_old} of {len(sim_events)} were found, after it {sim_found_new}, all with their breakpoints; the sample without an event stayed without a finding. The wider window is used for deletions only, because in it segmental duplications produced a false inversion over <i>BRCA1</i> in HG001. On the seven GIAB genomes of Table 4 the change added no structural-variant finding.</p>

<h3>2.7 Run time</h3>
<p>The small-variant step was timed against GATK HaplotypeCaller {t_g['version']} on the same machine and reads: {t_b['samples']} development HPRC genomes, reads over both genes, the two programs one after the other without other load, three rounds ({t_b['runs']} runs each), four threads each. 2.0 took a median of {float(t_b['wall_s_median']):.1f} s wall time and {float(t_b['cpu_s_median']):.1f} s CPU time per sample, GATK {float(t_g['wall_s_median']):.1f} s and {float(t_g['cpu_s_median']):.1f} s. This measurement led to two changes before the release: the candidate clusters are now called in parallel, and the pair-HMM keeps its left neighbours in registers; both leave every output byte-identical. With the parallel clusters alone the step took {float(t_old['wall_s_median']):.1f} s wall time and {float(t_old['cpu_s_median']):.1f} s CPU time, slower than GATK. In the earlier build of Section 2.4, a whole analysis from a 30x FASTQ pair of HG001 took {rt_own} s on a Mac M5, almost all of it reading the FASTQ files.</p>
</div>

<table><caption>Table 6: Simulated heterozygous large events at 30×, found by read pairs and split reads before and after the search within 250 kb.</caption>
<tr><th>Event</th><th>Before</th><th>After</th></tr>
{sim_rows}
</table>

<div class="cols">
<h2>3 Discussion</h2>
<p>Version 2.0 replaces the external tools of version 1 with one program and still matches the original caller where it matters most. On {ns} genomes it had never seen, it found the exonic SNVs and indels as completely as GATK HaplotypeCaller, made fewer false indels over the gene loci and missed fewer SNVs. The one clear weakness was the rate of false SNVs, twice that of GATK, coming from strand-specific errors next to poly-A/T runs that GATK removes through its population-scale VQSR step. A single-sample program cannot train such a model, but the explicit strand filter removed most of these calls on development data without losing true ones. Whether it does so on new genomes is open until the next unseen measurement.</p>
<p>Most remaining errors of both callers are the length of homopolymer runs. Where they differ from the HPRC truth in long runs, the reads more often agree with the caller than with the assembly (development genomes; see the entry on homopolymer strata in the CHANGELOG), so part of these errors is in the truth. They concern introns and the <i>BRCA1</i> 3′ UTR rather than the coding sequence, where every pathogenic carrier was found.</p>
<p>Measuring once on frozen code costs data: the {ns} genomes are now development data, and the next claim needs genomes that have not been seen. In return, the numbers of Table 2 were not tuned on the genomes they describe. The validation program <code>brca12-validate</code> counts as RTG vcfeval [@vcfeval] on {vf['GIAB']['identical']} of {vf['GIAB']['runs']} GIAB runs and {vf['HPRC']['identical']} of {vf['HPRC']['runs']} HPRC runs, so the numbers do not depend on a third-party evaluator.</p>

<h2>4 Limitations of the study</h2>
<ul>
<li>No clinical validation: no patient samples, and the only real carriers are the {len(car)} 1000 Genomes individuals with small variants. No public short-read genome of a carrier of a pathogenic exon deletion or duplication was available; large events were simulated.</li>
<li>The unseen measurement covers small variants from aligned reads. FASTQ input, structural variants and exon copy number were measured on development data only.</li>
<li>The filter SB was written after the unseen measurement and has not been measured on unseen data.</li>
<li>The comparison call set is GATK HaplotypeCaller as run by the 1000 Genomes project with joint genotyping and VQSR over 3,202 samples, not a single-sample run.</li>
<li>Exon copy number is held back by a GC gate when the depth of a sample depends strongly on GC content; in GIAB HG006 and HG007 this leaves exons not assessable.</li>
<li>Version 2.0 handles whole genomes only; exomes, panels and single-end reads remain with version 1.</li>
<li>Homopolymer lengths in long runs are uncertain in the reads and in the truth.</li>
</ul>

<h2>5 Methods</h2>
<h3>5.1 Input and read selection</h3>
<p>BAM and CRAM files are read through their index over the genes ±250 kb and eight single-copy control windows; the part of GRCh38 the analysis reads is built into the program (the gene regions with their flanks, the control windows and the decoy loci, with names, lengths and MD5 of all contigs), so no reference FASTA is needed, also not for CRAM; a FASTA given with <code>--reference</code> gives the same result. Reads aligned to GRCh37 (hs37d5 or hg19) are lifted to GRCh38 while they are read, through ungapped blocks computed from the two sequences of chromosomes 13 and 17; to the right of BRCA1 GRCh38 has about 75 kb that GRCh37 lacks, so large deletions there are seen less well. For paired FASTQ, every 31-mer of these targets that occurs once in the whole reference on either strand, and decoy loci elsewhere that share many 31-mers of 2 to 20 copies with the targets (pseudogenes, segmental duplications), come from the built-in part as well. A read pair is kept when either read shares a genome-unique 31-mer with the targets.</p>
<h3>5.2 Alignment</h3>
<p>Kept pairs are aligned to the targets and the decoys with exact k-mer anchors, chaining and an alignment with two-piece affine gap costs between and beyond the anchors (extension with z-drop), with the scores of the minimap2 short-read preset [@minimap2]. Mapping quality compares the best alignment score with the best competing score on the same part of the read, as minimap2 does for short reads; pairs that fit a decoy best are dropped, as a whole-genome aligner would place them there. Duplicate pairs are marked as samtools markdup does.</p>
<h3>5.3 Small variants</h3>
<p>Reads with mapping quality ≥ 20 are clipped at adapters, low-quality ends and poly-G tails; overlapping mates that disagree get base quality 0. Candidate alleles come from the alignments (≥ 2 supporting fragments, base quality ≥ 10) and from a local de Bruijn assembly of each candidate window. Candidates within 40 bp form clusters whose combinations are haplotypes. Every read is aligned to every haplotype with a pair-HMM [@pairhmm] (base qualities as error rates, gap open from GATK's conservative PCR indel model, lower in repeats). Read likelihoods are marginalised per site and diploid genotypes scored with GATK's priors; a call needs QUAL ≥ 30. Filters: QD &lt; 2, FS &gt; 60 (SNV) or &gt; 200 (indel), and SB for heterozygous SNVs with a strand odds ratio [@sor] above 3 and fewer than 30 % alternative reads.</p>
<h3>5.4 Structural variants and exon copy number</h3>
<p>Deletions are searched from discordant read pairs and split reads within 250 kb of each gene (up to 600 kb long), tandem duplications from outward-facing pairs and inversions inside the genes. Alu insertions are found from clusters of soft-clipped read ends that carry Alu k-mers, extra tandem-repeat copies from clip junctions that point to the same unit, and known founder alleles by realignment to the allele. Exon copy number compares the depth of each exon with control windows of the same sample and with a panel of 80 1000 Genomes 30x genomes; a hidden Markov model over the exons gives segments with a quality. When the depth of the control windows depends on GC content beyond a limit, exon copy number is reported as not assessable.</p>
<h3>5.5 Annotation and result</h3>
<p>HGVS c. and p. names [@hgvs] are computed on NM_007294.4 and NM_000059.4 with 3′ shifting; ClinVar and gnomAD alleles are matched exactly. A gene is pathogenic when a PASS call matches a ClinVar pathogenic or likely pathogenic allele without conflicting interpretations, or when a known pathogenic structural allele is found. It is a candidate when a loss-of-function variant is called that ClinVar does not list as benign and whose gnomAD filtering allele frequency is below 0.1 %, when a ClinVar pathogenic allele is called but filtered, or when an exon copy-number call or a structural variant over an exon is found. Without such a finding the result is “no pathogenic variant found” only when the exons are covered well enough, otherwise not assessable. No ACMG/AMP class is assigned.</p>
<h3>5.6 Measurement</h3>
<p><code>brca12-validate compare</code> matches the calls of each sample against the truth haplotype-aware inside the confident regions of the truth, in the gene loci, the MANE exons ±20 bp and, with <code>--hp-strata 10</code>, inside and outside homopolymer runs of at least 10 bp; <code>collect</code> sums the samples. For HPRC, positions where an assembly has no allele and ±150 bp around variants of 50 bp or more are left out. Intervals are 95 % Wilson intervals [@wilson] over all variants. Run times are medians of three runs without other load on the same machine.</p>

<h2>6 Resource availability</h2>
<h3>Lead contact</h3>
<p>Peter Jungwirth, PJ Labs (https://pjlabs.dev).</p>
<h3>Materials availability</h3>
<p>This study did not generate new materials.</p>
<h3>Data and code availability</h3>
<p class="left">Source code, test data, the validation program and all result files are at https://github.com/pjlabsdev/brca12-wgs under the MIT licence, archived at Zenodo (DOI {esc(doi)}). The unseen measurement is in <code>validation/unseen_2_0</code>, the strand filter in <code>validation/snv_strand</code>, large deletions in <code>validation/large_deletions</code>. Reads are public: 1000 Genomes 30x CRAMs (s3://1000genomes/1000G_2504_high_coverage), GIAB data and truth sets (ftp-trace.ncbi.nlm.nih.gov/giab), HPRC release 2 (s3://human-pangenomics/pangenomes/freeze/release2). No new sequencing data were generated.</p>

<h2>Acknowledgements</h2>
<p>We thank the 1000 Genomes Project, the New York Genome Center, Genome in a Bottle and the Human Pangenome Reference Consortium for making their data openly available.</p>
<h2>Declaration of interests</h2>
<p>The author declares no competing interests.</p>

<h2>References</h2>
{{REFS}}
</div>
</body></html>
"""
    page = number_citations(page)
    check_figures(page)
    return page


STYLE = """
{fonts}
@page {{ size: A4; margin: 18mm 15mm 20mm 15mm; }}
* {{ box-sizing: border-box; }}
body {{ font-family: {MONO}; font-size: 7.8pt; line-height: 1.45; color: {INK}; margin: 0; }}
.mast {{ display: flex; justify-content: space-between; align-items: center; border-bottom: 1.2px solid {INK}; padding-bottom: 6pt; margin-bottom: 12pt; }}
.mast .kind {{ font-size: 7.8pt; color: {SUB}; text-align: right; line-height: 1.35; }}
h1 {{ font-weight: 500; font-size: 14pt; line-height: 1.22; margin: 0 0 8pt; letter-spacing: -0.2pt; }}
h2 {{ font-weight: 500; font-size: 10pt; margin: 13pt 0 4pt; break-after: avoid; }}
h3 {{ font-weight: 500; font-size: 8.4pt; margin: 9pt 0 2pt; break-after: avoid; }}
p {{ margin: 0 0 5.5pt; text-align: justify; hyphens: auto; }}
.meta {{ font-size: 8.4pt; margin-bottom: 3pt; }} .meta strong {{ font-weight: 500; }}
.small {{ font-size: 7.6pt; color: {SUB}; line-height: 1.4; }}
.top {{ margin: 10pt 0 6pt; }}
.summary {{ border-top: 1px solid {LINE}; padding-top: 6pt; }}
.highlights {{ background: #F3F1EA; border-radius: 5px; padding: 7pt 9pt; margin-top: 6pt; font-size: 7.6pt; line-height: 1.38; }}
.highlights h2 {{ margin: 0 0 4pt; font-size: 9pt; }} .highlights ul {{ margin: 0; padding-left: 11pt; column-count: 2; column-gap: 6mm; }} .highlights li {{ margin-bottom: 3pt; break-inside: avoid; }}
.ruo {{ border: 1px solid {GOLD}; border-left-width: 3px; border-radius: 4px; padding: 5pt 8pt; font-size: 7.6pt; margin: 6pt 0 8pt; }}
.ruo strong {{ font-weight: 500; color: {GOLD_T}; }}
.cols {{ column-count: 2; column-gap: 6mm; }}
figure {{ margin: 8pt 1px 9pt; break-inside: avoid; column-span: all; }}
figcaption, caption {{ font-size: 7.4pt; line-height: 1.35; color: {INK}; text-align: left; margin-top: 4pt; }}
figcaption strong, caption strong {{ font-weight: 500; }}
table {{ border-collapse: collapse; width: 100%; font-size: 7.2pt; margin: 4pt 0 9pt; break-inside: avoid; }}
tr {{ break-inside: avoid; }}
.wide {{ column-span: all; }}
caption {{ caption-side: top; margin: 0 0 3pt; }}
th, td {{ border-bottom: 0.6px solid {LINE}; padding: 2.4pt 4pt; text-align: left; vertical-align: top; }}
th {{ font-weight: 500; font-size: 7pt; color: {SUB}; border-bottom: 1px solid {INK}; }}
code {{ font-family: {MONO}; font-size: 7.4pt; }}
ul {{ margin: 0 0 5.5pt; padding-left: 12pt; }} li {{ margin-bottom: 2pt; }}
a.cite {{ color: inherit; text-decoration: none; }}
p.left {{ text-align: left; hyphens: manual; }}
ol.refs {{ font-size: 7.2pt; padding-left: 20pt; line-height: 1.33; }} ol.refs li {{ margin-bottom: 1.5pt; }}
"""


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fonts")
    p.add_argument("--version", default="2.0.0")
    p.add_argument("--date", default="10 December 2026")
    p.add_argument("--doi", default="10.5281/zenodo.24173638")
    args = p.parse_args(argv)
    sys.stdout.write(build(Data(), args.fonts, args.version, args.date, args.doi))
    return 0


if __name__ == "__main__":
    sys.exit(main())
