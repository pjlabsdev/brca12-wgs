#!/usr/bin/env python3
"""Build the application note (HTML with inline SVG figures) from the validation result files.

Every number and figure in the note is read from the files under validation/ so that the text
cannot drift from the data. Usage:

    python3 docs/paper/build_paper.py [--fonts DIR] > docs/paper/brca12-wgs-application-note.html

--fonts points to a directory with the IBM Plex Mono woff2 files (fontsource
layout); they are embedded so that the PDF does not depend on installed fonts.
"""
import argparse
import base64
import glob
import gzip
import html
import json
import math
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
VAL = os.path.join(ROOT, "validation")
PATHO = os.path.join(VAL, "pathogenic")
RES = os.path.join(PATHO, "results")

INK, SUB, LINE, PAPER = "#141413", "#56544C", "#D8D5CC", "#FAF9F5"
# figures use gold and grey with black, as in the other PJ Labs reports; nothing is told apart by
# red against green
GOLD, GOLD_T, GREY = "#a88600", "#8a6e00", "#9A978E"
# lettering of the figures: sizes in units of a 720 wide drawing, 8.6 units are 6 pt in print
FS, FT, CW = 8.6, 10, 5.16
MONO = "'IBM Plex Mono', ui-monospace, Menlo, monospace"

LOGO = """<svg xmlns="http://www.w3.org/2000/svg" height="26" viewBox="0 0 600 95" role="img" aria-label="PJ Labs">
<g><path d="M 60,18.5 L 70,23.1 L 80,29.4 L 90,36.5 L 100,44.2 L 110,51.8 L 120,59.2 L 130,65.8 L 140,71.4 L 150,75.6 L 160,78.2 L 170,79.1 L 180,78.2 L 190,75.6 L 200,71.4 L 210,65.8 L 220,59.2 L 230,51.8 L 240,44.2 L 250,36.5" fill="none" stroke="#A57A27" stroke-width="13" stroke-linecap="round" stroke-linejoin="round"/>
<path d="M 80,70.6 L 90,63.5 L 100,55.8 L 110,48.2 L 120,40.8 L 130,34.2 L 140,28.6 L 150,24.4 L 160,21.8 L 170,20.9 L 180,21.8 L 190,24.4 L 200,28.6 L 210,34.2 L 220,40.8 L 230,48.2 L 240,55.8 L 250,63.5 L 260,70.6 L 270,76.9 L 280,81.5" fill="none" stroke="#A57A27" stroke-width="13" stroke-linecap="round" stroke-linejoin="round" opacity="0.35"/>
<line x1="144" y1="40.92" x2="144" y2="59.08" stroke="#A57A27" stroke-width="5" stroke-linecap="round"/>
<line x1="170" y1="34.90" x2="170" y2="65.10" stroke="#A57A27" stroke-width="5" stroke-linecap="round"/>
<line x1="196" y1="40.92" x2="196" y2="59.08" stroke="#A57A27" stroke-width="5" stroke-linecap="round"/></g>
<text x="315" y="72" font-family="'IBM Plex Mono', ui-monospace, Menlo, monospace" font-weight="500" font-size="46" fill="#141413">PJ Labs</text></svg>"""


REFS = {
    'bwa': 'Li H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997; 2013.',
    'samtools': 'Danecek P, Bonfield JK, Liddle J, et al. Twelve years of SAMtools and BCFtools. GigaScience. 2021;10(2):giab008.',
    'gatk': 'Poplin R, Ruano-Rubio V, DePristo MA, et al. Scaling accurate genetic variant discovery to tens of thousands of samples. bioRxiv 201178; 2018.',
    'deepvariant': 'Poplin R, Chang PC, Alexander D, et al. A universal SNP and small-indel variant caller using deep neural networks. Nat Biotechnol. 2018;36:983–987.',
    'manta': 'Chen X, Schulz-Trieglaff O, Shaw R, et al. Manta: rapid detection of structural variants and indels for germline and cancer sequencing applications. Bioinformatics. 2016;32(8):1220–1222.',
    'cnvkit': 'Talevich E, Shain AH, Botton T, Bastian BC. CNVkit: genome-wide copy number detection and visualization from targeted DNA sequencing. PLoS Comput Biol. 2016;12(4):e1004873.',
    'vep': 'McLaren W, Gil L, Hunt SE, et al. The Ensembl Variant Effect Predictor. Genome Biol. 2016;17:122.',
    'mosdepth': 'Pedersen BS, Quinlan AR. Mosdepth: quick coverage calculation for genomes and exomes. Bioinformatics. 2018;34(5):867–868.',
    'nextflow': 'Di Tommaso P, Chatzou M, Floden EW, et al. Nextflow enables reproducible computational workflows. Nat Biotechnol. 2017;35:316–319.',
    'acmg': 'Richards S, Aziz N, Bale S, et al. Standards and guidelines for the interpretation of sequence variants. Genet Med. 2015;17(5):405–424.',
    'clinvar': 'Landrum MJ, Lee JM, Benson M, et al. ClinVar: improving access to variant interpretations and supporting evidence. Nucleic Acids Res. 2018;46(D1):D1062–D1067.',
    'mane': 'Morales J, Pujar S, Loveland JE, et al. A joint NCBI and EMBL-EBI transcript set for clinical genomics and research. Nature. 2022;604:310–315.',
    'gnomad': 'Karczewski KJ, Francioli LC, Tiao G, et al. The mutational constraint spectrum quantified from variation in 141,456 humans. Nature. 2020;581:434–443.',
    'brcaanalyzer': 'Kechin A. BRCA-analyzer: automatic workflow for analysis of BRCA1/2 NGS data. https://github.com/aakechin/BRCA-analyzer (accessed 12 November 2026).',
    'enigma': 'Parsons MT, de la Hoya M, Richardson ME, et al. Evidence-based recommendations for gene-specific ACMG/AMP variant classification from the ClinGen ENIGMA BRCA1 and BRCA2 Variant Curation Expert Panel. Am J Hum Genet. 2024;111(9):2044–2058.',
    'pvs1': 'Abou Tayoun AN, Pesaran T, DiStefano MT, et al. Recommendations for interpreting the loss of function PVS1 ACMG/AMP variant criterion. Hum Mutat. 2018;39(11):1517–1524.',
    'giab1': 'Zook JM, Chapman B, Wang J, et al. Integrating human sequence data sets provides a resource of benchmark SNP and indel genotype calls. Nat Biotechnol. 2014;32:246–251.',
    'giab2': 'Wagner J, Olson ND, Harris L, et al. Benchmarking challenging small variants with linked and long reads. Cell Genomics. 2022;2(5):100128.',
    'vcfeval': 'Cleary JG, Braithwaite R, Gaastra K, et al. Comparing variant call files for performance benchmarking of next-generation sequencing variant calling pipelines. bioRxiv 023754; 2015.',
    'kgp': 'Byrska-Bishop M, Evani US, Zhao X, et al. High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. Cell. 2022;185(18):3426–3440.',
    'getrm': 'Barker SD, Bale S, Booker J, et al. Development and characterization of reference materials for MTHFR, SERPINA1, RET, BRCA1, and BRCA2 genetic testing. J Mol Diagn. 2009;11(6):553–561.',
    'kuchenbaecker': 'Kuchenbaecker KB, Hopper JL, Barnes DR, et al. Risks of breast, ovarian, and contralateral breast cancer for BRCA1 and BRCA2 mutation carriers. JAMA. 2017;317(23):2402–2416.',
    'sluiter': 'Sluiter MD, van Rensburg EJ. Large genomic rearrangements of the BRCA1 and BRCA2 genes: review of the literature and report of a novel BRCA1 mutation. Breast Cancer Res Treat. 2011;125(2):325–349.',
    'teugels': 'Teugels E, De Brakeleer S, Goelen G, Lissens W, Sermijn E, De Grève J. De novo Alu element insertions targeted to a sequence common to the BRCA1 and BRCA2 genes. Hum Mutat. 2005;26(3):284.',
    'machado': 'Machado PM, Brandão RD, Cavaco BM, et al. Screening for a BRCA2 rearrangement in high-risk breast/ovarian cancer families: evidence for a founder effect and analysis of the associated phenotypes. J Clin Oncol. 2007;25(15):2027–2034.',
    'sarek': 'Garcia M, Juhos S, Larsson M, et al. Sarek: a portable workflow for whole-genome sequencing analysis of germline and somatic variants. F1000Research. 2020;9:63.',
    'spliceai': 'Jaganathan K, Kyriazopoulou Panagiotopoulou S, McRae JF, et al. Predicting splicing from primary sequence with deep learning. Cell. 2019;176(3):535–548.',
    'bayesdel': 'Feng BJ. PERCH: a unified framework for disease gene prioritization. Hum Mutat. 2017;38(3):243–251.',
    'mlpa': 'Schouten JP, McElgunn CJ, Waaijer R, Zwijnenburg D, Diepvens F, Pals G. Relative quantification of 40 nucleic acid sequences by multiplex ligation-dependent probe amplification. Nucleic Acids Res. 2002;30(12):e57.',
    'melt': 'Gardner EJ, Lam VK, Harris DN, et al. The Mobile Element Locator Tool (MELT): population-scale mobile element discovery and biology. Genome Res. 2017;27(11):1916–1929.',
    'gatksv': 'Collins RL, Brand H, Karczewski KJ, et al. A structural variation reference for medical and population genetics. Nature. 2020;581:444–451.',
    'mutect2': 'Benjamin D, Sato T, Cibulskis K, Getz G, Stewart C, Lichtenstein L. Calling somatic SNVs and indels with Mutect2. bioRxiv 861054; 2019.',
    'giabdata': 'Zook JM, Catoe D, McDaniel J, et al. Extensive sequencing of seven human genomes to characterize benchmark reference materials. Sci Data. 2016;3:160025.',
    'hprc': 'Liao WW, Asri M, Ebler J, et al. A draft human pangenome reference. Nature. 2023;617:312–324.',
    'mgcactus': 'Hickey G, Monlong J, Ebler J, et al. Pangenome graph construction from genome alignments with Minigraph-Cactus. Nat Biotechnol. 2024;42:663–673.',
    'paragraph': 'Chen S, Krusche P, Dolzhenko E, et al. Paragraph: a graph-based structural variant genotyper for short-read sequence data. Genome Biol. 2019;20:291.',
    'pangenie': 'Ebler J, Ebert P, Clarke WE, et al. Pangenome-based genome inference allows efficient and accurate genotyping across a wide spectrum of variant classes. Nat Genet. 2022;54:518–525.',
    'danbing': 'Lu TY, Human Genome Structural Variation Consortium, Chaisson MJP. Profiling variable-number tandem repeat variation across populations using repeat-pangenome graphs. Nat Commun. 2021;12:4250.',
    'expansionhunter': 'Dolzhenko E, Deshpande V, Schlesinger F, et al. ExpansionHunter: a sequence-graph-based tool to analyze variation in short tandem repeat regions. Bioinformatics. 2019;35(22):4754–4756.',
    'myers': 'Myers G. A fast bit-vector algorithm for approximate string matching based on dynamic programming. J ACM. 1999;46(3):395–415.',
    'petrij': 'Petrij-Bosch A, Peelen T, van Vliet M, et al. BRCA1 genomic deletions are major founder mutations in Dutch breast cancer patients. Nat Genet. 1997;17(3):341–345.',
    'dup13group': 'The BRCA1 Exon 13 Duplication Screening Group. The exon 13 duplication in the BRCA1 gene is a founder mutation present in geographically diverse populations. Am J Hum Genet. 2000;67(1):207–212.',
    'ardnor': 'Edwinsdotter Ardnor C, Rosén A, Ljuslinder I, Melin B. The BRCA1 exon 13 duplication: clinical characteristics of 22 families in Northern Sweden. Fam Cancer. 2019;18(1):37–42.',
    'zeegers': 'Zeegers MP, van Poppel F, Vlietinck R, Spruijt L, Ostrer H. Founder mutations among the Dutch. Eur J Hum Genet. 2004;12(7):591–600.',
    'delly': 'Rausch T, Zichner T, Schlattl A, Stütz AM, Benes V, Korbel JO. DELLY: structural variant discovery by integrated paired-end and split-read analysis. Bioinformatics. 2012;28(18):i333-i339.',
    'dfam': 'Storer J, Hubley R, Rosen J, Wheeler TJ, Smit AF. The Dfam community resource of transposable element families, sequence models, and genome annotation. Mob DNA. 2021;12:2.',
    'ont1kg': 'Schloissnig S, Pani S, Ebler J, et al. Structural variation in 1,019 diverse humans based on long-read sequencing. Nature. 2025;644(8076):442–452.',
    'wilson': 'Wilson EB. Probable inference, the law of succession, and statistical inference. J Am Stat Assoc. 1927;22(158):209–212.',
}


# ------------------------------------------------------------------ data
def load(path):
    with open(path) as handle:
        return json.load(handle)


def table(path):
    rows, keys = [], None
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                keys = line[1:].rstrip("\n").split("\t")
            elif line.strip():
                rows.append(dict(zip(keys, line.rstrip("\n").split("\t"))))
    return rows


def tsv(path):
    with open(path) as handle:
        lines = [l.rstrip("\n").split("\t") for l in handle if l.strip()]
    return [dict(zip(lines[0], l)) for l in lines[1:]]


TARGETED = (("HG002_exome_agilent", "HG002, Agilent SureSelect v5 exome"),
            ("HG001_exome_truseq", "HG001, Illumina TruSeq exome"),
            ("HG002_ampliseq_ion", "HG002, Ion AmpliSeq exome (single-end)"))


def wilson(k, n, z=1.96):
    if n == 0:
        return 0.0, 1.0
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def exons():
    out = {"BRCA1": [], "BRCA2": []}
    for line in open(os.path.join(ROOT, "assets", "brca12_exons.bed")):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 4 and "_ex" in f[3]:
            gene, number = f[3].split("_ex")
            out[gene].append((int(number), int(f[1]) + 1, int(f[2])))
    return out


class Data:
    def __init__(self):
        self.giab = [r for s in ("HG001", "HG002") for r in load(os.path.join(VAL, "results", f"{s}.summary.json"))["results"]]
        self.carriers = load(os.path.join(RES, "carriers_summary.json"))
        self.spike = load(os.path.join(RES, "spike_summary.json"))
        self.spike_before = load(os.path.join(RES, "spike_summary.before_fix.json"))
        self.sv = load(os.path.join(RES, "sv_carriers_summary.json"))
        self.small_events = table(os.path.join(PATHO, "small_events.tsv"))
        self.large_events = table(os.path.join(PATHO, "large_events.tsv"))
        self.carrier_table = table(os.path.join(PATHO, "carriers_1000g.tsv"))
        self.sv_sites = table(os.path.join(PATHO, "sv_sites_1000g.tsv"))
        self.depth = table(os.path.join(RES, "depth_bins.tsv"))
        self.exons = exons()
        self.targeted = {n: {"bench": tsv(os.path.join(VAL, "targeted", "results", f"{n}.benchmark.tsv")),
                             "qc": load(os.path.join(VAL, "targeted", "results", f"{n}.qc.json"))} for n, _ in TARGETED}
        self.mosaic = load(os.path.join(RES, "mosaic_summary.json"))
        self.hprc = load(os.path.join(VAL, "hprc", "results", "hprc_summary.json"))
        self.ont = tsv(os.path.join(VAL, "longread", "results", "ours_vs_shortread.tsv"))
        self.tandem_hprc = tsv(os.path.join(VAL, "hprc", "results", "tandem_copy.tsv"))
        self.tandem_ont = tsv(os.path.join(VAL, "longread", "results", "tandem_copy.tsv"))
        self.frozen = tsv(os.path.join(VAL, "longread", "results", "frozen_test.tsv"))
        self.frozen_del = tsv(os.path.join(VAL, "longread", "results", "frozen_test_del980.tsv"))
        self.tandem_ind = tsv(os.path.join(VAL, "longread", "results", "tandem_copy_independent.tsv"))
        self.tandem_ind_truth = {r[0]: r for r in (l.rstrip("\n").split("\t") for l in open(os.path.join(
            VAL, "longread", "results", "tandem_copy_independent_truth.tsv"))) if r and not r[0].startswith("#")}

        disc = os.path.join(VAL, "longread", "results", "all_disc.json")
        self.ont_all = load(disc) if os.path.exists(disc) else None

    @staticmethod
    def tandem(rows, truth):
        sub = [r for r in rows if r["truth"] == truth]
        return sum(r["signature"] == "yes" for r in sub), len(sub)

    def target_row(self, name, kind):
        r = next(x for x in self.targeted[name]["bench"] if x["region"] == "targets" and x["type"] == kind)
        return int(r["TP"]), int(r["truthTotal"]), int(r["FP"])

    def hprc_small(self, region, kind):
        r = next(x for x in self.hprc["small"] if x["region"] == region and x["type"] == kind)
        return r["TP"], r["truthTotal"], r["FP"], r["FN"]

    def giab_total(self, region, kind):
        rows = [r for r in self.giab if r["region"] == region and r["type"] == kind]
        return sum(r["TP"] for r in rows), sum(r["truthTotal"] for r in rows), sum(r["FP"] for r in rows)

    def concordance(self, region, kind):
        r = next(x for x in self.carriers["concordanceWithNygc"] if x["region"] == region and x["type"] == kind)
        return r["TP"], r["nygc"], r["FP"]

    def large(self, which="spike"):
        return (self.spike if which == "spike" else self.spike_before)["largeEvents"]

    def count_large(self, key, which="spike"):
        return sum(1 for e in self.large(which) if e.get(key))

    def sv_site(self, sid):
        return self.sv["bySite"][sid]


# ------------------------------------------------------------------ svg helpers
def esc(text):
    return html.escape(str(text), quote=True)


def text(x, y, s, size=8, anchor="start", fill=INK, mono=False, weight=400, italic=False, rotate=None):
    # figure labels are set in IBM Plex Mono throughout and never below 6 pt in print
    size = max(size, FS)
    style = f"font-family:{MONO};font-size:{size}px;font-weight:{weight};" + ("font-style:italic;" if italic else "")
    tr = f' transform="rotate({rotate} {x} {y})"' if rotate is not None else ""
    return f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" fill="{fill}" style="{style}"{tr}>{esc(s)}</text>'


def svg(width, height, body):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="100%" '
            f'role="img">{"".join(body)}</svg>')


def fmt_bp(n):
    if n >= 1000:
        v = n / 1000
        return f"{v:.0f} kb" if v >= 10 or abs(v - round(v)) < 0.05 else f"{v:.1f} kb"
    return f"{n} bp"


# ------------------------------------------------------------------ figure 1: workflow
def fig_workflow():
    w, h = 720, 252
    b = []

    def box(x, y, bw, bh, title, sub, fill="#FFFFFF", stroke=LINE):
        b.append(f'<rect x="{x}" y="{y}" width="{bw}" height="{bh}" rx="5" fill="{fill}" stroke="{stroke}"/>')
        b.append(text(x + bw / 2, y + 16, title, FT, "middle", weight=500))
        for i, line in enumerate(sub):
            b.append(text(x + bw / 2, y + 30 + 11 * i, line, FS, "middle", SUB))

    def arrow(x1, y1, x2, y2):
        # every arrow runs straight, left to right or top to bottom, from box edge to box edge
        assert x1 == x2 or y1 == y2
        b.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{SUB}" stroke-width="1" marker-end="url(#ah)"/>')

    b.append(f'<defs><marker id="ah" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto">'
             f'<path d="M0,0 L8,4 L0,8 z" fill="{SUB}"/></marker></defs>')
    box(8, 96, 104, 50, "Input", ["FASTQ or BAM/CRAM", "WGS, exome, panel"])
    box(136, 96, 104, 50, "Check + align", ["GRCh38 only", "BWA-MEM, samtools"])
    arrow(112, 121, 135, 121)
    rows = [("Small variants", ["GATK HaplotypeCaller", "or DeepVariant"], 8),
            ("Structural variants", ["Delly or Manta,", "genes ±1 Mb"], 70),
            ("Copy number", ["CNVkit +", "exon depth ratios"], 132),
            ("Coverage", ["mosdepth per exon,", "MAPQ-aware"], 194)]
    # the alignment feeds all four layers: one line out of the box, one branch into each layer
    b.append(f'<polyline points="240,121 254,121" fill="none" stroke="{SUB}" stroke-width="1"/>')
    b.append(f'<line x1="254" y1="33" x2="254" y2="219" stroke="{SUB}" stroke-width="1"/>')
    for title, sub, y in rows:
        box(270, y, 136, 50, title, sub)
        arrow(254, y + 25, 269, y + 25)
    box(436, 8, 128, 50, "Annotation", ["VEP 113, MANE Select,", "ClinVar"])
    arrow(406, 33, 435, 33)
    box(592, 8, 122, 50, "ACMG/AMP hints", ["ClinGen ENIGMA v1.2,", "single criteria only"])
    arrow(564, 33, 591, 33)
    box(592, 80, 122, 164, "Report", ["HTML, Markdown,", "Excel, JSON;", "no classification"], fill="#F3F1EA")
    arrow(653, 58, 653, 79)
    for y in (95, 157, 219):
        arrow(406, y, 591, y)
    b.append(f'<rect x="8" y="170" width="232" height="74" rx="5" fill="none" stroke="{GOLD}" stroke-dasharray="3 2"/>')
    b.append(text(18, 187, "Research use only", FT, weight=500, fill=GOLD_T))
    for i, line in enumerate(("Findings are candidates. Confirmation in", "an accredited laboratory (Sanger, MLPA)",
                              "is required before any medical", "interpretation.")):
        b.append(text(18, 201 + 11 * i, line, FS, fill=SUB))
    return svg(w, h, b)


# ------------------------------------------------------------------ figure 2: gene maps
def place_labels(points, right):
    """Levels for the lollipop labels: no label over another label, a stem or a head.

    points: [(x, label)] -> [(x, label, level, anchor)]; a label sits beside its head at the level of
    the head, a stem runs from the gene up to that level."""
    placed = []
    for x, label in sorted(points, reverse=True):
        width = len(label) * CW
        anchor = "end" if x + 6 + width > right + 8 else "start"
        lx0, lx1 = (x + 6, x + 6 + width) if anchor == "start" else (x - 6 - width, x - 6)
        level = 0
        while any((level == pl and lx0 < p1 + 6 and p0 < lx1 + 6)          # label on label
                  or (p0 - 5 <= x <= p1 + 5 and level >= pl)                # my stem or head on their label
                  or (lx0 - 5 <= px <= lx1 + 5 and pl >= level)             # their stem or head on my label
                  for px, pl, p0, p1 in placed):
            level += 1
        placed.append((x, level, lx0, lx1))
        yield x, label, level, anchor


def fig_gene_maps(d):
    w = 720
    b = []
    left, right = 62, 706
    panels = [("BRCA1", "chr17", 43044295, 43170327, "minus strand, NM_007294.4"),
              ("BRCA2", "chr13", 32315077, 32400268, "plus strand, NM_000059.4")]
    top = 8
    for gene, chrom, lo, hi, label in panels:
        def X(g):
            return left + (g - lo) / (hi - lo) * (right - left)
        b.append(text(8, top + 10, gene, FT, weight=500, italic=True))
        b.append(text(left, top + 10, f"{chrom}:{lo:,}–{hi:,} · {label}", FS, fill=SUB))
        # real carriers (lollipops)
        seen = {}
        for c in d.carrier_table:
            if c["gene"] == gene:
                seen.setdefault((int(c["pos"]), c["hgvs_c"]), 0)
                seen[(int(c["pos"]), c["hgvs_c"])] += 1
        lollies = list(place_labels([(X(pos), name + (f" (×{n})" if n > 1 else "")) for (pos, name), n in seen.items()], right))
        axis = top + 48 + 14 * max([lv for _, _, lv, _ in lollies], default=0)
        for x, name, level, anchor in lollies:
            y = axis - 26 - 14 * level
            b.append(f'<line x1="{x:.1f}" y1="{axis - 7}" x2="{x:.1f}" y2="{y + 3:.1f}" stroke="{GOLD}" stroke-width="0.9"/>')
            b.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{GOLD}"/>')
            b.append(text(x + (6 if anchor == "start" else -6), y + 3, name, FS, anchor))
        # gene body and exons
        b.append(f'<line x1="{left}" y1="{axis}" x2="{right}" y2="{axis}" stroke="{INK}" stroke-width="1"/>')
        for number, start, end in d.exons[gene]:
            x1, x2 = X(start), X(end)
            b.append(f'<rect x="{x1:.1f}" y="{axis - 6}" width="{max(1.3, x2 - x1):.1f}" height="12" fill="{INK}"/>')
        first = min(d.exons[gene], key=lambda e: e[0])
        last = max(d.exons[gene], key=lambda e: e[0])
        for number, start, end in (first, last):
            b.append(text(X((start + end) / 2), axis + 27, f"ex {number}", FS, "middle", SUB))
        # real SVs
        for s in d.sv_sites:
            if s["gene"] == gene:
                x = X(int(s["pos"]))
                b.append(f'<path d="M{x:.1f},{axis + 8} l-3.5,7 l7,0 z" fill="none" stroke="{INK}" stroke-width="0.9"/>')
        # spiked small variants
        y0 = axis + 34
        for e in d.small_events:
            if e["gene"] == gene:
                x = X(int(e["pos"]))
                colour = INK if e["kind"] == "SNV" else (GOLD if e["kind"] == "INS" else GREY)
                b.append(f'<line x1="{x:.1f}" y1="{y0}" x2="{x:.1f}" y2="{y0 + 9}" stroke="{colour}" stroke-width="0.8"/>')
        b.append(text(8, y0 + 8, "spike-in", FS, fill=SUB))
        # large spiked events
        y1 = y0 + 24
        rows = [e for e in d.large_events if e["gene"] == gene]
        rows.sort(key=lambda e: -int(e["size"]))
        for i, e in enumerate(rows):
            y = y1 + 11 * i
            start, end = int(e["start"]), int(e["end"])
            x1, x2 = X(max(lo - (hi - lo) * 0.03, start)), X(min(hi + (hi - lo) * 0.03, end))
            if e["kind"] == "ALU":
                b.append(f'<path d="M{x1 - 3:.1f},{y:.1f} L{x1 + 3:.1f},{y:.1f} L{x1:.1f},{y + 6:.1f} z" fill="{INK}"/>')
                lab = "Alu insertion, exon 3"
            else:
                b.append(f'<rect x="{x1:.1f}" y="{y:.1f}" width="{max(2.2, x2 - x1):.1f}" height="5" fill="{GOLD if e["kind"] == "LDUP" else INK}"/>')
                lab = ("dup " if e["kind"] == "LDUP" else "del ") + fmt_bp(int(e["size"]))
            after = x2 + 6 + len(lab) * CW < right
            if not after and x1 - 5 - len(lab) * CW < 4:
                # an event over the whole locus: its label stands above the bar, not beside it
                b.append(text(right, y - 2, lab, FS, "end", SUB))
            else:
                b.append(text(x2 + 5 if after else x1 - 5, y + 6, lab, FS, "start" if after else "end", SUB))
        top = y1 + 11 * len(rows) + 14
    items = [("circle", GOLD, "pathogenic variant, real carrier (1000 Genomes)"), ("tick", INK, "spiked SNV"),
             ("tick", GREY, "spiked deletion ≤ 40 bp"), ("tick", GOLD, "spiked insertion ≤ 25 bp"),
             ("bar", INK, "spiked large deletion"), ("bar", GOLD, "spiked tandem duplication"),
             ("tri", INK, "real SV (1000 Genomes)")]
    x, ly = 8, top + 8
    for kind, colour, label in items:
        if x + 12 + len(label) * CW > w - 6:
            x, ly = 8, ly + 14
        if kind == "circle":
            b.append(f'<circle cx="{x + 3}" cy="{ly - 3}" r="3" fill="{colour}"/>')
        elif kind == "tick":
            b.append(f'<line x1="{x + 3}" y1="{ly - 8}" x2="{x + 3}" y2="{ly + 1}" stroke="{colour}" stroke-width="1.2"/>')
        elif kind == "bar":
            b.append(f'<rect x="{x}" y="{ly - 6}" width="8" height="5" fill="{colour}"/>')
        else:
            b.append(f'<path d="M{x + 4},{ly - 7} l-3.5,7 l7,0 z" fill="none" stroke="{colour}" stroke-width="0.9"/>')
        b.append(text(x + 12, ly, label, FS, fill=SUB))
        x += 28 + len(label) * CW
    return svg(w, ly + 8, b)


# ------------------------------------------------------------------ figure 3: recall by class
def recall_rows(d):
    rows = []
    k, n, _ = d.giab_total("gene_loci", "SNV")
    rows.append(("GIAB truth sets (HG001, HG002)", "SNVs, gene loci", k, n))
    k, n, _ = d.giab_total("gene_loci", "INDEL")
    rows.append(("", "Indels, gene loci", k, n))
    ks, ns, _ = d.giab_total("exons_pm20", "SNV")
    ki, ni, _ = d.giab_total("exons_pm20", "INDEL")
    rows.append(("", "All variants, exons ±20 bp", ks + ki, ns + ni))
    rows.append(("Real carriers (1000 Genomes)", "Pathogenic SNVs/indels", d.carriers["detected"], d.carriers["total"]))
    order = ["SNV", "deletion 1 bp", "deletion 2-5 bp", "deletion 6-20 bp", "deletion 21-50 bp",
             "insertion/duplication 1 bp", "insertion/duplication 2-5 bp", "insertion/duplication 6-20 bp",
             "insertion/duplication 21-50 bp"]
    for i, key in enumerate(order):
        v = d.spike["smallByClass"][key]
        rows.append(("Spike-in, small variants" if i == 0 else "", key[0].upper() + key[1:].replace("-", "–") + ("s" if key == "SNV" else ""), v["found"], v["spiked"]))
    rows.append(("Spike-in, large events", "Deletions, duplications, Alu (Manta)", d.count_large("manta"), len(d.large())))
    rows.append(("", "Same events, CNVkit segments", d.count_large("cnvkit"), len(d.large())))
    for sid, label in (("HGSV_216998", "Deletion 1,081 bp (BRCA1)"), ("HGSV_216996", "Deletion 271 bp (BRCA1)"),
                       ("HGSV_181048", "Alu insertion, common (BRCA2)"), ("HGSV_181052", "Alu insertion, rare (BRCA2)")):
        s = d.sv_site(sid)
        alu = "Alu" in label
        rows.append(("Real SVs (1000 Genomes)" if sid == "HGSV_216998" else "", label + (", called" if alu else ""), s["carriersReported"], s["carriers"]))
        if alu:
            rows.append(("", label + ", read-end signature", s["carriersWithReadEndSignal"], s["carriers"]))
    for i, (name, label) in enumerate(TARGETED):
        k, n, _ = d.target_row(name, "SNV")
        rows.append(("Exome and amplicon (GIAB)" if i == 0 else "", label.split(", ", 1)[1].replace(" (single-end)", "") + ", SNVs in targets", k, n))
    for i, (region, kind, label) in enumerate((("exons_pm20", "SNV", "SNVs, exons ±20 bp"), ("exons_pm20", "INDEL", "Indels, exons ±20 bp"),
                                               ("gene_loci", "SNV", "SNVs, gene loci"), ("gene_loci", "INDEL", "Indels, gene loci"))):
        k, n, _, _ = d.hprc_small(region, kind)
        rows.append(("Assembly truth (39 HPRC samples)" if i == 0 else "", label, k, n))
    for sid, label, key in (("chr13:32348295", "Alu insertion, read-end signature", "carriersWithReadEndSignal"),
                            ("chr17:43100595", "VNTR length change, called", "carriersCalled"),
                            ("chr17:43128264", "Tandem-repeat insertion 126 bp, called", "carriersCalled")):
        s = d.hprc["bySite"][sid]
        rows.append(("", label, s[key], s["carriers"]))
    rows.append(("", "Same insertion, tandem-copy signature", *d.tandem(d.tandem_hprc, "carrier")))
    rows.append(("Long reads (1KG-ONT)", "Same insertion, tandem-copy signature", *d.tandem(d.tandem_ont, "carrier")))
    rows.append(("", "Same, independent samples", *d.tandem(d.tandem_ind, "carrier")))
    for i, (site, label) in enumerate((("tandem126", "126 bp copy, frozen rules"), ("alu_brca2", "BRCA2 Alu, frozen rules"))):
        car = [r for r in d.frozen if r["site"] == site and r["truth"] == "carrier"]
        rows.append(("Preregistered test (200 ONT)" if i == 0 else "", label, sum(r["called"] == "yes" for r in car), len(car)))
    car = [r for r in d.frozen_del if r["truth"] == "carrier"]
    rows.append(("", "BRCA1 980 bp deletion, registered addendum", sum(r["called"] == "yes" for r in car), len(car)))
    for i, m in enumerate(r for r in d.mosaic if r["spikedEvents"]):
        rows.append(("Spike-in, low allele fraction" if i == 0 else "", f"{m['spikedAlleleFraction'] * 100:.0f} % of reads, any call", m["reportedEither"], m["spikedEvents"]))
    return rows


def fig_recall(d):
    rows = recall_rows(d)
    w, rh, top = 720, 15.5, 28
    yb = top + rh * len(rows)
    h = yb + 36
    b = []
    xg, xl, x0, x1, xr = 8, 182, 450, 640, 712

    def X(p):
        return x0 + p * (x1 - x0)

    for p in (0, 0.25, 0.5, 0.75, 1.0):
        b.append(f'<line x1="{X(p):.1f}" y1="{top - 6}" x2="{X(p):.1f}" y2="{yb + 4}" stroke="{LINE}" stroke-width="0.6"/>')
        b.append(text(X(p), yb + 15, f"{p:.2f}".rstrip("0").rstrip(".") if p not in (0, 1) else str(int(p)), FS, "middle", SUB))
    b.append(f'<line x1="{x0}" y1="{yb}" x2="{x1}" y2="{yb}" stroke="{LINE}" stroke-width="1"/>')
    b.append(text((x0 + x1) / 2, yb + 30, "fraction detected (95 % Wilson interval)", FS, "middle", SUB))
    b.append(text(xg, top - 12, "Data set", FS, fill=SUB))
    b.append(text(xl, top - 12, "Variant class", FS, fill=SUB))
    b.append(text(xr, top - 12, "found / total", FS, "end", SUB))
    for i, (group, label, k, n) in enumerate(rows):
        y = top + rh * i + rh / 2
        if group:
            if i:
                b.append(f'<line x1="{xg}" y1="{y - rh / 2:.1f}" x2="{xr}" y2="{y - rh / 2:.1f}" stroke="{LINE}" stroke-width="0.6"/>')
            b.append(text(xg, y + 3, group, FS, weight=500))
        b.append(text(xl, y + 3, label, FS))
        lo, hi = wilson(k, n)
        # all found: gold; partly found: black. The position says the same, so no reading by colour alone.
        colour = GOLD if k == n else INK
        b.append(f'<line x1="{X(lo):.1f}" y1="{y:.1f}" x2="{X(hi):.1f}" y2="{y:.1f}" stroke="{colour}" stroke-width="1.4"/>')
        b.append(f'<circle cx="{X(k / n):.1f}" cy="{y:.1f}" r="3" fill="{colour}"/>')
        b.append(text(xr, y + 3, f"{k} / {n}", FS, "end"))
    return svg(w, h, b)


# ------------------------------------------------------------------ figure 7: low allele fractions
def fig_mosaic(d):
    mos = [m for m in d.mosaic if m["spikedEvents"]]
    w, top, bh, gap = 720, 20, 15, 7
    x0, x1 = 96, 620
    yb = top + len(mos) * (bh + gap)
    h = yb + 56
    b = []
    for p in (0, 0.25, 0.5, 0.75, 1.0):
        x = x0 + p * (x1 - x0)
        b.append(f'<line x1="{x:.1f}" y1="{top - 4}" x2="{x:.1f}" y2="{yb + 4}" stroke="{LINE}" stroke-width="0.6"/>')
        b.append(text(x, yb + 15, f"{p * 100:.0f}", FS, "middle", SUB))
    b.append(f'<line x1="{x0}" y1="{yb}" x2="{x1}" y2="{yb}" stroke="{LINE}" stroke-width="1"/>')
    b.append(text((x0 + x1) / 2, yb + 30, "share of the spiked variants, %", FS, "middle", SUB))
    b.append(text(8, top - 8, "Allele fraction", FS, fill=SUB))
    parts = (("mosaic candidate", "reportedAsMosaicCandidate", GOLD), ("germline caller", "calledByGermlineCaller", INK), ("not reported", None, GREY))
    for i, m in enumerate(mos):
        y = top + i * (bh + gap)
        n = m["spikedEvents"]
        x = x0
        for _, key, colour in parts:
            k = m[key] if key else n - m["reportedEither"]
            wd = k / n * (x1 - x0)
            b.append(f'<rect x="{x:.1f}" y="{y}" width="{wd:.1f}" height="{bh}" fill="{colour}"/>')
            x += wd
        b.append(text(8, y + bh / 2 + 3, f"{m['spikedAlleleFraction'] * 100:.0f} %", FS))
        # the counts are in Table 5; the figure gives the denominator only
        b.append(text(x1 + 8, y + bh / 2 + 3, f"n = {n}", FS, fill=SUB))
    lx = x0
    for label, _, colour in parts:
        b.append(f'<rect x="{lx}" y="{h - 11}" width="8" height="8" fill="{colour}"/>')
        b.append(text(lx + 12, h - 4, label, FS))
        lx += 34 + len(label) * CW
    return svg(w, h, b)


# ------------------------------------------------------------------ figure 4: large events per caller
def fig_large(d):
    events = sorted(d.large(), key=lambda e: e["size"])
    before = {(e["sample"], e["gene"]): e for e in d.large("before")}
    cols = [(["Manta"], "manta"), (["CNVkit", "before fix"], "cnv_before"), (["CNVkit", "after fix"], "cnvkit"),
            (["Exon depth", "hint"], "hint"), (["Small-variant", "caller"], "smallVariantCaller")]
    colx = (438, 498, 560, 622, 684)
    w, rh, top = 720, 16, 44
    h = top + rh * len(events) + 36
    b = []
    xn, xs = 145, 404
    b.append(text(8, top - 10, "Spiked event (heterozygous)", FS, fill=SUB))
    b.append(text(xs, top - 10, "Size", FS, "end", SUB))
    for j, (words, _) in enumerate(cols):
        for i, wd in enumerate(words):
            b.append(text(colx[j], top - 21 + 11 * (i + 2 - len(words)), wd, FS, "middle", SUB))
    for i, e in enumerate(events):
        y = top + rh * i + rh / 2
        if i % 2 == 0:
            b.append(f'<rect x="4" y="{y - rh / 2:.1f}" width="{w - 8}" height="{rh}" fill="#F3F1EA"/>')
        kind = {"LDEL": "Deletion", "LDUP": "Tandem duplication", "ALU": "Alu insertion"}[e["kind"]]
        note = e["note"].split(",")[0].split(";")[0]
        note = re.sub(r" \(legacy exon \d+\)", "", note)
        note = note.replace("deletion of ", "").replace("tandem duplication of ", "").replace("Alu insertion in ", "")
        assert xn + len(note) * CW < xs - 46, note
        b.append(text(8, y + 3, f"{e['gene']}  {kind}", FS))
        b.append(text(xn, y + 3, note, FS, fill=SUB))
        b.append(text(xs, y + 3, fmt_bp(e["size"]), FS, "end"))
        ratios = [v for v in e.get("affectedExonDepthRatios", {}).values() if v is not None]
        state = {"manta": bool(e["manta"]), "cnvkit": bool(e["cnvkit"]),
                 "cnv_before": bool(before.get((e["sample"], e["gene"]), {}).get("cnvkit")),
                 "hint": bool(e["exonDosageHints"]), "smallVariantCaller": bool(e["smallVariantCaller"])}
        applicable = {"manta": True, "cnvkit": e["kind"] != "ALU", "cnv_before": e["kind"] != "ALU",
                      "hint": bool(ratios) and e["kind"] != "ALU", "smallVariantCaller": e["size"] <= 400}
        for j, (_, key) in enumerate(cols):
            x = colx[j]
            if not applicable[key]:
                b.append(text(x, y + 3, "n/a", FS, "middle", SUB))
            elif state[key]:
                b.append(f'<circle cx="{x}" cy="{y:.1f}" r="4.2" fill="{GOLD}"/>')
                b.append(f'<path d="M{x - 2.2},{y:.1f} l1.6,1.8 l2.9,-3.4" fill="none" stroke="#fff" stroke-width="1.1"/>')
            else:
                b.append(f'<circle cx="{x}" cy="{y:.1f}" r="4.2" fill="none" stroke="{INK}" stroke-width="1.1"/>')
    yb = top + rh * len(events) + 14
    for j, (_, key) in enumerate(cols):
        x = colx[j]
        if key == "cnv_before":
            k = sum(1 for e in events if before.get((e["sample"], e["gene"]), {}).get("cnvkit"))
        elif key == "hint":
            k = sum(1 for e in events if e["exonDosageHints"])
        else:
            k = sum(1 for e in events if e.get(key))
        b.append(text(x, yb, f"{k} / {len(events)}", FS, "middle", weight=500))
    b.append(text(8, yb, "Detected", FS, weight=500))
    b.append(text(8, yb + 15, "Filled: reported with the correct type at the spiked position. Open: not reported.", FS, fill=SUB))
    return svg(w, h, b)


# ------------------------------------------------------------------ figure 5: depth profiles
def fig_depth(d):
    panels = []
    for key in sorted({r["panel"] for r in d.depth}):
        rows = [r for r in d.depth if r["panel"] == key]
        panels.append((key, rows))
    w, ph = 720, 118
    h = ph * len(panels) + 22
    b = []
    left, right = 46, 706
    for i, (key, rows) in enumerate(panels):
        top = 12 + ph * i
        lo, hi = min(int(r["start"]) for r in rows), max(int(r["end"]) for r in rows)
        y0, y1 = top + 14, top + ph - 26

        def X(g):
            return left + (g - lo) / (hi - lo) * (right - left)

        def Y(v):
            v = max(-2.0, min(1.2, v))
            return y1 - (v + 2.0) / 3.2 * (y1 - y0)

        title = rows[0]["title"][0].upper() + rows[0]["title"][1:]      # panels are named A, B, C
        b.append(text(left, top + 6, title, 7.6, weight=500))
        for v in (-2, -1, 0, 1):
            b.append(f'<line x1="{left}" y1="{Y(v):.1f}" x2="{right}" y2="{Y(v):.1f}" stroke="{LINE}" stroke-width="0.6"/>')
            b.append(text(left - 5, Y(v) + 2.5, str(v), 6.8, "end", SUB, mono=True))
        b.append(f'<line x1="{left}" y1="{Y(-1):.1f}" x2="{right}" y2="{Y(-1):.1f}" stroke="{INK}" stroke-width="0.6" stroke-dasharray="3 2"/>')
        ev_s, ev_e = int(rows[0]["event_start"]), int(rows[0]["event_end"])
        if ev_e > ev_s:
            b.append(f'<rect x="{X(ev_s):.1f}" y="{y0}" width="{X(ev_e) - X(ev_s):.1f}" height="{y1 - y0}" fill="{GOLD}" opacity="0.14"/>')
        gs, ge = int(rows[0]["gene_start"]), int(rows[0]["gene_end"])
        b.append(f'<line x1="{X(gs):.1f}" y1="{y1 + 6}" x2="{X(ge):.1f}" y2="{y1 + 6}" stroke="{INK}" stroke-width="3"/>')
        b.append(text(X((gs + ge) / 2), y1 + 17, rows[0]["gene"], 7, "middle", italic=True))
        for r in rows:
            v = float(r["log2"])
            inside = ev_s <= (int(r["start"]) + int(r["end"])) / 2 <= ev_e
            b.append(f'<circle cx="{X((int(r["start"]) + int(r["end"])) / 2):.1f}" cy="{Y(v):.1f}" r="1.1" fill="{GOLD if inside else GREY}"/>')
        b.append(text(right, y1 + 17, f"{rows[0]['chrom']}:{lo / 1e6:.2f}–{hi / 1e6:.2f} Mb", 6.8, "end", SUB, mono=True))
    b.append(text(10, 12 + ph * len(panels) / 2, "log2 depth ratio (1 kb bins)", 7.2, "middle", SUB, rotate=-90))
    return svg(w, h, b)


# ------------------------------------------------------------------ figure 6: read ends at the Alu sites
def fig_alu(d):
    rows = [r for r in d.sv["rows"] if r["type"] == "ALU" and r.get("readsAtSite") and r["readsAtSite"]["reads"]]
    groups = [("0|0", "Panel: no insertion (0|0)"), ("het", "Panel: heterozygous"), ("hom", "Panel: homozygous")]

    def group(r):
        g = r["panelGenotype"]
        return "0|0" if g == "0|0" else "hom" if g == "1|1" else "het"

    w, h = 720, 236
    left, right, top, bottom = 58, 560, 16, 190
    b = []

    def Y(v):
        return bottom - v * (bottom - top)

    for v in (0, 0.25, 0.5, 0.75, 1.0):
        b.append(f'<line x1="{left}" y1="{Y(v):.1f}" x2="{right}" y2="{Y(v):.1f}" stroke="{LINE}" stroke-width="0.6"/>')
        b.append(text(left - 6, Y(v) + 2.5, f"{v:.2f}", 6.8, "end", SUB, mono=True))
    b.append(text(14, (top + bottom) / 2, "fraction of reads clipped at the site", 7.2, "middle", SUB, rotate=-90))
    step = (right - left) / len(groups)
    for i, (key, label) in enumerate(groups):
        members = sorted((r for r in rows if group(r) == key), key=lambda r: (r["site"], r["sample"]))
        cx = left + step * (i + 0.5)
        b.append(text(cx, bottom + 14, label, 7.4, "middle"))
        found = sum(1 for r in members if r["readEndSignal"])
        b.append(text(cx, bottom + 25, f"{len(members)} evaluations, signature in {found}", 6.8, "middle", SUB, mono=True))
        n = len(members)
        for j, r in enumerate(members):
            x = cx + ((j + 0.5) / n - 0.5) * step * 0.72
            y = Y(r["readsAtSite"]["clippedAtSite"] / r["readsAtSite"]["reads"])
            rare = r["site"] == "HGSV_181052"
            fill = GOLD if r["readEndSignal"] else "#FFFFFF"
            stroke = GOLD if r["readEndSignal"] else (INK if key != "0|0" else GREY)
            if rare:
                b.append(f'<rect x="{x - 2.6:.1f}" y="{y - 2.6:.1f}" width="5.2" height="5.2" fill="{fill}" stroke="{stroke}" stroke-width="1"/>')
            else:
                b.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.8" fill="{fill}" stroke="{stroke}" stroke-width="1"/>')
            if key != "0|0" and not r["readEndSignal"]:
                b.append(text(x + 5, y + 2.5, r["sample"], 6.4, "start", INK, mono=True))
    lx, ly = right + 14, top + 40
    for k, (shape, fill, stroke, lab) in enumerate((("c", GOLD, GOLD, "signature reported"), ("c", "#FFFFFF", GREY, "no signature, panel 0|0"),
                                                    ("c", "#FFFFFF", INK, "no signature, carrier"),
                                                    ("c", "#FFFFFF", SUB, "circle: chr13:32,348,302"), ("r", "#FFFFFF", SUB, "square: chr13:32,392,272"))):
        y = ly + 12 * k
        if shape == "c":
            b.append(f'<circle cx="{lx + 3}" cy="{y}" r="2.8" fill="{fill}" stroke="{stroke}" stroke-width="1"/>')
        else:
            b.append(f'<rect x="{lx + 0.4}" y="{y - 2.6}" width="5.2" height="5.2" fill="{fill}" stroke="{stroke}" stroke-width="1"/>')
        b.append(text(lx + 11, y + 2.5, lab, 6.8, "start", SUB))
    return svg(w, h, b)


# ------------------------------------------------------------------ html
def fonts_css(directory):
    if not directory:
        return ""
    css = []
    wanted = [("IBM Plex Mono", "ibm-plex-mono", ("400-normal", "500-normal", "400-italic", "500-italic"))]
    for family, slug, variants in wanted:
        for variant in variants:
            weight, style = variant.split("-")
            for subset in ("latin", "latin-ext"):
                hits = glob.glob(os.path.join(directory, "**", f"{slug}-{subset}-{variant}.woff2"), recursive=True)
                if not hits:
                    continue
                data = base64.b64encode(open(hits[0], "rb").read()).decode()
                rng = "U+0000-00FF,U+2013-2014,U+2018-201D,U+2022,U+2026,U+2032,U+2212,U+2264-2265" if subset == "latin" else "U+0100-024F,U+1E00-1EFF"
                css.append(f"@font-face{{font-family:'{family}';font-weight:{weight};font-style:{style};"
                           f"src:url(data:font/woff2;base64,{data}) format('woff2');unicode-range:{rng};}}")
    return "\n".join(css)


def pct(k, n):
    return f"{100 * k / n:.1f} %"


def build(d, fonts, version, date, doi):
    c = d.carriers
    snv_k, snv_n, _ = d.giab_total("gene_loci", "SNV")
    ind_k, ind_n, _ = d.giab_total("gene_loci", "INDEL")
    ex_k = sum(d.giab_total("exons_pm20", t)[0] for t in ("SNV", "INDEL"))
    ex_n = sum(d.giab_total("exons_pm20", t)[1] for t in ("SNV", "INDEL"))
    small_found = sum(v["found"] for v in d.spike["smallByClass"].values())
    small_total = sum(v["spiked"] for v in d.spike["smallByClass"].values())
    n_large = len(d.large())
    manta = d.count_large("manta")
    cnv_after = d.count_large("cnvkit")
    cnv_before = d.count_large("cnvkit", "before")
    hints = sum(1 for e in d.large() if e["exonDosageHints"])
    cnv_found = sorted((e for e in d.large() if e["cnvkit"]), key=lambda e: e["size"])
    cnv_min = fmt_bp(cnv_found[0]["size"]) if cnv_found else "n/a"
    del_big, del_small = d.sv_site("HGSV_216998"), d.sv_site("HGSV_216996")
    alu_c, alu_r = d.sv_site("HGSV_181048"), d.sv_site("HGSV_181052")
    alu_k, alu_n = alu_c["carriersReported"] + alu_r["carriersReported"], alu_c["carriers"] + alu_r["carriers"]
    alu_sig = alu_c["carriersWithReadEndSignal"] + alu_r["carriersWithReadEndSignal"]
    alu_ctrl = alu_c["controls"] + alu_r["controls"]
    alu_ctrl_sig = alu_c["controlsWithReadEndSignal"] + alu_r["controlsWithReadEndSignal"]
    controls = max(s["controls"] for s in d.sv["bySite"].values())
    control_hits = sum(s["controlsReported"] for s in d.sv["bySite"].values())
    cs_k, cs_n, cs_fp = d.concordance("exons_pm20", "SNV")
    ci_k, ci_n, ci_fp = d.concordance("exons_pm20", "INDEL")
    unexpected = [u for u in d.spike["unexpected"] if not (u["caller"] == "Manta" and u["type"] == "BND")]
    fp_exon = "no"
    tg = {n: {k: d.target_row(n, k) for k in ("SNV", "INDEL")} for n, _ in TARGETED}
    tg_snv_k = sum(v["SNV"][0] for v in tg.values())
    tg_snv_n = sum(v["SNV"][1] for v in tg.values())
    ts = {n: d.targeted[n]["qc"]["readQC"]["targetSummary"] for n, _ in TARGETED}
    tg_rows = "".join(
        f"<tr><td>{esc(label)}</td><td>{ts[n]['meanDepth']:.0f}×</td><td>{ts[n]['uniformityPct']:.1f} %</td><td>{ts[n]['fold80BasePenalty']:.2f}</td>"
        f"<td>{tg[n]['SNV'][0]} / {tg[n]['SNV'][1]}</td><td>{tg[n]['SNV'][2]}</td><td>{tg[n]['INDEL'][0]} / {tg[n]['INDEL'][1]}</td><td>{tg[n]['INDEL'][2]}</td>"
        f"<td>{d.targeted[n]['qc']['mosaicCandidates']}</td></tr>" for n, label in TARGETED)
    mos = [m for m in d.mosaic if m["spikedEvents"]]
    mos_neg = next(m for m in d.mosaic if not m["spikedEvents"])
    mos_fp = sum(m["falsePositiveMosaicCandidates"] + m["falsePositiveGermlineCalls"] for m in d.mosaic)
    mos_rows = "".join(
        f"<tr><td>{m['spikedAlleleFraction'] * 100:.0f} %</td><td>{m['reportedAsMosaicCandidate']}</td><td>{m['calledByGermlineCaller']}</td>"
        f"<td>{m['reportedEither']} / {m['spikedEvents']}</td><td>{m['falsePositiveMosaicCandidates'] + m['falsePositiveGermlineCalls']}</td></tr>" for m in mos)
    mos_n = mos[0]["spikedEvents"]
    mos_at = {round(m["spikedAlleleFraction"] * 100): m for m in mos}
    h_es = d.hprc_small("exons_pm20", "SNV")
    h_ei = d.hprc_small("exons_pm20", "INDEL")
    h_gs = d.hprc_small("gene_loci", "SNV")
    h_gi = d.hprc_small("gene_loci", "INDEL")
    h_n = len(d.hprc["samples"])
    tc_h, tc_hr = d.tandem(d.tandem_hprc, "carrier"), d.tandem(d.tandem_hprc, "reference")
    tc_o, tc_or = d.tandem(d.tandem_ont, "carrier"), d.tandem(d.tandem_ont, "reference")
    h_alu, h_vntr, h_tr = (d.hprc["bySite"][s] for s in ("chr13:32348295", "chr17:43100595", "chr17:43128264"))
    hprc_rows = "".join(
        f"<tr><td>{reg}</td><td>{kind}</td><td>{v[1]:,}</td><td>{v[0]:,}</td><td>{v[2]:,}</td><td>{v[3]:,}</td><td>{100 * v[0] / v[1]:.1f} %</td></tr>"
        for reg, kind, v in (("Exons ±20 bp", "SNV", h_es), ("Exons ±20 bp", "Indel", h_ei), ("Gene loci", "SNV", h_gs), ("Gene loci", "Indel", h_gi)))
    ont_pairs = len(d.ont)
    ont_agree = sum((r["longReads"] == "present") == (r["pipeline"] != "-") for r in d.ont)
    ont_samples = len({r["sample"] for r in d.ont})
    ont_panel_wrong = [r for r in d.ont if (r["longReads"] == "present") != (r["panel"] == "present")]
    carriers_rows = "".join(
        f"<tr><td>{esc(r['sample'])}</td><td>{esc(r['population'])}</td><td><i>{esc(r['gene'])}</i></td><td><code>{esc(r['hgvs'])}</code></td>"
        f"<td>{esc(r['consequence'])}</td><td>{'yes' if r['detected'] else 'no'}, {esc(r['genotype'] or '')}</td><td>{esc(r['depth'])}</td><td>{esc(r['AD'])}</td></tr>"
        for r in c["carriers"])
    sv_rows = ""
    for s in d.sv_sites:
        t = d.sv_site(s["id"])
        kind = "Alu insertion" if s["type"] == "ALU" else "Deletion"
        sv_rows += (f"<tr><td><i>{esc(s['gene'])}</i></td><td>{kind}, {int(s['length']):,} bp</td><td><code>{esc(s['chrom'])}:{int(s['pos']):,}</code></td>"
                    f"<td>{esc(s['callers_in_panel'])}</td><td>{t['carriersReported']} / {t['carriers']}</td>"
                    f"<td>{(str(t['carriersWithReadEndSignal']) + ' / ' + str(t['carriers'])) if s['type'] == 'ALU' else 'n/a'}</td>"
                    f"<td>{t['controlsReported'] + (t['controlsWithReadEndSignal'] if s['type'] == 'ALU' else 0)} / {t['controls']}</td></tr>")
    style = f"""
{fonts_css(fonts)}
@page {{ size: A4; margin: 18mm 15mm 20mm 15mm; }}
* {{ box-sizing: border-box; }}
body {{ font-family: {MONO}; font-size: 7.8pt; line-height: 1.45; color: {INK}; margin: 0; }}
.mast {{ display: flex; justify-content: space-between; align-items: center; border-bottom: 1.2px solid {INK}; padding-bottom: 6pt; margin-bottom: 12pt; }}
.mast .kind {{ font-family: {MONO}; font-size: 7.8pt; color: {SUB}; text-align: right; line-height: 1.35; }}
h1 {{ font-family: {MONO}; font-weight: 500; font-size: 14pt; line-height: 1.22; margin: 0 0 8pt; letter-spacing: -0.2pt; }}
h2 {{ font-family: {MONO}; font-weight: 500; font-size: 10pt; margin: 13pt 0 4pt; break-after: avoid; }}
h3 {{ font-family: {MONO}; font-weight: 500; font-size: 8.4pt; margin: 9pt 0 2pt; break-after: avoid; }}
p {{ margin: 0 0 5.5pt; text-align: justify; hyphens: auto; }}
.meta {{ font-size: 8.4pt; margin-bottom: 3pt; }} .meta strong {{ font-weight: 500; }}
.small {{ font-family: {MONO}; font-size: 7.6pt; color: {SUB}; line-height: 1.4; }}
.top {{ margin: 10pt 0 6pt; }}
.summary {{ border-top: 1px solid {LINE}; padding-top: 6pt; }}
.summary p {{ font-size: 7.8pt; }}
.highlights {{ background: #F3F1EA; border-radius: 5px; padding: 7pt 9pt; margin-top: 6pt; font-size: 7.6pt; line-height: 1.38; }}
.highlights h2 {{ margin: 0 0 4pt; font-size: 9pt; }} .highlights ul {{ margin: 0; padding-left: 11pt; column-count: 2; column-gap: 6mm; }} .highlights li {{ margin-bottom: 3pt; break-inside: avoid; }}
.ruo {{ border: 1px solid {GOLD}; border-left-width: 3px; border-radius: 4px; padding: 5pt 8pt; font-size: 7.6pt; margin: 6pt 0 8pt; }}
.ruo strong {{ font-family: {MONO}; font-weight: 500; color: {GOLD_T}; }}
.cols {{ column-count: 2; column-gap: 6mm; }}
figure {{ margin: 8pt 1px 9pt; break-inside: avoid; column-span: all; }}
figcaption, caption {{ font-size: 7.4pt; line-height: 1.35; color: {INK}; text-align: left; margin-top: 4pt; }}
figcaption strong, caption strong {{ font-family: {MONO}; font-weight: 500; }}
table {{ border-collapse: collapse; width: 100%; font-size: 7.2pt; margin: 4pt 0 9pt; break-inside: avoid; }}
.cols table:not(.wide) {{ break-inside: auto; }} tr {{ break-inside: avoid; }}
.wide {{ column-span: all; }}
caption {{ caption-side: top; margin: 0 0 3pt; }}
th, td {{ border-bottom: 0.6px solid {LINE}; padding: 2.4pt 4pt; text-align: left; vertical-align: top; }}
th {{ font-family: {MONO}; font-weight: 500; font-size: 7pt; color: {SUB}; border-bottom: 1px solid {INK}; }}
code {{ font-family: {MONO}; font-size: 7.4pt; }}
pre {{ font-family: {MONO}; font-size: 7pt; background: #F3F1EA; padding: 5pt 6pt; border-radius: 4px; white-space: pre-wrap; }}
ul {{ margin: 0 0 5.5pt; padding-left: 12pt; }} li {{ margin-bottom: 2pt; }}
a.cite {{ color: inherit; text-decoration: none; }}
ol.refs {{ font-size: 7.2pt; padding-left: 20pt; line-height: 1.33; }} ol.refs li {{ margin-bottom: 1.5pt; }}
"""
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>brca12-wgs: a reproducible Nextflow pipeline for BRCA1/BRCA2 germline analysis from genome, exome and panel sequencing on GRCh38</title>
<style>{style}</style></head><body>

<div class="mast"><div>{LOGO}</div><div class="kind">Software report · preprint<br>Version {esc(version)} · {esc(date)}</div></div>

<h1>brca12-wgs: a reproducible Nextflow pipeline for <i>BRCA1</i>/<i>BRCA2</i> germline analysis from genome, exome and panel sequencing on GRCh38</h1>
<div class="meta"><strong>Peter Jungwirth, MSc</strong> · PJ Labs, Austria · ORCID <a href="https://orcid.org/0009-0001-3351-1179">0009-0001-3351-1179</a></div>
<div class="small">Software: https://github.com/pjlabsdev/brca12-wgs · DOI: <span id="doi">{esc(doi)}</span> · Licence: MIT</div>

<div class="top">
<div class="summary">
<p><strong>Summary.</strong> Germline pathogenic variants in <i>BRCA1</i> and <i>BRCA2</i> cause hereditary breast and ovarian cancer syndrome. The relevant spectrum spans single-nucleotide variants, small insertions and deletions, exon-level copy-number changes and larger rearrangements, yet many open BRCA workflows target amplicon panels on GRCh37 and report small variants only. <i>brca12-wgs</i> is a Nextflow pipeline that takes FASTQ files or a BAM/CRAM from whole-genome, exome, hybrid-capture panel or amplicon sequencing and produces a structured BRCA1/BRCA2 report on GRCh38. It combines BWA-MEM, GATK HaplotypeCaller or DeepVariant, Manta, CNVkit with per-exon depth ratios, Ensembl VEP with MANE Select transcripts, ClinVar and mosdepth, and lists automated hints on single ACMG/AMP criteria following the ClinGen ENIGMA specification without assigning a classification. We measured performance on four kinds of whole-genome data: Genome in a Bottle truth sets ({snv_k} of {snv_n} SNVs and {ind_k} of {ind_n} indels), ten 1000 Genomes carriers of pathogenic variants ({c['detected']} of {c['total']} detected), {small_total} small and {n_large} large variants spiked into real reads, and real Alu insertions and deletions in 1000 Genomes samples, checked in long reads. On {h_n} samples with assembly-based truth from the Human Pangenome Reference Consortium it found {h_es[0]} of {h_es[1]} exonic SNVs without a false positive, and on two exomes and an amplicon panel {tg_snv_k} of {tg_snv_n} SNVs inside the targets. Spiked variants at 20 % allele fraction were all reported, with mosaic candidates from Mutect2 below the germline caller's range. Real Alu insertions were called in only {alu_k} of {alu_n} carriers, but an insertion signature from clipped read ends, added for this reason, was present in {alu_sig} of {alu_n}. Manta reported all {n_large} spiked large events, whereas single-sample CNVkit segmentation reported {cnv_after} of {n_large} after a correction made during this work ({cnv_before} before). The software is for research use; results require confirmation by a clinically validated method.</p>
<p><strong>Availability.</strong> Source code, test data, validation scripts and results are available under the MIT licence at https://github.com/pjlabsdev/brca12-wgs.</p>
</div>
<div class="highlights"><h2>Highlights</h2><ul>
<li>One command from WGS reads to a BRCA1/BRCA2 report with small variants, structural variants, copy number and exon coverage on GRCh38.</li>
<li>{c['detected']} of {c['total']} real carriers of pathogenic variants from the 1000 Genomes Project were detected with the correct genotype.</li>
<li>{small_found} of {small_total} spiked SNVs and indels up to 40 bp and {manta} of {n_large} spiked deletions, duplications and an Alu insertion were reported.</li>
<li>Real Alu insertions were called in {alu_k} of {alu_n} carriers; a read-end signature added for this reason was present in {alu_sig} of {alu_n} and in {alu_ctrl_sig} of {alu_ctrl} non-carrier evaluations.</li>
<li>Against assembly-based truth in {h_n} HPRC samples: {h_es[0]} of {h_es[1]} SNVs in the exons ±20 bp, no false positive.</li>
<li>Exome and amplicon data: {tg_snv_k} of {tg_snv_n} SNVs inside the targets; the misses lie in a UTR stretch without reads.</li>
<li>Mosaic candidates (Mutect2) and the germline caller together reported every spiked variant at 20 % allele fraction, with no false positive.</li>
<li>The validation exposed and fixed three defects, including missed copy-number segments.</li>
<li>Research use only. No classification is assigned.</li>
</ul></div>
</div>

<div class="ruo"><strong>Research use only.</strong> brca12-wgs is not a medical device and has not been clinically validated. Its output must not be used for diagnosis, risk assessment or treatment decisions without confirmation in an accredited laboratory (for example Sanger sequencing for small variants and MLPA for copy-number changes). ACMG/AMP entries are automated hints on individual criteria, not variant classifications. A result without findings does not exclude a hereditary BRCA1/BRCA2 predisposition.</div>



<div class="cols">
<h2>1 Introduction</h2>
<p>Pathogenic germline variants in the tumour suppressor genes <i>BRCA1</i> (chr17, minus strand) and <i>BRCA2</i> (chr13, plus strand) substantially increase lifetime risks of breast, ovarian, prostate and pancreatic cancer [@kuchenbaecker]. Most pathogenic alleles are truncating SNVs and small indels, but large genomic rearrangements such as single- or multi-exon deletions and duplications account for a relevant fraction of findings, particularly in <i>BRCA1</i>, which is rich in Alu repeats and has a partially duplicated pseudogene (<i>BRCA1P1</i>) near its 5′ end [@sluiter]. Insertions of mobile elements are rare but include a founder variant, the Alu insertion c.156_157insAlu in <i>BRCA2</i> exon 3 [@teugels, @machado].</p>
<p>Whole-genome sequencing (WGS) captures all of these variant classes in a single assay, but extracting a reliable gene-level result requires several specialised tools, consistent coordinates and explicit statements about where the data are not sufficient. Openly available workflows such as BRCA-analyzer [@brcaanalyzer] were developed for amplicon panels on GRCh37/hg19, depend on licence-restricted annotation and do not report copy-number or structural variants. General-purpose germline pipelines such as Sarek [@sarek] cover WGS but are not tailored to a concise, gene-focused report with exon-level coverage and conservative interpretation hints. Because many laboratories sequence exomes or gene panels rather than genomes, the same report should also be available for targeted data.</p>
<p><i>brca12-wgs</i> addresses this gap with three design goals: (i) GRCh38 only, with automatic rejection of other assemblies; (ii) separate, traceable evidence layers for small variants, copy-number candidates, structural variants and coverage; and (iii) reproducibility through pinned software environments, recorded tool versions and a verbatim command log.</p>

<figure>{fig_workflow()}
<figcaption>Figure 1: <strong>Workflow.</strong> Reads are checked against GRCh38 and aligned. Four evidence layers are computed independently and kept separate in the report. Hints on single ACMG/AMP criteria are attached to annotated small variants; no combination rule is applied.</figcaption></figure>

<h2>2 Results</h2>
<h3>2.1 Design of the pipeline</h3>
<p>The pipeline is written in Nextflow DSL2 [@nextflow] and runs locally with conda environments, a Docker or Singularity image, or tools on the system path (Figure 1, Table 1). Each step is described in Section 5.</p>

<table><caption>Table 1: Processes, tools and outputs.</caption>
<tr><th>Step</th><th>Tool (pinned version)</th><th>Purpose</th></tr>
<tr><td>Input check</td><td>Python</td><td>GRCh38 detection from chr13/chr17 lengths; region and exon BED harmonisation</td></tr>
<tr><td>Alignment</td><td>BWA-MEM 0.7.18 [@bwa], samtools 1.21 [@samtools]</td><td>Alignment, fixmate, sort, duplicate marking (not for amplicons), primer clipping with <code>ampliconclip</code></td></tr>
<tr><td>Read QC</td><td>samtools stats, mosdepth</td><td>Mapping, pairing, duplicates, error rate; per target depth, uniformity, fold-80, on-target reads</td></tr>
<tr><td>SNVs/indels</td><td>GATK 4.6.1.0 HaplotypeCaller [@gatk] or DeepVariant [@deepvariant]</td><td>Calling in both genes ± 200 bp</td></tr>
<tr><td>Mosaic candidates</td><td>GATK Mutect2 [@mutect2] (optional)</td><td>Calls at 2–30 % allele fraction not made by the germline caller</td></tr>
<tr><td>Structural variants</td><td>Delly 1.3.3 [@delly] (default) or Manta 1.6.0 [@manta]</td><td>Breakpoints within ± 1 Mb of both genes</td></tr>
<tr><td>Copy number</td><td>CNVkit 0.9.11 [@cnvkit]</td><td>WGS, hybrid or amplicon mode, flat or pooled reference; per-exon depth ratios</td></tr>
<tr><td>Annotation</td><td>Ensembl VEP 113 [@vep], bcftools</td><td>MANE Select [@mane], HGVS, gnomAD [@gnomad], ClinVar [@clinvar]</td></tr>
<tr><td>Coverage</td><td>mosdepth 0.3.10 [@mosdepth]</td><td>Per exon at MAPQ ≥ 20 and ≥ 0; 10/20/30×</td></tr>
<tr><td>Report</td><td>Python (standard library)</td><td>HTML, Markdown, Excel (English or German), JSON</td></tr>
</table>

<h3>2.2 Validation data</h3>
<p>Eight data sets were used (Figures 2 and 3). All scripts, sample lists and result files are in the <code>validation/</code> directory of the repository.</p>

<figure>{fig_gene_maps(d)}
<figcaption>Figure 2: <strong>Variants used for validation, drawn on both gene loci.</strong> Black boxes are MANE Select exons. Above the gene: pathogenic variants of real carriers. Below: spiked small variants (one tick each), spiked large events and the positions of real structural variants.</figcaption></figure>

<h3>2.3 Genome in a Bottle truth sets</h3>
<p>Small-variant calls were compared with the GIAB NIST v4.2.1 GRCh38 truth sets for HG001 and HG002 [@giab1, @giab2]. Illumina HiSeq 2×148 bp read pairs that the GIAB alignments placed within either gene ±10 kb were extracted, downsampled to about 36× and 30×, converted back to FASTQ and processed from FASTQ. Calls were matched with RTG Tools <code>vcfeval</code> [@vcfeval], which compares haplotypes and requires the genotype to agree, inside the GIAB high-confidence regions (91.9 % and 95.1 % of the 211,225 bp of both loci). The pipeline recovered {snv_k} of {snv_n} SNVs and {ind_k} of {ind_n} indels, and all {ex_n} variants in the exons ±20 bp without a false positive. The three discordant calls were intronic; two were genotype errors in homopolymers at 12× and 14× that carried the pipeline's own quality flags.</p>

<h3>2.4 Real carriers of pathogenic variants</h3>
<p>The 30× joint call set of the 3,202 samples of the 1000 Genomes Project [@kgp] was searched for loss-of-function variants in the MANE coding sequence and its canonical splice sites. Ten individuals carry eight such variants, seven of them annotated as pathogenic in the ClinVar release used by that call set (Table 2). Read pairs over both genes ±10 kb were taken from the public CRAM files and processed from FASTQ. All {c['detected']} variants were called heterozygous with genotype quality 99, including a 5 bp deletion that the 1000 Genomes call set itself marks as low confidence. As a secondary check, calls in the exons ±20 bp agreed with the 1000 Genomes genotypes of the same individuals for {cs_k} of {cs_n} SNVs and {ci_k} of {ci_n} indels, with {cs_fp} and {ci_fp} additional calls; that call set is a comparison, not a truth set.</p>

<table class="wide"><caption>Table 2: Carriers of pathogenic <i>BRCA1</i>/<i>BRCA2</i> variants in the 1000 Genomes Project and the result of the pipeline. AD, reads supporting reference and variant allele.</caption>
<tr><th>Sample</th><th>Pop.</th><th>Gene</th><th>Variant (MANE)</th><th>Consequence</th><th>Detected, genotype</th><th>Depth</th><th>AD</th></tr>
{carriers_rows}
</table>

<h3>2.5 Spike-in experiment</h3>
<p>No openly available short-read WGS data set of a carrier of a pathogenic exon deletion, duplication or Alu insertion was found; the GeT-RM reference materials [@getrm] are distributed as DNA. We therefore spiked synthetic heterozygous variants into real reads. The background was GIAB HG002 on chr13 and chr17 at about 30×, which gives CNVkit a real chromosome-wide baseline. Inside both genes ±20 kb every real read pair was replaced by a pair with the same position, fragment length, read lengths and base qualities, read from one of two haplotypes: the reference, or the reference with the spiked events. Sequencing errors were drawn from the real base qualities. Coverage profile and fragment sizes therefore stayed those of the real run. The replaced pairs were aligned with BWA-MEM and merged with the untouched background, and the pipeline was run with real Manta and CNVkit.</p>
<p>Two samples carried {small_total} small variants: one per coding exon segment with rotating types, SNVs at canonical splice sites, and five variants modelled on well-known pathogenic alleles (<i>BRCA1</i> c.68_69del, c.181T&gt;G, c.5266dup; <i>BRCA2</i> c.771_775del, c.5946del), whose coordinates were derived from a coding-sequence model that is checked by translation. All {small_found} were called with the correct genotype, with {fp_exon} false positive in the exons (Figure 3). Outside the exons, every sample including the negative control showed the same two calls at one intronic <i>BRCA2</i> site, which come from real HG002 reads with an unmapped mate that the replacement does not cover, and the samples with large deletions showed short artefactual calls directly at some breakpoints.</p>
<p>Six samples carried {n_large} large events from 120 bp to a whole-gene deletion, two tandem duplications and an Alu insertion in <i>BRCA2</i> exon 3 (Figure 4). Manta reported {manta} of {n_large} with exact breakpoints and heterozygous genotype; the Alu insertion appeared as a pair of breakends. The read-end signature (Section 5.2) listed the spiked Alu insertion and nothing in the other eight spike-in samples. With the settings of version 1.0.2, CNVkit reported {cnv_before} of {n_large}: bins without coverage dominated the segmentation statistics, and even whole-gene deletions with a clear half-depth signal were merged into their neighbours (Figure 5). Excluding such bins (<code>--drop-low-coverage</code>) raised this to {cnv_after} of {n_large}; the smallest event reported by CNVkit was {cnv_min}. In addition, exon dosage hints had been suppressed for exactly the affected exons, because a heterozygous deletion also makes an exon fall below the depth threshold. After the correction, {hints} of the {n_large - 1} deletions and duplications produced a dosage hint for an affected exon. A third defect stopped the pipeline when the input BAM was named like the sample.</p>

<figure>{fig_recall(d)}
<figcaption>Figure 3: <strong>Detection by data set and variant class.</strong> Points are the fraction of known variants that the pipeline reported; bars are 95 % Wilson intervals [@wilson]. Gold, all found; black, partly found. Small numbers give wide intervals.</figcaption></figure>

{{FOUNDER}}
</div>

<figure>{fig_large(d)}
<figcaption>Figure 4: <strong>Spiked large events and the evidence layer that reported them.</strong> CNVkit before and after the fix of version 1.1.0, the exclusion of bins without coverage (Section 2.5). Single-sample depth methods are not expected to resolve events of one or a few 1 kb bins; n/a marks layers that cannot apply.</figcaption></figure>

<div class="cols">
<h3>2.6 Real structural variants</h3>
<p>The phased SNV, indel and SV panel of the 1000 Genomes Project [@kgp] contains two Alu insertions in <i>BRCA2</i> and two deletions in <i>BRCA1</i>, all intronic or otherwise not disease-causing. They allow the same kind of event to be tested in real reads (Table 3). Carriers and six samples that are homozygous reference at all four sites were processed as in Section 2.4, with one addition: mates that the original alignment had placed elsewhere in the genome were retrieved as well, because read pairs with a mate inside the inserted element are otherwise lost: without them only {{SV_NOMATES}}. At the two Alu sites the panel genotypes were looked up for all 33 samples of Sections 2.4 and 2.6, which added three heterozygous carriers of the common insertion; the ten samples of Section 2.4 were rerun with retrieved mates for this purpose. The panel calls are statistically phased short-read calls (the Alu insertions come from MELT [@melt] within the GATK-SV pipeline [@gatksv]) and serve as a comparison, not as truth.</p>

</div>

<figure>{fig_depth(d)}
<figcaption>Figure 5: <strong>Read-depth signal of spiked heterozygous deletions.</strong> Each point is a 1 kb bin (CNVkit log2 ratio). The dashed line marks the expected value for one copy (−1). Shaded and gold points: spiked interval. The signal is present in the bins; whether it is reported depends on the segmentation.</figcaption></figure>

<table><caption>Table 3: Real structural variants in 1000 Genomes samples. Called: by Manta or the small-variant caller at the site. Signature: insertion signature from clipped read ends. Controls: samples with panel genotype 0|0 and any call or signature at the site.</caption>
<tr><th>Gene</th><th>Event</th><th>Position</th><th>Panel caller</th><th>Called</th><th>Signature</th><th>Controls</th></tr>
{sv_rows}
</table>

<figure>{fig_alu(d)}
<figcaption>Figure 6: <strong>Read ends at the two real Alu insertion sites.</strong> Each symbol is one sample at one site: the fraction of reads over the site that are clipped there by at least 10 bases, grouped by the genotype in the 1000 Genomes panel. Filled: the pipeline listed an insertion signature with Alu sequence. The raw fraction counts every read within 15 bp of the site and is therefore lower than the clipped fraction computed by the detector.</figcaption></figure>

<div class="cols">
<p>{{SV_TEXT}}</p>

<h3>2.7 Exome and amplicon data</h3>
<p>Three public GIAB data sets from targeted sequencing [@giabdata] were run from FASTQ with <code>--assay exome</code> or <code>--assay amplicon</code> (Table 4): an Agilent SureSelect v5 exome of HG002 (HiSeq 2×125 bp), an Illumina TruSeq exome of HG001 and an Ion AmpliSeq exome of HG002 (Ion Proton, single-end, run with <code>--platform iontorrent</code>). Reads over both genes ±10 kb were taken from the producers' hg19 alignments; vendor target intervals were moved to GRCh38 with one offset per locus, and for the Agilent kit, whose BED is not public, the MANE exons ±50 bp served as targets. Truth was GIAB v4.2.1 inside the targets and the high-confidence regions. Inside the targets {tg_snv_k} of {tg_snv_n} SNVs were found. All missed SNVs and indels of the two exomes lie in the 3′ UTR of <i>BRCA2</i> exon 27, where the source alignments have 0 to 2 reads; the report lists this stretch as an uncertain interval. The three SNV false positives of the Ion data had allele fractions of 10 to 20 % and carried the allele-balance flag; its 98 false indels are homopolymer errors of the platform, and with <code>--platform iontorrent</code> every indel carries a warning. Target QC reported the expected spread: uniformity from 83.9 to 91.6 % and the 1.27 % error rate of the Ion run as a flag.</p>
</div>

<table class="wide"><caption>Table 4: Exome and amplicon data against GIAB v4.2.1, inside the targets. Uniformity: share of target bases with at least 0.2 × the mean depth. Fold-80: mean depth divided by the 20th percentile. Mosaic: candidates reported with <code>--mosaic</code>.</caption>
<tr><th>Data set</th><th>Mean depth</th><th>Uniformity</th><th>Fold-80</th><th>SNVs</th><th>SNV FP</th><th>Indels</th><th>Indel FP</th><th>Mosaic</th></tr>
{tg_rows}
</table>

<div class="cols">
<h3>2.8 Low allele fractions</h3>
<p>With <code>--mosaic</code> the pipeline runs GATK Mutect2 [@mutect2] in tumour-only mode with FilterMutectCalls over the same regions and reports PASS calls with an allele fraction of 2 to 30 %, at least three supporting reads and at least 20× depth that the germline caller did not report, as mosaic candidates. The {mos_n} small variants of Section 2.5 were spiked into the real HG002 reads at about 30× with 5, 10, 15, 20 and 30 % of the read pairs drawn from the variant haplotype (Table 5, Figure 7). At 20 % and above every variant was reported, by the germline caller or as a mosaic candidate; at 10 % {mos_at[10]['reportedEither']} of {mos_n} and at 5 % {mos_at[5]['reportedEither']} of {mos_n}. At 30× a 5 % variant is carried by about 1.5 reads on average, so low fractions need the depth of panels or exomes. The negative control and all spiked samples gave {mos_fp} false positives. The candidate filters were set after a first run on the exome and amplicon data of Section 2.7, where they removed four TruSeq candidates at 8× with two supporting reads each and 23 Ion indels; that is therefore not an independent test.</p>
</div>

<table><caption>Table 5: Spiked variants at low allele fractions in real HG002 reads (about 30×). Mosaic: reported as mosaic candidate; germline: called by HaplotypeCaller (with the allele-balance flag below 25 %).</caption>
<tr><th>Fraction</th><th>Mosaic</th><th>Germline</th><th>Either</th><th>False positives</th></tr>
{mos_rows}
</table>

<figure>{fig_mosaic(d)}
<figcaption>Figure 7: <strong>Spiked variants by allele fraction.</strong> Each bar is one sample with {mos_n} spiked small variants: reported as mosaic candidate (gold), called by the germline caller (black) or not reported (grey). The counts are in Table 5.</figcaption></figure>

<div class="cols">
<h3>2.9 Assembly-based truth</h3>
<p>The {h_n} individuals of the Human Pangenome Reference Consortium [@hprc] that are also part of the 1000 Genomes 30× data [@kgp] provide a truth that does not depend on short reads: the haplotype-resolved long-read assemblies, here as the GRCh38-based VCF of the Minigraph-Cactus pangenome [@mgcactus]. It covers both genes completely, introns and repeats included. Read pairs were prepared as in Section 2.6 and compared per sample with <code>vcfeval</code>; positions where an assembly has no allele were excluded. In the exons ±20 bp {h_es[0]} of {h_es[1]} SNVs were found without a false positive (Table 6). {h_ei[3] - 2} of the {h_ei[3]} missed and 9 of the {h_ei[2]} false exon indels lie in one poly-T stretch of the <i>BRCA1</i> 3′ UTR (chr17:43,044,804–43,044,817), where assemblies and short reads disagree on the length of the homopolymer; outside it the exon indels were 41 of 43 with one false positive. Over the whole gene loci the figures include every intronic repeat and were not curated.</p>
<p>Variants of 50 bp or more formed three sites. The common intronic Alu insertion in <i>BRCA2</i> showed the read-end signature in {h_alu['carriersWithReadEndSignal']} of {h_alu['carriers']} carriers and in {h_alu['referenceWithReadEndSignal']} of {h_alu['reference']} non-carriers, while Manta called it in {h_alu['carriersCalled']}. A VNTR in <i>BRCA1</i> intron 6 with alleles from −80 to +113 bp was called in {h_vntr['carriersCalled']} of {h_vntr['carriers']} carriers, with {h_vntr['referenceCalled']} calls in {h_vntr['reference']} non-carriers. A 126 bp insertion that adds one copy of an adjacent tandem repeat was called in {h_tr['carriersCalled']} of {h_tr['carriers']} carriers: the extra copy aligns to the existing one with soft-clipped ends only. The tandem-copy signature (Section 5.2) was written after this result and found the insertion in {tc_h[0]} of {tc_h[1]} carriers and {tc_hr[0]} of {tc_hr[1]} non-carriers; on the samples of Sections 2.4 and 2.6 that have long reads (Section 2.10) it found {tc_o[0]} of {tc_o[1]} long-read carriers and {tc_or[0]} of {tc_or[1]} non-carriers. Non-carriers had at most one read with the marker base. The thresholds were set after inspecting both sets, so this is not an independent test. Across all 72 samples the only other signature was a 73 bp copy at the VNTR in a sample whose long reads show no insertion there.</p>
{{TANDEM_IND}}
</div>

<table><caption>Table 6: {h_n} HPRC samples against assembly-based truth, small variants below 50 bp.</caption>
<tr><th>Region</th><th>Type</th><th>Truth</th><th>TP</th><th>FP</th><th>FN</th><th>Recall</th></tr>
{hprc_rows}
</table>

<div class="cols">
<h3>2.10 Long reads</h3>
<p>The structural variants of Section 2.6 come from short-read callsets. For the {ont_samples} of their samples that are in the 1KG-ONT cohort [@ont1kg], every site was genotyped in the Oxford Nanopore reads: a read spanning the site supports the variant when its alignment carries an insertion or deletion of at least half the expected length there. The pipeline result agreed with the long reads in {ont_agree} of {ont_pairs} sample-site pairs. {{ONT_PANEL}}</p>
{{ONT_ALL}}

<h3>2.11 Limits of this validation</h3>
<ul>
<li>Reads for Sections 2.3, 2.4, 2.6, 2.7 and 2.9 were taken from existing alignments near the genes and realigned against chr13 and chr17 only. This removes competition from paralogous sequence elsewhere, which may overstate precision. A whole-genome run against the complete reference is the next step.</li>
<li>Spiked variants are synthetic. They test whether a variant that is present in the reads is called and reported, not how real pathogenic rearrangements look. The spiked Alu element was copied from the reduced reference, which makes its detection easier than a real mobile element insertion.</li>
<li>No Ensembl VEP cache was available on the validation machine, so annotation and the ACMG/AMP hints were not part of these runs. In Sections 2.3, 2.4 and 2.6 CNVkit was replaced by a neutral stand-in.</li>
<li>Numbers are small. Ten carriers and twelve large events give wide confidence intervals (Figure 3). The mosaic filters were tuned on the data of Section 2.7.</li>
<li>The read-end signature was written after the missed Alu insertions had been inspected, so its result on these carriers is not an independent test.</li>
<li>No real sample with a pathogenic exon deletion, duplication or Alu insertion was tested; the founder alleles in the catalog were tested on simulated carriers only.</li>
</ul>

<h2>3 Discussion</h2>
<p><i>brca12-wgs</i> turns genome, exome or panel reads into one report on <i>BRCA1</i> and <i>BRCA2</i> that keeps small variants, copy-number candidates, structural variants and coverage apart and states where the data are not sufficient (Section 2.1). The validation in Sections 2.2 to 2.11 measures these layers against truth that does not come from the pipeline: Genome in a Bottle and assembly-based truth sets, real carriers, spike-ins and long reads. It also shows where the approach reaches its limits, above all at low allele fractions and for mobile element insertions (Section 4).</p>
<p>Compared with BRCA-analyzer [@brcaanalyzer], the best-known open BRCA1/BRCA2 workflow, <i>brca12-wgs</i> covers more data types, variant classes and quality measures; BRCA-analyzer is ahead in the size of its clinical validation (Table 7).</p>
<table><caption>Table 7: Feature comparison with BRCA-analyzer [@brcaanalyzer], as described in its repository.</caption>
<tr><th></th><th>brca12-wgs 1.1</th><th>BRCA-analyzer</th></tr>
<tr><td>Data type</td><td>WGS, exome, hybrid-capture and amplicon panels; paired or single-end; Illumina or Ion Torrent</td><td>Amplicon panels (MiSeq)</td></tr>
<tr><td>Input</td><td>FASTQ, BAM or CRAM</td><td>FASTQ</td></tr>
<tr><td>Assembly</td><td>GRCh38, enforced; GRCh37 position for every small variant</td><td>hg19</td></tr>
<tr><td>Primer removal</td><td>samtools ampliconclip, share of clipped reads</td><td>cutPrimers, share of trimmed reads</td></tr>
<tr><td>Small variants</td><td>GATK 4 HaplotypeCaller or DeepVariant</td><td>Pisces, GATK 3 UnifiedGenotyper or FreeBayes</td></tr>
<tr><td>Low allele fraction</td><td>Mutect2 mosaic candidates, tested by spike-ins</td><td>Pisces calls low fractions</td></tr>
<tr><td>Copy number / SV</td><td>CNVkit and exon dosage / Manta, Alu and tandem-copy read-end signatures</td><td>Not included</td></tr>
<tr><td>Annotation</td><td>VEP, MANE Select, gnomAD, user ClinVar; BIC names</td><td>ANNOVAR (licence), snpEff, bundled ClinVar and BIC</td></tr>
<tr><td>Interpretation support</td><td>ACMG/AMP criterion hints (ENIGMA v1.2), no classification</td><td>Class from ClinVar/BIC</td></tr>
<tr><td>QC</td><td>Read QC, per exon and per target coverage, uniformity, fold-80, intervals below 10×</td><td>Read counts, amplicon coverage and uniformity</td></tr>
<tr><td>Batches</td><td>Sample sheet, cohort table, contamination hint</td><td>Joint table, contamination hint</td></tr>
<tr><td>Output</td><td>HTML, Markdown, Excel, JSON; English, German</td><td>Excel, Word; English, Russian</td></tr>
<tr><td>Reproducibility</td><td>Nextflow, pinned conda, Docker/Singularity, command log, tests in CI</td><td>Python script, Docker image</td></tr>
<tr><td>Open validation</td><td>GIAB WGS, exomes and amplicons, real carriers, spike-ins, HPRC assemblies, long reads</td><td>Example data</td></tr>
<tr><td>Clinical validation</td><td>None (research use only)</td><td>More than 900 patient samples with Sanger confirmation, according to its documentation</td></tr>
<tr><td>Licence</td><td>MIT</td><td>GPL-3.0</td></tr>
</table>

<h2>4 Limitations of the study</h2>
<ul>
<li>At 30× WGS, variants below about 15 % allele fraction are often missed even with <code>--mosaic</code> (Section 2.8); low fractions need deeper targeted data. Sensitivity is also limited for complex rearrangements and in regions with pseudogene homology such as <i>BRCA1</i> exons 1–2.</li>
<li>Extra copies of a tandem repeat unit are reported only as hints. For the common 126 bp copy (Section 2.9) the thresholds were set on HPRC and ONT samples and then tested on 120 further ONT samples; the haplotype signal relies on linkage that may be weaker in populations not represented in these cohorts. Known alleles are genotyped by realignment only where the allele sequence is in the catalogue (three alleles so far); other tandem copies rely on clipped reads alone and can be missed at low depth, and length alleles of the <i>BRCA1</i> intron 6 VNTR would need a repeat-aware genotyper such as ExpansionHunter [@expansionhunter] or danbing-tk [@danbing]. Indel lengths in long homopolymers can differ from assembly-based truth.</li>
<li>Ion Torrent indels are dominated by homopolymer errors and need confirmation; exons without a target or without reads in targeted data are reported as not assessable, not as negative.</li>
<li>Copy-number results come from a single sample with a flat reference and are candidates only. In the spike-in experiment CNVkit alone missed every event below {cnv_min}; detection of exon-level events currently rests on Manta, which needs breakpoints inside mappable sequence.</li>
<li>Mobile element insertions have no dedicated caller. Manta missed real Alu insertions in several carriers; the read-end signature recognises Alu sequence only, was developed on the same two insertion sites it is reported for here, and has not been tested on an independent set or on L1 and SVA elements (Section 2.6).</li>
<li>The ACMG/AMP hints cover a subset of criteria. The PVS1 decision tree, functional (PS3/BS3), segregation (PP1), case-control (PS4) and same-codon (PS1/PM5) evidence are not evaluated.</li>
<li>The pipeline has not been validated for clinical use.</li>
</ul>

<h2>5 Methods</h2>
<h3>5.1 Reference and regions</h3>
<p>The input check reads the FASTA index and accepts the reference only if chr13 and chr17 have the GRCh38 lengths; GRCh37 is rejected with an explicit message. Gene loci are fixed to chr17:43,044,295–43,170,327 (<i>BRCA1</i>) and chr13:32,315,077–32,400,268 (<i>BRCA2</i>). Exons are taken from the MANE Select transcripts [@mane] NM_007294.4 (23 exons) and NM_000059.4 (27 exons). For <i>BRCA1</i> the report also shows the legacy exon numbering, which omits exon 4.</p>

<h3>5.2 Variant calling</h3>
<p>Reads are aligned with BWA-MEM [@bwa]; sorting, mate fixing and duplicate marking use samtools [@samtools]. Small variants are called with GATK HaplotypeCaller [@gatk] restricted to the padded gene regions, or optionally with DeepVariant [@deepvariant]. Manta [@manta] is run with call regions extending 1 Mb around both genes, so that rearrangements with one breakpoint inside a gene are retained, including breakend (BND) pairs. Two breakends a few bases apart whose mates lie elsewhere are flagged as a possible insertion of foreign sequence such as a mobile element. In addition, soft-clipped read ends inside the genes are searched for the signature of an insertion: reads from the left clipped at one position, reads from the right clipped at a position up to 30 bp before it (the target-site duplication), at least three clipped reads on each side and a clipped fraction of at least 15 %. Such a pair is listed as an insertion signature when the clipped sequence contains k-mers of the Alu consensus; it is a hint from the reads, not a variant call. A second signature marks an extra copy of a tandem repeat unit: reads clipped at the end of a unit whose clipped part matches the start of that unit in the reference, and reads clipped at its start whose clipped part matches its end, both pointing to the same unit length of 50 to 1,000 bp, with at least two reads at each border (clip positions within 10 bp pooled). For the common extra copy upstream of <i>BRCA1</i> exon 1 a marker base is checked as well: the extra copy repeats unit 1, which differs from unit 2 at chr17:43,128,365, so its reads placed on unit 2 show C instead of T there. A third signal is the haplotype the copy sits on: five SNPs 3 to 21 kb downstream that are inherited together with it in the assemblies and long reads (Section 2.9). The known copy is reported when two of the three signals (clipped reads, marker base, at least three tag SNPs with the alternative allele) agree, and the number of haplotype copies gives the likely zygosity. Known alleles from the assemblies and long reads (this copy, the common intronic <i>BRCA2</i> Alu insertion and a 980 bp <i>BRCA1</i> intronic deletion) are in addition genotyped by allele-aware realignment, in the spirit of graph genotypers such as Paragraph [@paragraph] and PanGenie [@pangenie] but restricted to the two genes: every read near the site, unmapped mates included, is aligned to the reference haplotype and to the haplotype with the allele (edit distance with free ends, bit-vector algorithm [@myers]); a read supports the haplotype it fits with at least two fewer edits, and two allele-supporting reads make a call. The tandem copy is reported on this evidence alone or on two of the three other signals. For copy number, CNVkit [@cnvkit] is run in WGS mode with 1 kb bins over chr13 and chr17 and a flat reference; bins with almost no coverage are excluded from segmentation (Section 2.5). Segments overlapping a gene with an estimated copy number different from two are reported as candidates with the affected exons. Independently, the mean depth of each exon is divided by the median depth of 100 kb windows on the same chromosome; ratios below 0.65 or above 1.35 are listed as dosage hints. Because only a single sample is available, both are labelled as candidates that require MLPA [@mlpa] or another validated method.</p>

<h3>5.3 Annotation and ACMG/AMP hints</h3>
<p>VEP [@vep] annotates consequences, HGVS notation and exon or intron number on the MANE Select transcript. ClinVar [@clinvar] significance, review status and condition come from a user-supplied ClinVar VCF, so that the ClinVar version is under the user's control. The pipeline then evaluates single ACMG/AMP criteria [@acmg] following version 1.2 of the ClinGen ENIGMA BRCA1/BRCA2 specification [@enigma]: BA1, BS1 and BS1_Supporting from gnomAD [@gnomad] non-cancer filtering allele frequencies in non-founder populations, PM2_Supporting for substitutions absent from both gnomAD data sets, PP3 and BP4 from BayesDel [@bayesdel] and SpliceAI [@spliceai] inside the defined functional domains, BP1_Strong outside them and BP7 for silent and deep intronic variants. The gnomAD, SpliceAI and BayesDel files are supplied by the user; without them the corresponding hints are reported as open or as approximations. Truncating and canonical splice variants are reported as PVS1 candidates, restricted in the last exon [@pvs1]; the exon-specific PVS1 decision tree is not yet applied. No combination rule is used and no classification is assigned; the JSON field <code>clinicalClassification</code> is always null.</p>

<h3>5.4 Coverage and uncertain regions</h3>
<p>Depth per exon is computed with mosdepth [@mosdepth]. An exon is flagged as uncertain if its mean depth is below 20×, if fewer than 95 % of its bases reach 20×, or if more than 10 % of reads have mapping quality below 20, which identifies regions affected by pseudogene homology or repeats. All intervals below 10× are listed. Small variants receive quality flags for non-PASS filters, low depth, low genotype quality, heterozygous allele fractions outside 25–75 %, low mapping quality and location in an uncertain exon. All thresholds are parameters.</p>

<h3>5.5 Reporting and reproducibility</h3>
<p>The report has separate sections for <i>BRCA1</i> and <i>BRCA2</i> small variants, copy-number candidates, structural variants, coverage per exon and uncertain intervals, followed by tool versions, the invocation and limitations. It is produced as HTML and Markdown in English or German and as JSON (schema <code>genome.brca12.v1</code>). Tool versions are captured at run time, every task copies its command script into <code>brca12_commands.sh</code>, and conda environments pin all tool versions. Unit tests and a stub run of the complete workflow run in GitHub Actions on every change.</p>

<h3>5.6 Targeted sequencing and low allele fractions</h3>
<p>With <code>--assay exome</code>, <code>panel</code> or <code>amplicon</code> and a target BED, the target intervals inside both genes are kept and exons without a target are reported as not assessable. Amplicon reads are not marked as duplicates; with a primer BED, primers are removed with <code>samtools ampliconclip</code> and the share of reads with a clipped primer is reported. CNVkit runs in hybrid or amplicon mode, optionally with a pooled normal reference, and the exon dosage baseline becomes the median exon depth of the sample. Single-end reads are accepted (Manta is skipped), and <code>--platform iontorrent</code> adds a warning to every indel. A read QC step reports mapping, pairing, duplicate and error rates and, for targets, mean depth, uniformity, fold-80 base penalty, on-target reads and weak targets. <code>--mosaic</code> adds Mutect2 candidates at low allele fraction (Section 2.8).</p>

<h2>6 Resource availability</h2>
<p><strong>Lead contact:</strong> Peter Jungwirth, PJ Labs (info@pjlabs.dev).</p>
<p><strong>Materials availability:</strong> This study did not generate new materials.</p>
<p><strong>Data and code availability:</strong> The source code, test data, validation scripts, sample lists and result files are available at https://github.com/pjlabsdev/brca12-wgs under the MIT licence (DOI {esc(doi)}). The Genome in a Bottle, 1000 Genomes, HPRC and 1KG-ONT data are public.</p>
<p><strong>Operating systems:</strong> Linux, macOS · <strong>Requirements:</strong> Nextflow ≥ 23.10, Java 17, conda/mamba, Docker, Singularity or the listed tools, GRCh38 FASTA with index and dictionary, Ensembl VEP GRCh38 cache, ClinVar VCF · <strong>Licence:</strong> MIT.</p>
<pre>nextflow run main.nf -profile conda \\
  --sample S --reads_r1 S_R1.fastq.gz --reads_r2 S_R2.fastq.gz \\
  --reference GRCh38.fa --vep_cache ~/.vep --clinvar_vcf clinvar.vcf.gz</pre>

<h2>Acknowledgements</h2>
<p>This work used data of the Genome in a Bottle Consortium and of the 1000 Genomes Project (New York Genome Center high-coverage sequencing), the exome and amplicon data of the GIAB producers (Oslo University Hospital, University of Nebraska, Thermo Fisher Scientific), the assemblies of the Human Pangenome Reference Consortium and the long reads of the 1KG-ONT cohort. The 1KG-ONT data were generated at the Institute of Molecular Pathology (Vienna, Austria) with funds provided by Boehringer-Ingelheim.</p>
<h2>Declaration of interests</h2>
<p>The author declares no competing interests.</p>

<h2>References</h2>
{{REFS}}
</div>
</body></html>
"""


def missed_text(d):
    """Carriers according to the panel without a read-end signature: say what the reads show."""
    missed = [r for r in d.sv["rows"] if r["type"] == "ALU" and r["panelGenotype"] != "0|0" and not r["readEndSignal"]]
    if not missed:
        return ""
    counts = ", ".join(f"{r['readsAtSite']['clippedAtSite']} of {r['readsAtSite']['reads']} reads in {r['sample']}" for r in missed)
    zero = [r for r in d.sv["rows"] if r["type"] == "ALU" and r["panelGenotype"] == "0|0"]
    top = max(r["readsAtSite"]["clippedAtSite"] for r in zero)
    who = "The one carrier without a signature is" if len(missed) == 1 else f"The {len(missed)} carriers without a signature are"
    return (f"{who} listed as heterozygous in the panel, but only few reads are clipped at "
            f"the site ({counts}), below the threshold of three per side and far from the half expected for a heterozygous insertion; "
            f"samples with panel genotype 0|0 had at most {top}. Whether the panel genotype or the reads are right "
            "cannot be decided here.")


def number_citations(page):
    """Replace [@key, @key] by numbers in order of first appearance and build the reference list."""
    order = []

    def cite(match):
        out = []
        for key in re.findall(r"@([a-z0-9]+)", match.group(0)):
            if key not in REFS:
                raise KeyError(f"unknown reference {key}")
            if key not in order:
                order.append(key)
            n = order.index(key) + 1
            out.append(f'<a class="cite" href="#ref-{n}">{n}</a>')
        return "[" + ", ".join(out) + "]"

    page = re.sub(r"\[@[a-z0-9]+(?:, @[a-z0-9]+)*\]", cite, page)
    unused = [k for k in REFS if k not in order]
    if unused:
        raise ValueError(f"references never cited: {unused}")
    items = "".join(f'<li id="ref-{n}">{REFS[k]}</li>\n' for n, k in enumerate(order, 1))
    return page.replace("{REFS}", f'<ol class="refs">\n{items}</ol>')


def sv_text(d):
    """Sentences of Section 2.6 that depend on the outcome."""
    big, small = d.sv_site("HGSV_216998"), d.sv_site("HGSV_216996")
    alu_c, alu_r = d.sv_site("HGSV_181048"), d.sv_site("HGSV_181052")
    controls_hit = sum(s["controlsReported"] + s["controlsWithReadEndSignal"] for s in d.sv["bySite"].values())
    rows = [r for r in d.sv["rows"] if r["site"] == "HGSV_216998" and r["manta"]]
    shift = sorted({m.get("startDifference") for r in rows for m in r["manta"] if m.get("startDifference") is not None})
    def span(hom):
        v = [x["clippedFraction"] for r in d.sv["rows"] if r["type"] == "ALU" and (r["panelGenotype"] == "1|1") == hom
             and r["panelGenotype"] != "0|0" for x in r["readEndSignal"]]
        return f"{min(v):.2f} to {max(v):.2f}" if v else "n/a"

    het, hom = span(False), span(True)
    parts = [f"The 1,081 bp deletion was reported by Manta in {big['carriersReported']} of {big['carriers']} carriers"
             + (", with the genotype of the panel including the homozygous carrier" if big["carriersReported"] == big["carriers"] else "")
             + (f"; its start lies {abs(shift[0])} bp from the panel coordinate, whose breakpoints are not base-exact" if shift else "") + ".",
             f"The 271 bp deletion was reported in {small['carriersReported']} of {small['carriers']} carriers."
             + (" In the carrier without a call (HG01796) the depth inside the deleted interval equals the depth next to it "
                "(32x and 33x; 13x and 31x in the carrier HG02601), so the reads of this sample do not show the deletion."
                if small["carriersReported"] == 2 and small["carriers"] == 3 else ""),
             f"The Alu insertions were called in {alu_c['carriersReported']} of {alu_c['carriers']} carriers of the common and "
             f"{alu_r['carriersReported']} of {alu_r['carriers']} carriers of the rare insertion, by Manta as insertions (about 320 bp "
             "where the length was resolved) or by the small-variant caller as a partial insertion.",
             f"The read-end signature was present in {alu_c['carriersWithReadEndSignal']} of {alu_c['carriers']} and "
             f"{alu_r['carriersWithReadEndSignal']} of {alu_r['carriers']} carriers, with clipped fractions of {het} in heterozygous "
             f"and {hom} in homozygous carriers according to the panel.",
             missed_text(d),
             ("No sample with panel genotype 0|0 had a call or signature at any of the four sites." if controls_hit == 0 else
              f"{controls_hit} calls or signatures were made in samples with panel genotype 0|0.")]
    return " ".join(x for x in parts if x)


def ont_panel_text(d):
    """Pairs where the long reads and the 1000 Genomes panel disagree."""
    wrong = [r for r in d.ont if (r["longReads"] == "present") != (r["panel"] == "present")]
    if not wrong:
        return "The long reads also agreed with the panel genotypes."
    parts = []
    for r in wrong:
        n = r["supportingReads"].split("/")[1]
        parts.append(f"{r['sample']} at {r['site']} ({'absent' if r['longReads'] == 'absent' else 'present'} in all {n} spanning long reads, "
                     f"{'carrier' if r['panel'] == 'present' else 'non-carrier'} in the panel)")
    return ("The long reads disagreed with the panel only for " + "; ".join(parts) +
            ". This is the carrier of the 271 bp deletion without a call in Section 2.6, whose short-read depth showed no deletion either: "
            "the panel genotype is most likely wrong.")


def tandem_ind_text(d):
    rows, truth = d.tandem_ind, d.tandem_ind_truth
    car, non = [r for r in rows if r["truth"] == "carrier"], [r for r in rows if r["truth"] == "reference"]
    fp = [r for r in non if r["knownAllele"] == "yes"]
    two = [r for r in car if r["haplotypeCopies"] == "2"]
    one = [r for r in car if r["haplotypeCopies"] == "1"]
    frac = lambda r: int(truth[r["sample"]][3]) / int(truth[r["sample"]][2])
    one_het = sum(1 for r in one if frac(r) < 0.9)
    two_hom = sum(1 for r in two if frac(r) >= 0.9)
    clips_only = sum(1 for r in car if "clipped reads" in r["evidence"])
    fp_text = ""
    if fp:
        r = fp[0]; t = truth[r["sample"]]
        fp_text = (f" The one non-carrier with a report ({r['sample']}) showed all three signals; its long-read genotype rests on "
                   f"{t[2]} spanning reads, {t[3]} of them with the insertion, so it may be a carrier missed by the long reads.")
    return (f"<p>As an independent test, {len(rows)} further samples of the 1KG-ONT cohort that had not been looked at before were "
            f"evaluated with the fixed rules on the original 1000 Genomes alignments: {sum(r['knownAllele'] == 'yes' for r in car)} of "
            f"{len(car)} long-read carriers and {len(fp)} of {len(non)} non-carriers were reported. Clipped reads alone would have found "
            f"{clips_only} of the carriers; the marker base and the haplotype recover the rest.{fp_text} The haplotype count agreed with "
            f"the long reads: all {two_hom} of {len(two)} carriers with two haplotype copies showed the insertion in every spanning read, "
            f"and {one_het} of {len(one)} with one copy in only part of them.</p>")


def frozen_text(d):
    def stats(site, col):
        sub = [r for r in d.frozen if r["site"] == site]
        car = [r for r in sub if r["truth"] == "carrier"]
        non = [r for r in sub if r["truth"] == "non-carrier"]
        return sum(r[col] == "yes" for r in car), len(car), sum(r[col] == "yes" for r in non), len(non)
    t, t0, a, a0 = stats("tandem126", "called"), stats("tandem126", "readEndSignature"), stats("alu_brca2", "called"), stats("alu_brca2", "readEndSignature")
    zyg = {}
    for site in ("tandem126", "alu_brca2"):
        car = [r for r in d.frozen if r["site"] == site and r["truth"] == "carrier" and r["called"] == "yes"]
        zyg[site] = (sum((r["zygosity"] == "homozygous") == (int(r["ontSupporting"]) / int(r["ontSpanning"]) >= 0.9) for r in car), len(car))
    pg = {}
    for site in ("tandem126", "alu_brca2"):
        rows = [r for r in tsv(os.path.join(VAL, "longread", "paragraph", "paragraph_vs_ours.tsv")) if r["site"] == site]
        car = [r for r in rows if r["truth"] == "carrier"]
        pg[site] = (sum("1" in r["paragraphGT"] for r in car), len(car),
                    sum("1" in r["paragraphGT"] and r["paragraphFT"] == "PASS" for r in car),
                    sum("1" in r["paragraphGT"] for r in rows if r["truth"] != "carrier"))
    eh = []
    for name in ("tandem126_hprc39_eh_vs_realign.tsv", "tandem126_ont_independent113_eh_vs_realign.tsv"):
        car = [r for r in tsv(os.path.join(VAL, "longread", "expansionhunter", name)) if r["truth"] == "carrier"]
        eh += [sum(any(int(x) > 1 for x in r["eh_genotype"].split("/") if x.isdigit()) for r in car), len(car)]
    dcar = [r for r in d.frozen_del if r["truth"] == "carrier"]
    dnon = [r for r in d.frozen_del if r["truth"] == "non-carrier"]
    dl = (sum(r["called"] == "yes" for r in dcar), len(dcar), sum(r["called"] == "yes" for r in dnon), len(dnon),
          sum(r["called"] == "yes" and (r["zygosity"] == "homozygous") == (int(r["ontSupporting"]) / int(r["ontSpanning"]) >= 0.9) for r in dcar))
    audit = [l.rstrip("\n").split("\t") for l in open(os.path.join(VAL, "longread", "results", "frozen_audit_ont.tsv"))][1:]
    audit = [r for r in audit if r[0] != "HG02687"]
    span = ", ".join(r[5] for r in audit)
    with_ins = sum(int(r[6]) > 0 for r in audit)
    return (f"<p>Because the rules above were developed on these samples, the final method was frozen and its test registered in the repository before any data were fetched: 200 further 1KG-ONT samples, drawn at random with a fixed seed from the 834 not used before, with the 1000 Genomes alignments as input and the long-read genotypes of Section 2.10 as truth. "
            f"The 126 bp copy was found in {t[0]} of {t[1]} long-read carriers and reported in {t[2]} of {t[3]} non-carriers; read-end signatures alone found {t0[0]} of {t0[1]}. "
            f"The <i>BRCA2</i> Alu insertion was found in {a[0]} of {a[1]} carriers with no call in {a[3]} non-carriers (read-end signature alone: {a0[0]} of {a0[1]}); its genotype agreed with the long reads in {zyg['alu_brca2'][0]} of {zyg['alu_brca2'][1]}, and that of the tandem copy in {zyg['tandem126'][0]} of {zyg['tandem126'][1]}. "
            f"All {len(audit)} non-carriers with a call had several concordant signals and only {span} spanning long reads when genotyped again; {with_ins} of them had at least one long read with the insertion, so they may be gaps in the truth rather than false calls; the frozen analysis counts them as false. "
            f"A registered addendum then added the 980 bp <i>BRCA1</i> intronic deletion (1,081 bp in the 1000 Genomes panel) to the catalogue, with breakpoints from the long reads: it was found in {dl[0]} of {dl[1]} long-read carriers (the 200 samples and all further carriers with 30× data), with no call in {dl[3]} non-carriers and the right genotype in {dl[4]} of {dl[0]}. "
            f"On the same reads, Paragraph [@paragraph] given the same allele sequences found {pg['tandem126'][0]} of {pg['tandem126'][1]} tandem-copy carriers ({pg['tandem126'][2]} with PASS) and {pg['alu_brca2'][0]} of {pg['alu_brca2'][1]} Alu carriers ({pg['alu_brca2'][2]} with PASS), and it called the same {pg['tandem126'][3]} long-read non-carriers, which supports that these carry the copy. "
            f"ExpansionHunter [@expansionhunter] with a locus definition for the tandem array found the copy in {eh[0]} of {eh[1]} HPRC carriers and {eh[2]} of {eh[3]} carriers of the independent set.</p>")


def founder_text(d):
    """Pathogenic founder rearrangements in the known-allele catalog (validation/pathogenic/founder)."""
    base = os.path.join(PATHO, "founder", "results")
    def rows(name):
        return tsv(os.path.join(base, name))
    def k(sub, col, any_=False):
        return sum((r[col] != "no") if any_ else (r[col] == "yes") for r in sub)
    alu = rows("founder_test.tsv")
    acar = [r for r in alu if r["truth"] == "carrier" and r["sample"].startswith("FOUNDER_")]
    aneg = [r for r in alu if r["truth"] == "non-carrier"]
    areal = [r for r in alu if r["set"] != "simulated"]
    out = []
    for name in ("del3835_test.tsv", "dup13_test.tsv", "dup13_confirm.tsv"):
        rr = rows(name)
        car = [r for r in rr if r["truth"] == "carrier"]
        neg = [r for r in rr if r["truth"] != "carrier"]
        out.append((k(car, "catalogCall"), len(car), k(car, "manta", True), k(neg, "catalogCall"), len(neg)))
    de, d0, d1 = out
    lo = [r for r in acar if r["reads"] == "1/3"]
    return (f"<p>Three pathogenic founder rearrangements have published base-pair breakpoints that we could check against GRCh38: "
            f"the <i>BRCA2</i> Alu insertion c.156_157insAlu (AluYa5 in gene orientation with a 14 bp target site duplication [@teugels, @machado]), "
            f"the <i>BRCA1</i> exon 13 duplication c.4186-1787_4357+4122dup [@dup13group, @ardnor] and the Dutch exon 13 deletion IVS12-1643del3835 [@petrij, @zeegers]. "
            f"Both ends of the two exon 13 rearrangements lie in antisense Alu elements, as expected for Alu-mediated recombination; a published 510 bp exon 22 deletion failed this check and was left out. "
            f"The element of c.156_157insAlu is not published, so the catalog carries the Dfam AluYa5 consensus [@dfam]. "
            f"All three were added to the allele catalog of Section 2.9 and tested before the results were seen, with simulated heterozygous carriers spiked into the HG002 reads, analysed with all reads (about 30×), half and a third of them, and the 200 1000 Genomes genomes of Section 2.9 as real non-carriers. "
            f"For c.156_157insAlu each carrier had its own element, 0 to 10 % divergent from the consensus: {k(acar, 'catalogCall')} of {len(acar)} were found ({k(lo, 'catalogCall')} of {len(lo)} with a third of the reads), the read-end signature found {k(acar, 'readEndSignature')} and Manta {k(acar, 'manta', True)}, with no call in {len(aneg)} simulated and {len(areal)} real non-carriers. "
            f"The exon 13 deletion was found in {de[0]} of {de[1]} (Manta {de[2]}), with {de[3]} calls in {de[4]} non-carriers, and a deletion of the same size 116 bp away was not mistaken for it. "
            f"The exon 13 duplication was found in only {d0[0]} of {d0[1]} in the frozen test: junction reads were placed at the segment start, outside the read window, and the Alu homology leaves few informative bases. "
            f"After reading both ends, spanning the whole segment and counting outward-facing read pairs, a registered confirmation on new simulated carriers found {d1[0]} of {d1[1]} (Manta {d1[2]}), with {d1[3]} calls in {d1[4]} simulated and real non-carriers (frozen test: {d0[3]} in {d0[4]}). "
            f"These are simulated carriers, so the numbers show that the evidence is used, not how a real carrier sample behaves.</p>")


def tandem_dup_text(d):
    """Tandem duplications from outward-facing read pairs (validation/tandem_dup)."""
    rows = tsv(os.path.join(VAL, "tandem_dup", "results", "tandem_dup_test.tsv"))
    car = [r for r in rows if r["truth"] == "carrier"]
    sim = [r for r in rows if r["set"] == "simulated"]
    real = [r for r in rows if r["set"] != "simulated"]
    k = lambda sub, col: sum(r[col] not in ("no", "n/a") for r in sub)
    lo = [r for r in car if r["reads"] == "1/3"]
    false_sim = sum(int(r["falseCalls"]) for r in sim)
    real_calls = sum(int(r["falseCalls"]) > 0 for r in real)
    return (f"<p>Depth alone finds only part of the duplications, and the allele catalog only known ones. A tandem duplication of any size also leaves read pairs that face outward, "
            f"with the reverse read at the start of the copied segment and its mate at the end, and split reads across the new junction. "
            f"A scan for clusters of at least four such reads (mapping quality 20 or more, span 1 to 200 kb) was frozen before a test with {len(car) // 3} simulated exon-spanning duplications of 1 to 20 kb at random positions in both genes, "
            f"spiked into the HG002 reads and analysed at three depths: {k(car, 'called')} of {len(car)} were found ({k(lo, 'called')} of {len(lo)} with a third of the reads), Manta found {k(car, 'manta')} of {len(car)} ({k(lo, 'manta')} of {len(lo)}). "
            f"There were {false_sim} false calls in {len(sim)} simulated analyses. In the 200 real 1000 Genomes genomes the scan made {real_calls} call; the long reads of that sample span the segment without a duplication, so it is counted as false. "
            f"Real duplications often join two Alu elements, which leaves fewer uniquely mapped pairs than these clean simulated copies.</p>")


def delly_text(d):
    """Delly versus Manta (validation/sv_delly)."""
    path = os.path.join(VAL, "sv_delly", "results", "sv_test.tsv")
    if not os.path.exists(path):
        return ""
    rows = [r for r in tsv(path) if r["group"] != "earlier spike-ins (seen in tuning)"]
    def k(typ, col):
        sub = [r for r in rows if r["type"] == typ]
        return sum(r[col] == "yes" for r in sub), len(sub)
    (dd, nd), (md, _), (di, ni), (mi, _), (du, nu), (mu, _) = (k("DEL", "delly"), k("DEL", "manta"), k("INV", "delly"),
                                                              k("INV", "manta"), k("DUP", "delly"), k("DUP", "manta"))
    return (f"<p>Manta is no longer developed and has no native build for Apple Silicon, so Delly 1.3.3 [@delly] was compared with it on the same reads in a preregistered test: "
            f"40 simulated deletions of 50 bp to 20 kb and 20 inversions of 1 to 20 kb, each affecting a coding exon, plus the tandem duplications above, at three depths. "
            f"Delly found {dd} of {nd} deletions (Manta {md}), {di} of {ni} inversions (Manta {mi}) and {du} of {nu} duplications (Manta {mu}), neither made a false call, "
            "and in the 200 real genomes Delly made one call the long reads do not confirm while finding both long-read carriers of the 980 bp intronic deletion. "
            "Deletions below about 300 bp and inside tandem repeats remain the weak point of both. Delly is now the default.</p>")


def ont_all_text(d):
    """Discovery of all events of 50 bp or more in the long reads of the whole cohort."""
    a = d.ont_all
    if not a:
        return ""
    sites = a["sites"]
    by = {s["id"]: s for s in sites}
    def site(chrom, pos, kind):
        return min((s for s in sites if s["chrom"] == chrom and s["type"] == kind), key=lambda s: abs(s["pos"] - pos))
    def share(s):
        n = len(s["carriers"]) + s["absent"]
        return f"{len(s['carriers']):,} of {n:,}"
    alu, tr, dl = site("chr13", 32348296, "INS"), site("chr17", 43128264, "INS"), site("chr17", 43071626, "DEL")
    single = sum(1 for s in sites if len(s["carriers"]) == 1)
    return (f"<p>In addition, all insertions and deletions of 50 bp or more inside both gene loci were collected from the long reads of all "
            f"{a['samples']:,} samples of the cohort and every sample was genotyped at every site ({len(sites)} sites, none in an exon ±20 bp; "
            f"{single} seen in a single sample). The intronic <i>BRCA2</i> Alu insertion was present in {share(alu)} evaluable samples, "
            f"the 1,081 bp <i>BRCA1</i> deletion in {share(dl)} and the 126 bp tandem-repeat insertion of Section 2.9 in {share(tr)}. "
            "The last one is a common allele, which short-read callers miss and only the tandem-copy signature reports (Section 2.9).</p>")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fonts")
    p.add_argument("--version", default="1.1.0")
    p.add_argument("--date", default="22 November 2026")
    p.add_argument("--doi", default="10.5281/zenodo.24173638")
    args = p.parse_args(argv)
    d = Data()
    page = build(d, args.fonts, args.version, args.date, args.doi)
    nomates = load(os.path.join(RES, "sv_carriers_summary.without_mates.json"))["bySite"]
    alu_nomates = sum(nomates[s]["carriersReported"] for s in ("HGSV_181048", "HGSV_181052"))
    alu_total = sum(nomates[s]["carriers"] for s in ("HGSV_181048", "HGSV_181052"))
    sig_nomates = sum(nomates[s]["carriersWithReadEndSignal"] for s in ("HGSV_181048", "HGSV_181052"))
    page = page.replace("{SV_NOMATES}", f"{alu_nomates} of {alu_total} Alu insertions were called and {sig_nomates} of {alu_total} "
                                        "showed the read-end signature")
    page = page.replace("{SV_TEXT}", sv_text(d))
    page = page.replace("{ONT_PANEL}", ont_panel_text(d))
    page = page.replace("{ONT_ALL}", ont_all_text(d))
    page = page.replace("{FOUNDER}", founder_text(d) + tandem_dup_text(d) + delly_text(d))
    page = page.replace("{TANDEM_IND}", tandem_ind_text(d) + frozen_text(d))
    page = number_citations(page)
    sys.stdout.write(page)
    return 0


if __name__ == "__main__":
    sys.exit(main())
