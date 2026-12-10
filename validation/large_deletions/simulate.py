# simulate.py OUTDIR REF.fa: synthetic 30x read pairs (2x150, insert 400+-80, 0.2 % substitutions, Q37) of the
# BRCA1/BRCA2 loci +/- 600 kb and the 8 exon copy-number control windows, two haplotypes from the
# reference; haplotype B carries the event of the sample (heterozygous). One FASTQ pair per sample.
import gzip, json, os, random, sys, pysam
OUT, REF = sys.argv[1], sys.argv[2]
fa = pysam.FastaFile(REF)
panel = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../assets/exon_cnv_panel_1kg30x.json')))
WIN = [('chr17', 42_450_000, 43_770_000), ('chr13', 31_700_000, 33_000_000)]
WIN += [(c['chrom'], c['start'] - 5000, c['end'] + 5000) for c in panel['controls'].values()]
# (sample, chrom, start, end, kind) in 1-based reference coordinates; kind del or dup
EVENTS = [
    ('NEG', None, 0, 0, None),
    ('B1_WHOLE', 'chr17', 43_035_001, 43_180_000, 'del'),     # whole BRCA1, 145 kb, both ends outside the gene
    ('B2_WHOLE', 'chr13', 32_305_001, 32_410_000, 'del'),     # whole BRCA2, 105 kb
    ('B1_EX1_2', 'chr17', 43_116_501, 43_127_500, 'del'),     # BRCA1 exons 1-2 with the promoter, 11 kb
    ('B1_EX3_17', 'chr17', 43_070_001, 43_110_000, 'del'),    # BRCA1 inside the gene, 40 kb
    ('B2_EX14_16', 'chr13', 32_352_001, 32_360_500, 'del'),   # BRCA2 exons 14-16, 8.5 kb
    ('B1_DUP12', 'chr17', 43_091_001, 43_097_000, 'dup'),     # BRCA1 tandem duplication, exon 12, 6 kb
    ('B1_400K', 'chr17', 42_950_001, 43_350_000, 'del'),      # 400 kb around BRCA1
]
rnd = random.Random(7)
COMP = str.maketrans('ACGTN', 'TGCAN')
def rc(s): return s.translate(COMP)[::-1]
def mutate(s):
    s = list(s)
    for i in range(len(s)):
        if rnd.random() < 0.002:
            s[i] = rnd.choice([b for b in 'ACGT' if b != s[i]])
    return ''.join(s)
def reads(seq, depth, name, f1, f2, n0):
    n = int(len(seq) * depth / 300)
    q = 'F' * 150
    k = n0
    for _ in range(n):
        ins = max(200, int(rnd.gauss(400, 80)))
        if len(seq) < ins + 1:
            continue
        p = rnd.randrange(0, len(seq) - ins)
        frag = seq[p:p + ins]
        if frag.count('N') > 10:
            continue
        a, b = frag[:150], rc(frag[-150:])
        if rnd.random() < 0.5:
            a, b = b, a
        k += 1
        f1.write(f'@{name}:{k}/1\n{mutate(a)}\n+\n{q}\n')
        f2.write(f'@{name}:{k}/2\n{mutate(b)}\n+\n{q}\n')
    return k
for sample, ch, s, e, kind in EVENTS:
    f1 = gzip.open(f'{OUT}/{sample}_R1.fastq.gz', 'wt', compresslevel=3)
    f2 = gzip.open(f'{OUT}/{sample}_R2.fastq.gz', 'wt', compresslevel=3)
    k = 0
    for c, ws, we in WIN:
        ref = fa.fetch(c, ws, we).upper()
        k = reads(ref, 15, 'A', f1, f2, k)                      # haplotype A
        hb = ref
        if ch == c and ws < s and e <= we:
            a, b = s - 1 - ws, e - ws
            hb = ref[:a] + ref[b:] if kind == 'del' else ref[:b] + ref[a:b] + ref[b:]
        k = reads(hb, 15, 'B', f1, f2, k)                       # haplotype B
    f1.close(); f2.close()
    print(sample, k, 'pairs', flush=True)
