"""Known sequences of a window on the chromosomes of many samples, with counts (the reference is
always in the list). Writes assets/brca1_repeat_haplotypes.tsv. Research use only.

    repeat_haplotypes.py REF.fa TRUTHDIR SAMPLES.txt chr17 43100500 43100710 > OUT.tsv

TRUTHDIR: output of raw_truth.py; needs samtools on the PATH.
"""
import collections, subprocess, sys

ref, truth, samples, c, a, b = sys.argv[1:4] + [sys.argv[4], int(sys.argv[5]), int(sys.argv[6])]
R = "".join(subprocess.run(["samtools", "faidx", ref, f"{c}:{a + 1}-{b}"], capture_output=True, text=True, check=True).stdout.split("\n")[1:]).upper()
count = collections.Counter({R: 0})
for s in open(samples).read().split():
    bed = [l.split() for l in open(f"{truth}/{s}.truth.bed")]
    if not any(x[0] == c and int(x[1]) <= a and int(x[2]) >= b for x in bed):
        continue
    v = [l.rstrip().split("\t") for l in open(f"{truth}/{s}.truth.vcf") if l[0] != "#"]
    for k in (0, 1):
        cur, q = a, ""
        for f in v:
            p, r, al = int(f[1]) - 1, f[3], f[4]
            if f[0] != c or p < a or p >= b or f[9].split("|")[k] == "0":
                continue
            if p < cur:
                r, al, p = r[cur - p:], al[cur - p:], cur
            q += R[cur - a:p - a] + al
            cur = p + len(r)
        count[q + R[cur - a:]] += 1
for q, n in sorted(count.items(), key=lambda x: (-x[1], x[0])):
    print(f"{q}\t{n}")
