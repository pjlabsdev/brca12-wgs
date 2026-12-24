"""Wrong calls that pass as certain: does GATK HaplotypeCaller state the same alleles? Research use only.

    gatk_agrees.py SAMPLES.txt NEWDIR GATKDIR     (DIR/SAMPLE/records.tsv from brca12-validate compare --repeats)
"""
import collections, sys


def alleles(f):
    out = []
    for k in f[5].replace("|", "/").split("/"):
        if k in ".0":
            continue
        r, a, p = f[3], f[4].split(",")[int(k) - 1], int(f[2])
        while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
            r, a = r[:-1], a[:-1]
        while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
            r, a, p = r[1:], a[1:], p + 1
        if a != "*":
            out.append((f[1], p, r, a))
    return collections.Counter(out)


def rows(d, s):
    return [l.split("\t") for l in open(f"{d}/{s}/records.tsv").read().splitlines()[1:]]


samples, new, gatk = open(sys.argv[1]).read().split(), sys.argv[2], sys.argv[3]
same = total = 0
for s in samples:
    g = sum((alleles(f) for f in rows(gatk, s) if f[0] == "call"), collections.Counter())
    for f in rows(new, s):
        if f[0] == "call" and f[6] == "no" and f[8] == "1" and f[10] == "certain":
            total += 1
            same += all(g[k] == n for k, n in alleles(f).items())
print(f"{len(samples)} samples: {total} wrong calls stated as certain, GATK states the same alleles in {same}")
