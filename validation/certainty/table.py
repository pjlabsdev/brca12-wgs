"""Sums the certainty.tsv files of brca12-validate compare --repeats. Research use only.

    table.py NAME SAMPLES.txt CALLER=CMPDIR [CALLER=CMPDIR ...]     (CMPDIR/SAMPLE/certainty.tsv)
"""
import collections, sys

name, samples = sys.argv[1], open(sys.argv[2]).read().split()
for x in sys.argv[3:]:
    caller, d = x.split("=")
    n = collections.defaultdict(lambda: [0] * 4)
    for s in samples:
        for l in open(f"{d}/{s}/certainty.tsv").read().splitlines()[1:]:
            f = l.split("\t")
            for i in range(4):
                n[tuple(f[:3])][i] += int(f[3 + i])
    for k in sorted(n):
        print(name, len(samples), caller, *k, *n[k], sep="\t")
