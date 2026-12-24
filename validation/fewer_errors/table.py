"""Sums the summary.json files of brca12-validate compare. Research use only.

    table.py NAME SAMPLES.txt CALLER=CMPDIR [CALLER=CMPDIR ...]     (CMPDIR/SAMPLE/cmp/summary.json)
"""
import collections, json, sys

name, samples = sys.argv[1], open(sys.argv[2]).read().split()
for x in sys.argv[3:]:
    caller, d = x.split("=")
    n = collections.defaultdict(lambda: [0, 0, 0])
    for s in samples:
        for r in json.load(open(f"{d}/{s}/cmp/summary.json"))["results"]:
            for i, k in enumerate(("TP", "FN", "FP")):
                n[r["region"], r["type"]][i] += r[k]
    for k in sorted(n):
        print(name, len(samples), caller, *k, *n[k], sep="\t")
