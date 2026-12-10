#!/usr/bin/env python3
"""Median wall and CPU time of the small-variant step, brca12-wgs 2.0 against GATK HaplotypeCaller.

usage: call_time.py RUNS.tsv > results/call_time_2.0.tsv
RUNS.tsv: round, sample, tool, wall_s, user_s, sys_s (bash time of each run, see results/call_time_2.0_runs.tsv)
"""
import csv
import statistics
import sys

rows = list(csv.DictReader((l for l in open(sys.argv[1]) if not l.startswith("#")), delimiter="\t"))
meta = {"brca12": ("2.0 release candidate", "4 (rayon)"), "gatk": ("4.6.1.0", "4 (--native-pair-hmm-threads 4)")}
print("# small-variant step on the reads over both genes, 5 development HPRC genomes x 3 rounds, alternating, no other load")
print("tool\tversion\tthreads\tsamples\truns\twall_s_median\tcpu_s_median")
for tool in ("brca12", "gatk"):
    r = [x for x in rows if x["tool"] == tool]
    wall = statistics.median(float(x["wall_s"]) for x in r)
    cpu = statistics.median(float(x["user_s"]) + float(x["sys_s"]) for x in r)
    print(f"{tool}\t{meta[tool][0]}\t{meta[tool][1]}\t{len({x['sample'] for x in r})}\t{len(r)}\t{wall:.2f}\t{cpu:.2f}")
