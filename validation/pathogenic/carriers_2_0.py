#!/usr/bin/env python3
"""Carriers of pathogenic variants (carriers_1000g.tsv) with brca12-wgs 2.0: one row per carrier.

usage: carriers_2_0.py RUNS_DIR GATK_TSV > results/carriers_2.0.tsv

RUNS_DIR/SAMPLE/SAMPLE.json is the result of `brca12-wgs REGION.bam SAMPLE --reference GRCh38.fa`
on the NYGC 30x CRAM over BRCA1/BRCA2 +/- 250 kb (chr17:42784295-43430327, chr13:32055077-32660268).
GATK_TSV: sample, chrom, pos, ref, alt, FILTER, genotype of the carrier in the 1000 Genomes 30x
GATK HaplotypeCaller call set (20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr{13,17}).
"""
import json
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
runs, gatk_tsv = sys.argv[1], sys.argv[2]
gatk = {}
for line in open(gatk_tsv):
    f = line.rstrip("\n").split("\t")
    gatk[f[0]] = (f[5], f[6]) if len(f) > 6 and f[5] else ("-", "-")
print("# brca12-wgs 2.0 on the 1000 Genomes carriers of pathogenic BRCA1/BRCA2 variants (carriers_2_0.py)")
print("sample\tgene\thgvs_c\tresult\tgenotype\tnamed\tnamed_as_expected\tother_gene\tgatk\tgatk_pass")
for line in open(os.path.join(here, "carriers_1000g.tsv")):
    if line.startswith("#") or not line.strip():
        continue
    s, run, pre, pop, gene, chrom, pos, ref, alt, hgvs_c = line.rstrip("\n").split("\t")[:10]
    d = json.load(open(os.path.join(runs, s, f"{s}.json")))
    res = {g["gene"]: g["result"] for g in d["genes"]}
    v = [x for x in d["variants"] if x["chrom"] == chrom and x["pos"] == int(pos) and x["ref"] == ref and x["alt"] == alt]
    v = v or [x for x in d["variants"] if (x.get("hgvs_c") or "").endswith(":" + hgvs_c)]
    named = v[0]["hgvs_c"] + (" " + v[0]["hgvs_p"] if v[0].get("hgvs_p") else "") if v else "-"
    gt = v[0]["zygosity"] if v else "not called"
    other = "BRCA2" if gene == "BRCA1" else "BRCA1"
    filt, ggt = gatk.get(s, ("-", "-"))
    gtext = "not called" if filt == "-" else f"{ggt}, {filt}"
    print("\t".join([s, gene, hgvs_c, res[gene], gt, named, "yes" if v and v[0]["hgvs_c"].endswith(":" + hgvs_c) else "no",
                     res[other], gtext, "yes" if filt == "PASS" else "no"]))
