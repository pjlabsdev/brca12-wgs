# Validation program

    brca12-validate compare --sample S --calls CALLS.vcf.gz --truth TRUTH.vcf.gz \
        --truth-bed CONFIDENT.bed --regions assets/brca12_regions.bed \
        --exons assets/brca12_exons.bed --reference GRCh38.fa --outdir DIR [--targets TARGETS.bed] [--hp-strata N] [--repeats REPEATS.tsv]
    brca12-validate collect --out TABLE.tsv [--region gene_loci] [--runtimes TIMES.tsv] SAMPLE=DIR ...

`brca12-validate` is the second program of the repository, also in Rust (`src/bin/brca12-validate.rs`).
Every validation number in the README, the function figure, the paper and the pull requests comes
from it. It replaces `validation/giab_benchmark.py`, which needed RTG vcfeval, bcftools and Python.

## compare

Measures a call VCF (the program writes one with `brca12-wgs call BAM OUT.vcf`) against a truth VCF
inside BRCA1/BRCA2:

- Regions: the confident regions of the truth set intersected with the gene loci (`gene_loci`) and
  with the MANE exons +/- 20 bp (`exons_pm20`), as before.
- Records: only calls with FILTER `PASS` or `.`, only genotypes with an ALT allele.
- Matching is haplotype-aware: truth and call records closer than 50 bp form one group. A subset of
  the calls matches a subset of the truth when both give the same pair of haplotype sequences over
  the group, so the genotype must agree and different ways of writing the same indel match. The
  largest matching subsets win; ties go to more matched calls. Records that only cancel each other
  (a deletion plus the same insertion) add nothing. Groups with more than 10 records on one side
  fall back to exact allele matching.
- Matching sees every record within 2 kb of the genes, also outside the confident regions, so a match
  across the region border counts (truth inside the region, call just outside).
- `--hp-strata N` adds two regions: `gene_loci_hp`, the homopolymer runs of at least N bp in the
  gene region (one base wider on each side, so a left-aligned insertion counts by its padding base),
  and `gene_loci_not_hp`, the rest of the gene region. Like the GIAB stratifications it only splits
  the counts; `gene_loci` and `exons_pm20` stay as they are. On the 39 HPRC genomes 554 of 672 indel
  FN and 255 of 323 indel FP lie in runs of at least 10 bp. Where at least 4 short reads span such a
  run, the reads give the length of the call in 116 and the length of the HPRC truth in 25 of 141
  differing groups; the truth there is mostly one base off.
- `--repeats REPEATS.tsv` (from `brca12-wgs call --repeats`) asks how often a statement that passes as
  certain is wrong. Calls whose only filter is `GQ` count as called, and `DIR/certainty.tsv` splits
  calls (right, wrong) and truth records (found, missed) into `certain` and `uncertain`: marked with
  `GQ`, or for a missed variant in a repeat listed as uncertain or under a call with `GQ`. `records.tsv`
  gets a column `stated` with the same words.
- Result: `DIR/summary.tsv` and `DIR/summary.json` (TP, FP, FN, recall and precision with Wilson 95 %
  intervals, F1, per region and type) and `DIR/records.tsv` with every record, its verdict and its
  group, so each count can be traced to the variants behind it.

## Agreement with RTG vcfeval

On the call VCFs of all development runs (509 runs: GIAB HG001 to HG007, HiSeq and NovaSeq, and 39
HPRC genomes, several caller and aligner settings) the counts equal RTG vcfeval 3.13 in 507 runs
(`validation/results/validate_vs_vcfeval.tsv`): GIAB 205 of 205 with vcfeval's default, HPRC 302 of
304 with `vcfeval --ref-overlap`.

- Without `--ref-overlap` vcfeval cannot combine two overlapping truth records on different
  haplotypes. HPRC truth writes a two-allele indel in a homopolymer that way (for example
  chr17:43044816 TTT>T 1|0 and chr17:43044817 TT>T 0|1), and vcfeval then counts the matching
  1/2 call as one FP and two FN. `brca12-validate` matches it, as vcfeval with `--ref-overlap` does.
- The two remaining runs are HG02572 with two discarded caller settings: 14 indels within 140 bp
  of an AT repeat at chr17:43100544. Groups with more than 10 records on one side use exact allele
  matching, which finds 2 and 4 matches fewer than vcfeval there.

## collect

Builds one table from many `compare` results: `SAMPLE=DIR`, where `DIR/benchmark/summary.json` comes
from `compare` and `DIR/SAMPLE.exons.tsv` from `brca12-wgs`. Columns: sample, SNV TP/FN/FP, indel
TP/FN/FP, exon errors (exons whose rounded copy number is not 2; empty without copy-number panel) and
the run time from `--runtimes` (columns `sample`, `runtime_s`). The last row `all` sums the samples.
The tables in `validation/results` are written this way.
