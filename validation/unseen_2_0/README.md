# Unseen measurement of brca12-wgs 2.0 (plan, fixed before the run)

Research use only. Not a clinical validation.

This plan was written and committed before any of these samples was run. The measurement is run
once on the frozen version; nothing is tuned afterwards. After it, the samples count as used.

## Frozen version

brca12-wgs main `9073396` (2.0 with the large-deletion search, PR 55, and the homopolymer strata of
`brca12-validate`, PR 56). Default settings, no `BRCA12_*` switches set.

## Samples

`samples.tsv`: all 184 individuals of the HPRC release 2 pangenome that are in the 1000 Genomes
NYGC 30x data and were not among the 39 HPRC development samples (`validation/hprc`) or the GIAB
genomes. 25 populations; 100 from the 2,504 panel, 84 from the 698 related samples.

## Truth

HPRC release 2 minigraph-cactus pangenome, GRCh38-based VCF decomposed with vcfwave
(`hprc-v2.0-mc-grch38.wave.vcf.gz`), built from haplotype-resolved long-read assemblies and
independent of short-read callers. Per sample as in `validation/hprc/hprc_eval.py`
(`prepare_truth`): small variants below 50 bp; positions with a missing allele and the surroundings
of larger variants (+/- 150 bp) are left out of the evaluated region.

## Reads and runs

The NYGC 30x CRAM of each sample, gene regions (chr17:43034295-43180327, chr13:32305077-32410268),
as aligned by NYGC (BWA-MEM, GRCh38). brca12-wgs 2.0:

- `brca12-wgs call REGION.bam OUT.vcf --reference GRCh38` for the small variants;
- the full analysis `brca12-wgs REGION.bam PREFIX --reference GRCh38` for the gene results (exon copy
  number has no control windows in a region extract and is not assessed here).

## Comparison

The original caller on the same reads: the NYGC GATK HaplotypeCaller calls of the 1000 Genomes 30x
release (`20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr{13,17}.recalibrated_variants.vcf.gz`,
FILTER PASS), the same samples, the same truth and the same evaluator.

## Measures

All numbers from `brca12-validate compare --hp-strata 10`: SNV and indel TP/FN/FP in the gene loci,
in the MANE exons +/- 20 bp, in homopolymer runs >= 10 bp and outside them, with Wilson 95 %
intervals over all samples. Gene results: any `candidate` or `pathogenic` result is listed and
checked against the truth one by one. Reported as measured, including results worse than on the
development data.
