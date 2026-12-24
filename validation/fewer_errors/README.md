# Fewer errors in long repeats (after 2.0.0)

Research use only. Not a clinical validation.

What the steps `BRCA12_TRACT` and `BRCA12_PANEL` ([call](../../docs/manual/call.md)) change, measured
against assembled genomes and against GIAB, with GATK HaplotypeCaller on the same reads. *main* is
the state before (0e7cfed).

## Samples

222 genomes of the HPRC release 2 with 1000 Genomes 30x reads: 130 for the development
(`development.txt`), 92 for the check (`check.txt`). All of them were already used for the
measurement of 2.0 or its development, so they are **not unseen data**: the check genomes were not
looked at while the steps were built, but they are no basis for a claim about new samples. The
check was run twice: the second time after a fault in the refinement of the repeat region, found by
a unit test, was corrected on the development genomes.

## Truth

`raw_truth.py` builds the truth from the raw pangenome VCF, whose alleles are the assembly sequences.
The measurement of 2.0 used the same pangenome decomposed with vcfwave, which writes some alleles in
a form that does not give back the assembly sequence; numbers here and there are therefore not
comparable. The evaluator now compares groups of more than 10 records by whole chromosomes; before,
it counted them as errors even when the sequences were equal, for every caller.

## Result

Gene loci, TP / FN / FP (`results/hprc.tsv`, also for the exons and by homopolymer):

| Genomes | Type | main | new | GATK |
|---|---|---|---|---|
| development, 130 | SNV | 28118 / 263 / 189 | 28307 / 74 / 53 | 28133 / 248 / 173 |
| development, 130 | indel | 10195 / 1291 / 522 | 10910 / 576 / 505 | 10386 / 1100 / 632 |
| check, 92 | SNV | 20364 / 211 / 140 | 20510 / 65 / 39 | 20404 / 171 / 98 |
| check, 92 | indel | 7289 / 977 / 364 | 7764 / 502 / 370 | 7477 / 789 / 413 |

Errors (FN + FP) on the check genomes: 1692 before, 976 now, GATK 1471. False indels alone did not
fall there (364 before, 370 now). In the exons +/- 20 bp there is little left to gain: SNV
1481 / 0 / 0, indel 161 / 4 / 4 (before 159 / 6 / 4).

On the development genomes the known sequences of the repeat region were used without those of the
sample itself (`BRCA12_PANEL_FILE`); the check genomes are not in the list at all.

GIAB v4.2.1 HG002-HG004, NovaSeq 30x, PCR-free and PCR-plus, six runs (`results/giab.tsv`): indel
errors 25 before, 9 now; SNV errors 6 before, 2 now. The same table has HG002 and HG005 against their
assemblies.

## What is left

Indel errors on the check genomes that lie in homopolymer runs of 10 bases and more, by what the
reads that span the run say (`results/runs_check.tsv`):

| Reads | main | new | GATK |
|---|---|---|---|
| refute the truth, more than 10000 : 1 | 197 | 199 | 201 |
| prefer another length, 10 to 10000 : 1 | 144 | 173 | 145 |
| do not decide | 519 | 232 | 508 |
| no read shows the length | 9 | 8 | 9 |

The first row has the same size for three callers: there the assembly is probably one base off, and
no caller can gain. Where the reads do not decide, short reads do not hold the answer. A tenth of
the errors of *main* is therefore out of reach on these data.

## Time

`brca12-wgs call` takes about a third of the time (pair-HMM shares the columns of equal haplotype
starts, same result): median of 3 runs on 4 cores, HG00097 7.6 to 2.7 s, HG00126 19.6 to 6.1 s,
HG00133 16.9 to 5.9 s.

## Off switches

`BRCA12_TRACT=0 BRCA12_PANEL=0` gives the VCF of *main* byte for byte (HG001 PCR-free, HG004
PCR-plus, and 12 check genomes against *main* with the faster pair-HMM).

## Commands

    raw_truth.py REF.fa RAW.chr13.vcf.gz RAW.chr17.vcf.gz SAMPLES.txt TRUTH
    repeat_haplotypes.py REF.fa TRUTH development.txt chr17 43100500 43100710 > brca1_repeat_haplotypes.tsv
    run_lengths.py table REF.fa BAMS TRUTH development.txt
    brca12-wgs call S.bam S.vcf --sample S
    brca12-validate compare --sample S --calls S.vcf --truth TRUTH/S.truth.vcf --truth-bed TRUTH/S.truth.bed \
        --regions assets/brca12_regions.bed --exons assets/brca12_exons.bed --reference REF.fa \
        --outdir RUN/S/cmp --hp-strata 10
    table.py check check.txt main=RUN_MAIN new=RUN_NEW gatk=RUN_GATK
    run_lengths.py errors REF.fa BAMS TRUTH check.txt RUN_MAIN RUN_GATK RUN_NEW
