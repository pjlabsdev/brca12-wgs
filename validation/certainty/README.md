# How often is a certain statement wrong?

Research use only. Not a clinical validation.

Since this step a genotype that may well be wrong carries FILTER `GQ`, and a repeat the reads do not
decide is listed as uncertain, also when the reference is stated there
([call](../../docs/manual/call.md)). The question here is therefore not only how many errors there
are, but how many of them pass as certain. *main* is the state before (48ed5c2), which marked
nothing; GATK HaplotypeCaller is shown without marks, too.

## Samples and truth

The 130 development and 92 check genomes and GIAB HG002-HG004 of
[fewer_errors](../fewer_errors/README.md), with the same truth. The limits were set on the
development genomes; the check genomes were run with them, but they are **not unseen data** (used
before for the steps of `fewer_errors` and for 2.0).

## Result

Gene loci, SNVs and indels together (`results/certainty.tsv`, there also by type and for the exons).
Wrong: calls that differ from the truth plus variants of the truth that are missed. Every record counts once, so the sums differ by a few from the
tables of `fewer_errors`, where a record with an SNV and an indel allele counts in both types.

| Samples | Caller | Wrong, stated as certain | Wrong, marked as uncertain | Right calls marked |
|---|---|---|---|---|
| check, 92 | main | 972 | 0 | 0.0 % |
| check, 92 | new | 179 | 770 | 7.1 % |
| check, 92 | GATK | 1470 | 0 | 0.0 % |
| development, 130 | main | 1204 | 0 | 0.0 % |
| development, 130 | new | 252 | 938 | 7.1 % |
| development, 130 | GATK | 2143 | 0 | 0.0 % |
| GIAB HG002-HG004, 6 runs | main | 11 | 0 | 0.0 % |
| GIAB HG002-HG004, 6 runs | new | 1 | 8 | 4.6 % |

The price: 7.1 % of the right calls on the check genomes are marked as uncertain, too, nearly all of
them in long repeats.

## What still passes as certain and is wrong

On the check genomes 68 calls and 111 missed variants. GATK, which reads the same data with another
program, states the same alleles in 56 of the 68 calls (`gatk_agrees.py`; development genomes 116 of
129) and misses 91 of the 111 variants, too (110 of 123). Typical is a run of 19 T at chr17:43044805:
13 reads show 18 and 14 reads show 19 bases, the assembly has 18 on both chromosomes. There the reads
contradict the assembly; which of the two is wrong cannot be proven with these data. None of the
wrong statements left in the exons +/- 20 bp of the check genomes lies elsewhere than in this run.

In GIAB one wrong certain statement is left: chr17:43084901 C>G in HG003 (9 of 50 reads), which the
benchmark does not have.

## Read ends the aligner cut off

A 32-base duplication in an intron of BRCA2 (chr13:32383102) is carried by 87 of the 222 HPRC genomes;
main missed it in 30 of them, the new version in none. In GIAB HG003 it is now homozygous as in the
benchmark (before: heterozygous). Missed indels: 502 to 483 on the check genomes, 576 to 561 on the
development genomes; false indels 370 and 370, 505 and 506.

## Off switches

With `BRCA12_CLIP=0 BRCA12_LOW_GQ=0` the calls are byte-identical to those of main (12 check genomes, the six GIAB runs, two GRCh37 genomes).

## Again

    brca12-wgs call S.bam S.vcf --repeats S.repeats.tsv
    brca12-validate compare --sample S --calls S.vcf --repeats S.repeats.tsv --truth TRUTH/S.truth.vcf \
        --truth-bed TRUTH/S.truth.bed --regions assets/brca12_regions.bed \
        --exons assets/brca12_exons.bed --reference GRCh38.fa --outdir OUT/S
    python3 table.py check ../fewer_errors/check.txt new=OUT

For main and GATK `--repeats` was given an empty file. On the development genomes the known sequences
of the repeat region were used without those of the sample itself (`BRCA12_PANEL_FILE`).
