# Filter SB: SNVs with the alternative allele on one strand

Development measurement of the filter `SB` (heterozygous SNV, strand odds ratio SOR > 3 and the
alternative allele in fewer than 30 % of the reads; `BRCA12_SNV_SB=0` turns it off). It was built
after the unseen measurement of 2.0 (`validation/unseen_2_0`) had shown twice as many SNV false
positives as GATK HaplotypeCaller in the gene loci (304 against 151). That data set is used up, so
the filter was measured on development data only:

- **HPRC, 38 genomes**: the 39 development genomes of `validation/hprc`, reads from the 1000 Genomes
  NYGC 30x CRAMs over both genes, truth from HPRC release 2
  (`hprc-v2.0-mc-grch38.wave.vcf.gz`, prepared as in `validation/unseen_2_0`). HG03492 is not in
  release 2, so 38 remain. Compared: brca12-wgs 2.0 as frozen for the unseen measurement (9073396,
  `frozen`), the same with the filter (`sb`) and the NYGC GATK HaplotypeCaller calls of the same
  individuals (`gatk`, PASS only).
- **GIAB HG003 to HG007**: NovaSeq 30x as in `validation/giab_novaseq`, GIAB v4.2.1, without
  (`old`) and with the filter (`new`).

Every table was written by `brca12-validate collect` from `brca12-validate compare` results
(`--hp-strata 10`); the last row `all` sums the samples.

| set | region | SNV TP / FN / FP | indel TP / FN / FP |
|---|---|---|---|
| HPRC 38, frozen | gene loci | 7411 / 37 / 69 | 2387 / 204 / 118 |
| HPRC 38, with SB | gene loci | 7411 / 37 / 29 | 2387 / 204 / 118 |
| HPRC 38, GATK HC | gene loci | 7408 / 40 / 26 | 2398 / 193 / 145 |
| HPRC 38, frozen and with SB | exons +/- 20 bp | 567 / 0 / 0 | 52 / 3 / 3 |
| HPRC 38, GATK HC | exons +/- 20 bp | 567 / 0 / 0 | 54 / 1 / 1 |
| GIAB HG003-HG007, without and with SB | gene loci | 974 / 0 / 3 | 163 / 4 / 5 |

The filter removed 40 of the 69 SNV false positives and no true call. Most of them were G>T or C>A
next to poly-A/T runs with the alternative reads on one strand at about 20 % allele fraction.
With `BRCA12_SNV_SB=0` the output is byte-identical to the frozen version (checked on HG00438 and
HG02080). These are development numbers; the next unseen measurement will test the filter.
