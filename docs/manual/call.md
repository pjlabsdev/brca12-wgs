# Small variants as VCF

    brca12-wgs call BAM|CRAM OUT.vcf --reference REF.fa [--regions BED] [--padding 200] [--sample NAME]

SNVs and indels in the gene regions (+/- padding) with the own caller (pair-HMM over candidate
haplotypes from the alignments and local assembly), written as VCF. This is the caller of the
[analysis](run.md) without annotation; the validation against GIAB uses it.

The candidate clusters are called in parallel on all cores (`RAYON_NUM_THREADS=N` limits the number);
the output does not depend on the number of threads.

## Long repeats

Two kinds of places are not read from the alignments alone, because aligners place reads there at
will:

- **Homopolymer runs of 10 to 60 bases** (`src/tract.rs`). Every read that shows a flank of the run
  says how many bases it saw. How often a read shows one base too many or too few depends on the
  length of the run, on the direction of the read and on the library; the first two come from a
  table measured on 130 genomes, the last one is estimated for each sample from its own runs. The
  most likely pair of lengths replaces the indels of the pair-HMM in the run. SNVs that only appear
  because reads of another length were aligned without a gap are dropped. Two more sources help to
  decide. A read pair that covers a certain heterozygous SNV outside the repeats belongs to one of
  the two chromosomes, so the lengths can be read for each chromosome (`src/phase.rs`,
  `BRCA12_PHASE=0` switches it off). And `assets/brca12_run_lengths.tsv` says for each run how common
  each length is on the assembled chromosomes of 130 genomes and how often reads show this run
  wrongly (`BRCA12_RUN_PRIOR=0`). A rare or new length is still called when the reads show it.
- **The TA repeat region in an intron of BRCA1** (chr17:43100501-43100710, `src/panel.rs`), longer
  than a read. The read pairs are scored against 98 known sequences of the region
  (`assets/brca1_repeat_haplotypes.tsv`, from 204 assembled chromosomes); the best pair is then
  changed one repeat step at a time as long as the reads ask for it. Reads that fit no known
  sequence come from other TA repeats of the genome and are left out.

**Variants the aligner cut off.** At a duplication or deletion of 10 to 100 bases the aligner often
cuts off the end of the read instead of writing the gap. Where at least three reads end at the same
place and the cut ends lie on the reference at one other place within 100 bases, the duplication or
deletion between the two is a candidate like those of the alignments. `BRCA12_CLIP=0` switches this
off.

**Uncertain stays uncertain.** A genotype that may well be wrong gets FILTER `GQ`: GQ below 60 for a
heterozygous and below 20 for a homozygous genotype; an indel in a homopolymer run whose length has a
GQ below 30, is over 23 bases or is shown by fewer than 8 reads; everything in the TA repeat region and in other tandem repeats (unit of
2 to 6 bases) of 36 bases and more. A repeat the reads do not decide is also listed when the
reference is stated there: `--repeats FILE.tsv` writes one line per repeat with the lengths, the
reads for each, the GQ, `certain` or `uncertain` with the reason, and the next best lengths (columns in
[Output](../output-2.md)). `BRCA12_LOW_GQ=0` switches filter and list off. The limits come from 130
genomes: `validation/certainty`.

Records of the two repeat steps have FS and SOR 0.000. `BRCA12_TRACT=0` and `BRCA12_PANEL=0` switch the
steps off ([switches](switches.md)); the measurements are in `validation/fewer_errors` and
`validation/run_lengths`.
