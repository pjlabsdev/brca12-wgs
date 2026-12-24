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
  because reads of another length were aligned without a gap are dropped.
- **The TA repeat region in an intron of BRCA1** (chr17:43100501-43100710, `src/panel.rs`), longer
  than a read. The read pairs are scored against 98 known sequences of the region
  (`assets/brca1_repeat_haplotypes.tsv`, from 204 assembled chromosomes); the best pair is then
  changed one repeat step at a time as long as the reads ask for it. Reads that fit no known
  sequence come from other TA repeats of the genome and are left out.

Records of these two steps have FS and SOR 0.000. `BRCA12_TRACT=0` and `BRCA12_PANEL=0` switch the
steps off ([switches](switches.md)); the measurement is in `validation/fewer_errors`.
