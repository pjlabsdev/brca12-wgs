# Analysis

    brca12-wgs INPUT.bam|INPUT.cram OUTPREFIX --reference REF.fa [--exons BED] [--regions BED] [--trace LIST]
    brca12-wgs R1.fastq.gz R2.fastq.gz OUTPREFIX --reference REF.fa [--threads N] [--trace LIST]

One run from a whole-genome BAM, CRAM or FASTQ pair to the result of BRCA1 and BRCA2 on GRCh38.

- **FASTQ:** the reads of the gene regions and of the exon copy-number control windows are found by
  genome-unique 31-mers and aligned inside the program (own aligner, from hla-wgs) to
  `OUTPREFIX.bam` with index; then the analysis below runs on that BAM.
- **Analysis:** exon coverage and read statistics, small variants (own caller with local assembly),
  HGVS on the MANE Select transcripts with ClinVar and gnomAD, exon copy number against 80 reference
  genomes with the GC gate, structural variants and insertion signatures, and the result per gene.

Before the first read the program checks the input, its index, the reference and its `.fai`, and that
the output folder can be written ([error codes](errors.md) BW-E010 to BW-E020). FASTQ input survives
short I/O errors (pause, reopen, continue; `BRCA12_IO_RETRIES`).

Written: `OUTPREFIX.tsv`, `.variants.tsv`, `.exons.tsv`, `.sv.tsv`, `.json`, `.html` (see
[output](../output-2.md)), the [report part](report.md) `OUTPREFIX.report.json` and the
[run log](log.md) `OUTPREFIX.log.jsonl` / `.log.txt`.

`--trace chr17:43064827,BRCA2_ex11` (or `BRCA12_TRACE`) writes the genotype likelihoods and the outcome
of every variant site within 10 bp of a named position to the run log.
