# Analysis

    brca12-wgs INPUT.bam|INPUT.cram OUTPREFIX [--exons BED] [--regions BED] [--trace LIST]
    brca12-wgs R1.fastq.gz R2.fastq.gz OUTPREFIX [--threads N] [--trace LIST]

One run from a whole-genome BAM, CRAM or FASTQ pair to the result of BRCA1 and BRCA2 on GRCh38.

**No reference genome needed, for BAM, CRAM and FASTQ.** The part of GRCh38 (hs38d1) the analysis
reads is built into the program ([built-in reference](build-refpack.md), 0.7 MB): the gene regions
+/- 250 kb, the paralogous decoy loci of the FASTQ path, which 31-mers of these windows occur once in
the whole genome, and the names, lengths and MD5 of all contigs. `--reference GRCh38.fa` (with `.fai`)
is still accepted and gives the same result, byte for byte. A CRAM file is read with the built-in
part: its header must be GRCh38 (length and M5 of every known contig, else BW-E019), every block
inside the built-in part is checked by its MD5, and a read whose bases would come from outside it
stops the run (BW-E017); only the chromosome-wide depth baseline counts such reads, without their
bases. A BAM aligned to another assembly (chr13 or chr17 of another length) is refused (BW-E019).

- **FASTQ:** the reads of the gene regions and of the exon copy-number control windows are found by
  genome-unique 31-mers and aligned inside the program (own aligner, from hla-wgs) to
  `OUTPREFIX.bam` with index; then the analysis below runs on that BAM.
- **Analysis:** exon coverage and read statistics, small variants (own caller with local assembly),
  HGVS on the MANE Select transcripts with ClinVar and gnomAD, exon copy number against 80 reference
  genomes with the GC gate, structural variants and insertion signatures, and the result per gene.

Before the first read the program checks the input, its index, the reference and its `.fai` (when given), and that
the output folder can be written ([error codes](errors.md) BW-E010 to BW-E020). FASTQ input survives
short I/O errors (pause, reopen, continue; `BRCA12_IO_RETRIES`).

Written: `OUTPREFIX.tsv`, `.variants.tsv`, `.exons.tsv`, `.sv.tsv`, `.json`, `.html` (see
[output](../output-2.md)), the [report part](report.md) `OUTPREFIX.report.json` and the
[run log](log.md) `OUTPREFIX.log.jsonl` / `.log.txt`.

`--trace chr17:43064827,BRCA2_ex11` (or `BRCA12_TRACE`) writes the genotype likelihoods and the outcome
of every variant site within 10 bp of a named position to the run log.
