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
bases. A BAM or CRAM of another assembly than GRCh38 or GRCh37 is refused (BW-E019).

**GRCh37 input** (hs37d5 with `17`, hg19 with `chr17`, recognised by the lengths of chr13 and chr17)
is lifted to GRCh38 while it is read, and the whole analysis runs on GRCh38: the program holds the
ungapped blocks between the two sequences of chr13 and chr17 (999 blocks). A read inside one block
moves by the offset of that block (its CIGAR stays valid), and so do its mate and SA positions; a read
across a block border is left out and counted (run log, `input.lift` in PREFIX.json). The result page
and PREFIX.json name the input assembly. Both genes lie each inside one block (BRCA1 +1,847,983 bp,
BRCA2 -574,137 bp), so the genes, exons and calling regions are lifted whole. **Limit:** to the right
of BRCA1 (GRCh38 chr17:43.22-43.30 Mb) GRCh38 has about 75 kb of sequence GRCh37 lacks, and several
small gaps; there the search for large deletions from read pairs and split reads (gene +/- 250 kb)
sees no reads or only pieces for GRCh37 input. A pair whose two reads lay close together in GRCh37
but fall into two blocks is left out (`input.lift.pairs_split_by_block_border`), since in GRCh38 it
would look like a deletion. Measured on the 7 GIAB samples (HG001-HG007), aligned once to GRCh38 and
once to GRCh37 (hg19) from the same FASTQ: the same result per gene, every small variant of the
GRCh38 run found again with the same genotype and filter; extra in GRCh37 only 0 to 7 variants
upstream of BRCA1 (chr17:43,128,190-43,153,628, outside the exons: reads of the copy GRCh37 lacks),
and on every sample deletion signals between 43.23 and 43.32 Mb (pairs already discordant in
GRCh37). Treat findings in chr17:43.12-43.33 Mb from GRCh37 data with care. A CRAM file on GRCh37 is read with the built-in GRCh37
windows (header checked against hs37d5 and hg19, length and M5). FASTQ input does not depend on any
assembly. `BRCA12_LIFT37=0` refuses GRCh37 input as before.

- **FASTQ:** the reads of the gene regions and of the exon copy-number control windows are found by
  genome-unique 31-mers and aligned inside the program (own aligner, from hla-wgs) to
  `OUTPREFIX.bam` with index; then the analysis below runs on that BAM.
- **Analysis:** exon coverage and read statistics, small variants (own caller with local assembly),
  HGVS on the MANE Select transcripts with ClinVar and gnomAD, exon copy number against 80 reference
  genomes with the GC gate, structural variants and insertion signatures, and the result per gene.

Before the first read the program checks the input, its index, the reference and its `.fai` (when given), and that
the output folder can be written ([error codes](errors.md) BW-E010 to BW-E020). FASTQ input survives
short I/O errors (pause, reopen, continue; `BRCA12_IO_RETRIES`).

Written: `OUTPREFIX.tsv`, `.variants.tsv`, `.exons.tsv`, `.sv.tsv`, `.repeats.tsv`, `.json`, `.html` (see
[output](../output-2.md)), the [report part](report.md) `OUTPREFIX.report.json` and the
[run log](log.md) `OUTPREFIX.log.jsonl` / `.log.txt`.

`--trace chr17:43064827,BRCA2_ex11` (or `BRCA12_TRACE`) writes the genotype likelihoods and the outcome
of every variant site within 10 bp of a named position to the run log.
