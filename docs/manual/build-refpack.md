# Built-in reference

    brca12-wgs build-refpack GRCh38.fa OUT.pack.gz [--regions BED]
        [--grch37 hs37d5.fa --hg19 hg19.fa]

BAM and FASTQ need no reference genome: the program carries the part of GRCh38 it reads, built by
this command from a GRCh38 FASTA with `.fai` (hs38d1, the reference of the validation) into
`assets/grch38_brca12.pack.gz`, which is compiled into the program. Results with the built-in
reference are byte-identical to results with `--reference hs38d1.fa`.

The pack holds:

- the contig table (names, lengths and MD5 of all 2580 contigs), for the header of the FASTQ BAM and
  the check of CRAM headers (M5);
- the sequence of every window the analysis reads: the gene regions +/- 250 kb (the FASTQ targets of
  both settings of `BRCA12_SV_FLANK`, which also hold the calling regions, the transcripts for HGVS
  and the exon windows of the copy-number GC gate) and the paralogous decoy loci of the FASTQ path;
  the gene windows with 10 kb more, so that reads at their border are known in full when a CRAM file
  is read without FASTA; 282 windows, 2.47 Mb;
- one bit per position of these windows: whether the 31-mer starting there occurs once in the whole
  reference (the read filter of the FASTQ path);
- for GRCh37 input ([lifted to GRCh38](run.md)): the ungapped + strand blocks between the two
  sequences of chr13 and chr17, computed by the command itself (`src/liftblocks.rs`: 32-mers that
  occur once in each sequence, joined along a diagonal, extended over single differences, at least
  100 bases long; 999 blocks), the contig tables of hs37d5 and hg19 with length and MD5, and the
  hs37d5 sequence of the GRCh37 windows (the GRCh38 windows on chr13/chr17 lifted, 10 kb more), for
  reading a GRCh37 CRAM without FASTA;
- the decoy loci per FASTQ target set (default and `BRCA12_SV_FLANK=0`), keyed by a checksum of the
  target 31-mers.

Other regions (`--regions`) or other values of `BRCA12_SV_FLANK` for FASTQ input need `--reference`
(BW-E019). CRAM files are read with the pack through a patched noodles-cram
(`vendor/noodles-cram/PATCH.md`): every contig of the CRAM header gets its full length, the GRCh38
bases where the pack has them and byte 0 elsewhere; a slice that touches byte 0 is not checked by its
MD5, all others are. A read with byte 0 in its bases is used for depth only, otherwise the run stops
(BW-E017). The run log header
names the pack with its size and CRC-32 under `reference` when no FASTA is given.
