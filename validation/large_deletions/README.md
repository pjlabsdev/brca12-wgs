# Large deletions (brca12-wgs 2.0)

Whole-gene and multi-exon deletions whose breakpoints lie outside the gene region. Before this test
the program read only the gene regions for read pairs and split reads (and from FASTQ aligned only
gene +/- 2 kb), so a deletion of a whole gene was seen only as halved depth ("not assessable").
Now deletions are searched in 250 kb around each gene (`BRCA12_SV_FLANK`, 0 = as before).

## Simulated samples

`simulate.py OUTDIR GRCh38.fa` writes one FASTQ pair per sample: 30x read pairs (2 x 150 bp, insert
400 +/- 80 bp, 0.2 % substitutions, base quality 37) of BRCA1/BRCA2 +/- 600 kb and the eight exon
copy-number control windows, from two haplotypes of the reference; haplotype B carries the event
(heterozygous). Seed 7, so the files are the same on every run. Events: none (NEG), whole BRCA1
(145 kb), whole BRCA2 (105 kb), BRCA1 exons 1-2 with the promoter (11 kb), BRCA1 inside the gene
(40 kb), BRCA2 exons 14-16 (8.5 kb), a BRCA1 tandem duplication of exon 12 (6 kb) and 400 kb
around BRCA1.

    python simulate.py fq GRCh38.fa                     # needs pysam
    brca12-wgs fq/S_R1.fastq.gz fq/S_R2.fastq.gz out/S --reference GRCh38.fa

Synthetic reads have an even coverage, unlike real libraries, so the exon copy number is often held
back by its GC gate on them; these samples test the read-pair and split-read evidence.

`simulated.tsv`: result per gene and structural-variant findings of `main` before the change and of
this version. Events found: 4 of 7 before, 7 of 7 now; NEG without a finding in both.

## GIAB NovaSeq 30x (no false findings, small variants unchanged)

`giab_novaseq.tsv`: HG001-HG007 from FASTQ against the whole reference (hs38d1), before and after,
small variants against GIAB v4.2.1 with `brca12-validate compare` (calls from `brca12-wgs call` on the
aligned BAM). Gene results are the same, no structural-variant finding in either; SNV false
positives in the gene loci HG003 2 to 1 and HG006 5 to 4, everything else equal; exons +/- 20 bp
without error. With `BRCA12_SV_FLANK=0` all result files and the BAM of HG001 are byte-identical to
`main`.
