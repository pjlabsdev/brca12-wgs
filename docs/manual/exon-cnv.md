# Exon copy number

    brca12-wgs exon-cnv BAM|CRAM [--reference REF.fa] [--depths-only]

Exon copy number against the panel of 80 1000 Genomes 30x genomes (hidden Markov model over the exons
of each gene) as JSON, without allele balance and without the GC gate of the [analysis](run.md).
`--depths-only` prints the mean depth of every exon and control window.
