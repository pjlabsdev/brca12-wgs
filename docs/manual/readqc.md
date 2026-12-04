# Read statistics

    brca12-wgs readqc BAM|CRAM [--reference REF.fa] [--regions REGIONS.bed] [--padding 200]

Read statistics over the calling regions (gene regions +/- padding) like `samtools stats`: reads,
mapped and properly paired share, duplicates, MAPQ 0, insert size, error rate, read length, base
quality. As JSON on stdout.
