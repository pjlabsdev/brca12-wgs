# Depth per base

    brca12-wgs depth BAM|CRAM chrom:start-end [--reference REF.fa] [--min-mapq 20] [--no-mate-overlap]

Depth at every base (1-based positions) like mosdepth per base, or with `--no-mate-overlap` like
`samtools depth -a`. A check tool.
