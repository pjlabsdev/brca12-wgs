# Exon coverage

    brca12-wgs coverage BAM|CRAM [--reference REF.fa] [--exons EXONS.bed] [--min-mapq 20]

Depth per exon like mosdepth (MAPQ filter, flags 0x704 skipped, overlapping mates counted once):
name, mean depth and bases at 10x, 20x and 30x, tab-separated on stdout. A check tool for the
coverage part of the [analysis](run.md).
