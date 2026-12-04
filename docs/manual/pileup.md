# Bases at one position

    brca12-wgs pileup BAM|CRAM chrom:pos [--reference REF.fa]

Debugging: every read at one position with name, flags, strand, MAPQ, base and base quality on
stdout, and the counts per base and strand (MAPQ 20 or more) on stderr. Read names appear here, so the
output is not meant to be shared.
