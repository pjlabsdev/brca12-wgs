# Small variants as VCF

    brca12-wgs call BAM|CRAM OUT.vcf --reference REF.fa [--regions BED] [--padding 200] [--sample NAME]

SNVs and indels in the gene regions (+/- padding) with the own caller (pair-HMM over candidate
haplotypes from the alignments and local assembly), written as VCF. This is the caller of the
[analysis](run.md) without annotation; the validation against GIAB uses it.
