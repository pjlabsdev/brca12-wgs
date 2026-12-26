# Switches

Environment variables the program reads. The run log header lists every switch with its default and
every one that is set (`environment_set`).

## Switches for the user

| Variable | Default | Effect |
|---|---|---|
| `BRCA12_LANG` | system language | `de` or `en`: language shown first on the result page (`BRCA12_WGS_LANG` is read as well) |
| `BRCA12_IO_RETRIES` | 6 | retries after an I/O error on the FASTQ input before BW-E015 |
| `BRCA12_TRACE` | none | positions followed in detail, as `--trace` ([run log](log.md)) |

## Switches that can change the result

Each switch restores the behaviour before a measured change, so that its effect can be checked
again. After the change is confirmed on unseen data, the switch is removed in the following release.

| Variable | Default | Effect |
|---|---|---|
| `BRCA12_SUBC` | on | `0`: MAPQ of the own aligner without competing chains |
| `BRCA12_RESCUE` | on | `0`: no mate rescue; `old`: rescue of every mate |
| `BRCA12_MAPQ` | new | `old`: MAPQ and pairing before they followed minimap2 |
| `BRCA12_PARTIAL` | 0.5 | share of bases below which a single-piece mate counts as partly aligned |
| `BRCA12_PARTIAL_MATE` | rule | `1`: the partner of a partly aligned mate always gets MAPQ 0; `0`: never |
| `BRCA12_PARTIAL_KEEP` | 0.45 | a partly aligned mate in a proper pair covering this share keeps its partner's MAPQ |
| `BRCA12_DIAG` | on | `0`: no single-diagonal alignment in tandem repeats |
| `BRCA12_SNV_SB` | on | `0`: no filter `SB` (heterozygous SNV with SOR > 3 and alt reads below 30 %) |
| `BRCA12_TRACT` | on | `0`: indels in homopolymer runs of 10 bases and more come from the pair-HMM only, not from the run lengths the reads show |
| `BRCA12_PHASE` | on | `0`: the reads of a homopolymer run are not split by chromosome with the heterozygous SNVs their pairs cover |
| `BRCA12_RUN_PRIOR` | on | `0`: homopolymer runs are called without what 130 genomes show for each run (how common each length is, how often reads show it wrongly) |
| `BRCA12_PANEL` | on | `0`: the TA repeat region in BRCA1 (chr17:43100501-43100710) is called by the pair-HMM only, without the known sequences of the region |
| `BRCA12_CLIP` | on | `0`: no candidates from read ends the aligner cut off (duplications and deletions of 10 to 100 bases) |
| `BRCA12_LOW_GQ` | on | `0`: no filter `GQ` for uncertain genotypes and no list of repeats (`PREFIX.repeats.tsv`, `repeats` in the JSON), and no list of what "no pathogenic variant found" leaves open |
| `BRCA12_MISMAP` | 5.0 | log10 a read can argue for one allele over another; `0` turns the cap off |
| `BRCA12_STUTTER_CAP` | 2.0 | log10 a read can argue against an indel allele in a repeat tract of 10 bp or more |
| `BRCA12_SV_FLANK` | 250000 | bp around each gene in which deletions and inversions are searched from read pairs and split reads (also aligned from FASTQ); `0`: only the gene region (gene +/- 2 kb from FASTQ) |
| `BRCA12_CNV_GATE` | on | `0`: exon copy number without the GC gate |
| `BRCA12_LIFT37` | on | GRCh37 BAM/CRAM (hs37d5, hg19) are lifted to GRCh38 while they are read; `0`: refused (BW-E019) |

## Debugging and tests

| Variable | Effect |
|---|---|
| `BRCA12_DEBUG_POS`, `BRCA12_DEBUG_ALL` | caller details for one position on stderr (with read names) |
| `BRCA12_RUN_FILE` | other table of known run lengths (format of `assets/brca12_run_lengths.tsv`), for leave-one-out measurements |
| `BRCA12_PANEL_FILE` | other list of known sequences for the repeat region (sequence, tab, count per line), for leave-one-out measurements |
| `BRCA12_TEST_IO_FAULT` | test hook: one injected I/O error after N records |
| `BRCA12_WGS_COMMIT` | set at build time by the release workflow: the commit shown in the run log |
