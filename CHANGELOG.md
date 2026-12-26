# Changelog

## Unreleased

- Homopolymer runs with fewer errors: read pairs are assigned to one of the two chromosomes by the heterozygous SNVs they cover (`src/phase.rs`, off with `BRCA12_PHASE=0`), and each run is called with what 130 development genomes show for it: how common each length is and how often reads show it wrongly (`assets/brca12_run_lengths.tsv`, off with `BRCA12_RUN_PRIOR=0`). Wrong statements in the gene loci, certain and uncertain together: 949 to 848 on 92 check genomes (GATK HaplotypeCaller 1470), 1190 to 1112 on 130 development genomes (each measured without itself in the table). Those that pass as certain stay about the same: 179 to 181 and 252 to 251. On six GIAB runs certain ones stay at 1 and uncertain ones go from 8 to 10, the two more in samples prepared with PCR. Run time unchanged. Details: `validation/run_lengths`.
- "No pathogenic variant found" no longer sounds complete when it is not: the statement of the gene, the text per cancer type and the report part (certainty `partial`) now name what is not ruled out, and the result page says "no finding, incomplete" instead of a green "no finding"; that is exon deletions and duplications when the exon copy number was not determined, variants in uncertain exons, and variants at coding places the reads do not decide (new JSON key `not_ruled_out` per gene; off with `BRCA12_LOW_GQ=0`). On 222 HPRC genomes no gene was reported as pathogenic or to confirm, and no coding place was left undecided.
- The report part for Genome (`PREFIX.report.json`) now says what stays uncertain: a key finding with the number of variants whose genotype the reads do not settle and of repeats they do not decide, their number per gene next to the PASS variants, and a table of each. The schema stays `genome.report.v1`; with `BRCA12_LOW_GQ=0` findings, tables and limits are the ones before this change.
- Uncertain is now said: a genotype that may well be wrong carries FILTER `GQ` (low genotype quality, or in a repeat the reads do not decide), and every repeat checked is listed with lengths, reads and next best answer in the new file `PREFIX.repeats.tsv`, the uncertain ones also in the JSON (`repeats`, an additional key) and on the Details tab, also where the reference is stated. Statements in the gene loci that pass as certain and differ from the truth: 972 to 179 on 92 check genomes (GATK HaplotypeCaller without marks 1470), 1204 to 252 on 130 development genomes, 11 to 1 on six GIAB runs (HG002-HG004). The price: 7.1 % of the right calls are marked, too, nearly all of them in long repeats. A pathogenic variant with this filter counts as a finding that needs confirmation, as with the other filters; the count of small variants per gene leaves marked ones out. Off with `BRCA12_LOW_GQ=0`; `brca12-wgs call --repeats FILE.tsv` and `brca12-validate compare --repeats` give the same for single steps. Details and what is left: `validation/certainty`.
- Duplications and deletions of 10 to 100 bases that the aligner cut off instead of aligning are now candidates of the caller (off with `BRCA12_CLIP=0`). A 32-base duplication in an intron of BRCA2 (chr13:32383102), missed in 30 of the 87 HPRC genomes that carry it, is found in all of them. One indel more is called wrong on the development genomes, none on the check genomes.
- Fewer errors in long repeats: the length of homopolymer runs of 10 to 60 bases is read off the reads directly, with the slippage of the sample measured (`src/tract.rs`, off with `BRCA12_TRACT=0`), and the TA repeat region in an intron of BRCA1 (chr17:43100501-43100710) is called with known sequences of the region (`src/panel.rs`, `assets/brca1_repeat_haplotypes.tsv`, off with `BRCA12_PANEL=0`). SNV and indel errors in the gene loci against assemblies: 1692 to 976 on 92 check genomes (GATK HaplotypeCaller 1471), 2265 to 1208 on 130 development genomes (GATK 2153); GIAB HG002-HG004, PCR-free and PCR-plus: indel errors 25 to 9, SNV errors 6 to 2. New records of these steps have FS and SOR 0.000. Details and what is left: `validation/fewer_errors`.
- Small variants in about a third of the time: the pair-HMM computes the part that haplotypes share only once; the result stays the same.
- `brca12-validate`: groups of more than 10 records are compared by whole chromosomes. Before, they were counted as errors even when the sequences were equal, for every caller. The assembly truth is now built from the raw pangenome VCF: the vcfwave form used for the 2.0 report does not always give back the assembly sequence, so the HPRC numbers of that report will be corrected with the next version.
- GRCh37 input: the blocks between GRCh38 and GRCh37 are now computed from the two sequences by `build-refpack` itself (`src/liftblocks.rs`, 999 blocks) instead of being taken from the UCSC chain file hg38ToHg19, which is free for non-commercial use only; the option `--chain` is gone. In the windows the analysis reads, chr13 is the same and chr17 differs in 5,350 of 830,033 bases, none in the gene loci, nearly all upstream of BRCA1 where GRCh37 lacks sequence. Full runs of 8 GRCh37 30x genomes of the 1000 Genomes Project (BRCA regions): gene, variant and exon tables byte-identical, in the JSON only the counts of lifted and left-out reads differ. No release had the UCSC blocks.
- `CONTRIBUTING.md` and issue forms for bug reports, feature requests and validation requests; the README says which validation data are wanted most.
- README: a "Quickstart" box and a section "Why this is different" at the top, so that a first visitor sees in a few lines how to start and what the tool does better; every number there also stands in the tables further down (test `tests/readme_top.rs`).
- Workflow page in English, as the main page: `docs/ablauf.html` is now English (English is the base language of all PJ Labs reports, German the second language) and the German page moves to `docs/ablauf.de.html`. Both have the same schema, sections and numbers and link to each other. `tests/ablauf_de.rs` checks that both pages stay in step and that no German text is left on the English page; `tests/ablauf.rs` checks the German wording against the code on `docs/ablauf.de.html`.
- Software report: the smallest lettering of the figures is 6.6 pt in the printed A4 PDF (before 6.1 pt); boxes and plot widths of the figures make room for it, and no label touches another or leaves its box. The released application note is unchanged.
- Result page and workflow page: gold as text uses the design system's accent text colour (#7A5A16 light, #D4AE5C dark, at least 4.5:1); dark mode of the result page uses the design system tokens.
- Result page: the head cell "Input" breaks between file, assembly and reference first and never inside a word; a wrapped part is indented under its text (the same in all four PJ Labs tools).
- Result page, report and workflow page: the input line reads file · assembly · reference (built
  in, or the FASTA given), the same in brca12-wgs, hla-wgs, kir-wgs and lpa-wgs; the workflow page
  and the software report name GRCh37 input (lifted to GRCh38) and no longer ask for a reference.
- Update in the program itself: `brca12-wgs update` downloads the newest release of this system from GitHub and replaces the program files in its folder (the reference and the results stay); `brca12-wgs update --check` only looks (exit code 10 = newer release). At the start of a run in a terminal the program asks (3 s at most, `[y/N]`) and after the update runs the same command again with the new version; without a terminal nothing is asked and nothing goes to the network. `BRCA12_NO_UPDATE=1` switches the check off. Before, only the start file could update. Manual page `docs/manual/update.md`. The result files are unchanged.
- No reference genome needed, for BAM, CRAM and FASTQ: the part of GRCh38 (hs38d1) the analysis
  reads is built into the program (`assets/grch38_brca12.pack.gz`: gene regions +/- 250 kb
  with 10 kb more, the decoy loci of the FASTQ path, 282 windows with 2.47 Mb of sequence, which
  31-mers of these windows occur once in the whole genome, and names, lengths and MD5 of all 2580
  contigs). `--reference` stays possible and gives the same result: all result files of the 7 GIAB
  BAMs and FASTQ pairs are byte-identical with and without `--reference` and with v2.0.0, and of 7
  GIAB CRAMs with and without `--reference`. CRAM is read through noodles-cram 0.102.0 with two
  changes (`vendor/noodles-cram/PATCH.md`: a slice whose reference contains unknown bases is not
  checked by MD5, and a substitution on an unknown base stays unknown); the CRAM header must match GRCh38 (length and M5), slices inside the built-in part
  are checked, and a read whose bases would come from outside it stops the run (BW-E017) except for
  the chromosome-wide depth baseline. A BAM or CRAM of another assembly is refused (BW-E019). The
  start files no longer ask for a reference; the MCP tool `run_start` takes `reference` as optional.
  New command `brca12-wgs build-refpack GRCh38.fa OUT.pack.gz` builds the pack (40 s).
- GRCh37 BAM and CRAM (hs37d5, hg19): the reads are lifted to GRCh38 while they are read (ungapped
  blocks between the two sequences on chr13 and chr17, built into the pack); a read across a block
  border is left out and counted. Results, page and log name the input assembly (`input.assembly`,
  `input.lift`). A GRCh37 CRAM is read without FASTA too (hs37d5 windows and the hs37d5/hg19 contig
  tables with MD5 in the pack, 1.29 MB in all). Limit: to the right of BRCA1 GRCh38 has about 75 kb
  that GRCh37 lacks, so the search for large deletions there sees fewer reads. `BRCA12_LIFT37=0`
  refuses GRCh37 as before. The single steps `call`, `sv`, `readqc` and `exon-cnv` take the
  sequence from the built-in pack for GRCh37 input as `run` does, the read QC too when
  `--reference` names a GRCh37 FASTA (stopped before with hs37d5 names), and positions in
  blocks that overlap in GRCh37 (chr17:41.38-41.47 Mb) are placed through every containing block;
  a supplementary alignment must lie whole in one block. HG00096 GRCh37 BRCA slices: all result
  files equal with and without `--reference`.
- GRCh37 checked on the 7 GIAB samples (HG001-HG007, aligned to hg19 from the same FASTQ as the
  GRCh38 runs): hg19 BAM and the same data with hs37d5 names give byte-identical results, as do
  GRCh37 CRAM with and without `--reference` (hg19 and hs37d5) and hg19 CRAM against hs37d5 CRAM.
  Against GRCh38 every small variant is found with the same genotype and filter; extra in GRCh37
  only 0 to 7 variants upstream of BRCA1 outside the exons and 3 to 5 deletion signals at
  chr17:43.23-43.32 Mb (sequence GRCh37 lacks). Fixed on the way: with `--reference` for GRCh37 input
  the contigs came from the GRCh37 FASTA, and a CRAM decoded with a soft-masked FASTA (hg19) gave
  lower-case bases; read bases are now upper case.
- Read QC without `--reference`: records without NM (CRAM written by samtools stores none) get
  their edit distance from the built-in pack, as with `--reference`. HG00096 GRCh38 CRAM slice:
  error rate 0 before, now 0.00416 = the same file as BAM with NM; all other result files equal.

## 2.0.0 (2026-12-10)

brca12-wgs 2.0 is one Rust program that replaces the Nextflow pipeline of 1.x for whole genomes:
own read selection and aligner for paired FASTQ, own small-variant caller, structural variants,
exon copy number, coverage, HGVS names, ClinVar and gnomAD, result page, run log, MCP server and
the validation program `brca12-validate`, with packages for macOS, Linux and Windows. Measured
once, frozen, on 184 unseen HPRC release 2 genomes next to GATK HaplotypeCaller (software report
`docs/paper/brca12-wgs-report.pdf`). The 1.x pipeline stays in the repository for exomes, panels
and amplicons.

- Caller faster, output byte-identical: the candidate clusters of a region are called in parallel
  (rayon, all cores; `RAYON_NUM_THREADS` limits them) and put back in order, and the pair-HMM keeps
  its left neighbours in registers and walks fixed-length slices (the same operations in the same
  order). All call VCFs of the 38 development HPRC genomes are identical to before, and one thread
  gives the same as four. Small-variant step on the reads over both genes, 5 development HPRC
  genomes x 3 rounds alternating with GATK HaplotypeCaller 4.6.1.0 on the same machine (4 threads
  each, median of 15 runs): wall 5.0 s against 6.1 s, CPU 18.6 s against 19.1 s
  (`validation/results/call_time_2.0.tsv`). Before, one cluster after the other: 31 s wall for
  HG00438; with the parallel clusters alone 8.1 s wall and 30.4 s CPU, slower than GATK.
- Software report of 2.0 (`docs/paper/brca12-wgs-report.html` and `.pdf`, built by
  `docs/paper/build_report_2.py` from the result files): design, the unseen measurement on 184
  HPRC release 2 genomes next to GATK HaplotypeCaller, the filter SB as a development result, GIAB
  from FASTQ, the ten carriers, large deletions and run time; the 1.x application note stays as
  released.
- Validation results for the report of 2.0: the ten 1000 Genomes carriers of pathogenic variants
  with the release candidate (`validation/pathogenic/results/carriers_2.0.tsv`, from the NYGC CRAMs
  over both genes +/- 250 kb): all ten `pathogenic` with the expected HGVS name, the other gene
  `none`; the GATK call set has the 5 bp deletion of NA19397 only as VQSR-filtered. The filter SB
  measurement as tables of `brca12-validate collect` (`validation/snv_strand`), every unmatched
  exon record of the unseen measurement (`validation/unseen_2_0/results/exon_errors.tsv`) and the
  single run times of the large-deletion timing on the Mac
  (`validation/large_deletions/runtime_hg001.tsv`, taken with other load on the Mac).
- Caller: filter `SB` for heterozygous SNVs whose alt reads lie on one strand (SOR > 3) and make up
  less than 30 % of the reads. These are strand-specific sequencing errors, mostly G>T / C>A right
  next to a poly-A/T run. 38 HPRC genomes (1000 Genomes NYGC 30x, truth HPRC v2.0, development
  set): false SNVs in the gene loci 69 -> 29 (GATK HaplotypeCaller on the same reads: 26), true SNVs
  7,411 unchanged, indels unchanged. GIAB NovaSeq HG003-HG007 (check set) unchanged. Found by the
  unseen measurement of 2.0 (184 HPRC release 2 genomes: 304 false SNVs against 151 of GATK).
  A ClinVar pathogenic SNV with `SB` becomes `candidate`, never dropped. `BRCA12_SNV_SB=0`: output
  byte-identical to before (checked on 2 genomes).
- Large deletions: deletions are now searched from discordant read pairs and split reads in 250 kb
  around each gene (up to 600 kb long), and from FASTQ these windows are aligned as well; an event
  is named after the gene it overlaps. Before, only the gene region was read, so a deletion of the
  whole gene (both breakpoints outside) gave only "not assessable" (halved depth). Simulated
  heterozygous events (30x, two haplotypes from GRCh38): found 7 of 7 instead of 4 of 7 (whole
  BRCA1 145 kb, whole BRCA2 105 kb and 400 kb around BRCA1 now as candidates with exact
  breakpoints), the sample without an event stays without a finding. GIAB NovaSeq 30x HG001-HG007
  (hs38d1): gene results unchanged, no new structural-variant finding, small variants equal or
  better (SNV false positives HG003 2 to 1, HG006 5 to 4). Inversions are still searched only inside
  the genes (in the wider window segmental duplications gave a false inversion over BRCA1 in HG001).
  `BRCA12_SV_FLANK=0` restores the gene region alone (output byte-identical to before, HG001 30x).
  Run time HG001 30x FASTQ (median of three alternating runs on the Mac): 505 s against 517 s,
  CPU time 1132 s against 1822 s; peak memory about 760 MB (before 500-700 MB). Validation in
  `validation/large_deletions`.
- Application note in the section order of the other PJ Labs software reports (Cell Reports Medicine): Introduction, Results (2.1 design of the pipeline with Table 1, 2.2 to 2.11 the validation), a new Discussion that names the comparison with BRCA-analyzer (Table 7), Limitations of the study, Methods (the former implementation sections, now 5.1 to 5.6), Resource availability with lead contact, materials and data and code availability, Declaration of interests. Every section reference in the text follows the new numbers; figures and tables keep their numbers and order. 14 pages instead of 13. No number changes.
- Application note, figures: lettering of at least 6 pt in print (it was 3.6 to 6 pt); gold, grey and black as in the other PJ Labs reports, nothing told apart by red against green; no frame around a figure; captions as "Figure n: Title." and "Table n:"; panels A, B, C. Figure 1 has straight arrows only, names Delly or Manta and the outputs HTML, Markdown, Excel and JSON; Tables 1 and 7 no longer list a PDF output, and Table 1 names Delly 1.3.3 as the default. Figure 2 places the variant names so that none lies over a line or another name. Figures 3 and 7 have an axis line; figure 7 leaves the counts to Table 5. Figures 2, 3 and 5 stand where they fill the page (13 pages instead of 14). No number changes.
- `brca12-validate` (Rust, second program of the repository) is the source of the validation
  numbers and replaces `validation/giab_benchmark.py` with RTG vcfeval, bcftools and Python:
  haplotype-aware matching of a call VCF against a truth VCF in the gene loci and exons +/- 20 bp,
  `summary.tsv`/`summary.json` as before plus `records.tsv` with the verdict of every record, and
  `collect` for the result tables. On 509 development runs it counts exactly as vcfeval 3.13 in 507
  (GIAB 205/205 with the default, HPRC 302/304 with `--ref-overlap`, which HPRC's overlapping truth
  records need; without it vcfeval counts a correct two-allele homopolymer call as 1 FP and 2 FN).
  Manual page `docs/manual/validate.md`, 8 regression tests.
- `brca12-validate compare --hp-strata N` splits the gene region into homopolymer runs of at least
  N bp (`gene_loci_hp`) and the rest (`gene_loci_not_hp`); without the option the output is
  unchanged. 39 HPRC genomes, indels: in runs >= 10 bp TP/FN/FP 1682/554/255, elsewhere 958/118/69.
  Checked against the reads: where the call and the HPRC truth differ in a run of >= 15 bp and at
  least 4 reads span the run, the reads agree with the call in 116 and with the truth in 25 of 141
  groups. A filter that dropped HPRC truth deletion+insertion pairs that cancel each other was tried
  and discarded: the reads show real deletions there (for example 30 of 45 reads at chr13:32349816).
- brca12-wgs 2.0, transparency as in kir-wgs and hla-wgs: every analysis writes a run log
  `PREFIX.log.jsonl` / `PREFIX.log.txt` (schema `genome.log.v1`) with the header (version, platform,
  parameters, every `BRCA12_*` switch with its default, inputs with size and CRC-32), every step with
  time and counts, and every automatic decision with its reason (uncertain exons, pathogenic and
  candidate alleles, exon copy number and the GC gate, structural variants, the result per gene). The
  decisions are also in `PREFIX.json` (`decisions`). `--trace chrom:pos` (or `BRCA12_TRACE`) logs the
  genotype likelihoods of the variant sites there. Stable error codes BW-E001 to BW-E099 with what to
  do; `brca12-wgs diag PREFIX` writes a diagnostic package without reads or results. Manual under
  `docs/manual/` (one page per command, file and procedure; a test checks commands, switches and
  links). The 2.0 start file checks for a newer 2.x release (`BRCA12_NO_UPDATE=1` turns it off);
  `BRCA12_LANG` sets the language of the result page.
- Windows start for 2.0 (`start/brca12-wgs-2-start.bat` and `.ps1`, as kir-wgs: input and reference
  asked by drag and drop, reference remembered, progress, update check) and the short guide
  `start/README-2.txt` for the release packages.
- Report part for Genome: every analysis also writes `PREFIX.report.json` (schema `genome.report.v1`,
  as kir-wgs and hla-wgs) with head, the result of each gene and its findings, tables and a chart as
  data, run quality, method, validation, limits and references, all texts in German and English;
  `brca12-wgs report PREFIX.json [--text de|en]` writes it again.
- MCP server `brca12-wgs mcp` (stdio, as kir-wgs): run_start, run_status, run_cancel, result_read,
  log_read, explain (a gene, an exon or a position, from the decisions and trace of the run log) and
  version; the manual pages as resources. A failed check of the inputs is now also in the run log.
- Result page of 2.0: language and tabs switch without JavaScript (radio fields and CSS, as kir-wgs);
  figures with axes, units and captions: a gene map per gene (exons in gene direction by status,
  findings, exon copy-number events, structural variants), the depth per exon with the 20x line, the
  allele fraction of all PASS variants and the exon copy number as log2 deviation with the lines for
  one and three copies; the Details tab shows the automatic decisions with reason and values and the
  parameters. Uncertain exons are shown by colour and by a dashed outline. The footer names the
  version, the author with ORCID, the DOI of all versions and the citation, as on the kir-wgs page.
- Function figure `docs/ablauf.html` for 2.0 (FASTQ path, analysis, outputs; German): the schema is
  data (boxes, arrows from box to box), drawn by the page and checked by `tests/ablauf.rs` (every
  arrow from box edge to box edge, no arrow through another box, every text inside its box, output
  names and thresholds as in the code, every number as in `validation/results`).
- `validation/results/fastq_giab_novaseq_2.0.tsv`: the seven GIAB NovaSeq whole genomes of the FASTQ
  path (own aligner and minimap2), the source of the numbers in the figure page.
- CI: the Rust program is built and tested on Linux, macOS and Windows. Release packages of 2.x
  (`.github/workflows/release.yml`): one ZIP per system with the program and the start file, built
  when a release is published; the tag must match the version in Cargo.toml, CITATION.cff and
  .zenodo.json. The 1.x start packages are built only for 1.x tags.
- Result page: the accent colour is the gold of the software report (#a88600; text accent #8a6e00, in the dark scheme #d7af00) instead of terracotta, as in all PJ Labs tools. The result files are unchanged.
- README: latest release and state of `main`, links to the software report and the research page, new section on brca12-wgs 2.0 (in development) with its measurements, clone address, Delly in the German summary and the licence list, citation with the DOI of all versions.
- Author ORCID (0009-0001-3351-1179) in `CITATION.cff`, `.zenodo.json`, README, the citation line of the
  result page and the application note (HTML and PDF).
- FASTQ input: the reads are aligned with the own aligner from hla-wgs (k-mer anchors, chaining,
  two-piece affine DP) instead of minimap2; the binary has no C aligner left. Mapping quality as
  minimap2 computes it for short reads (identity, anchor count, competing chains, pair MAPQ from
  pe.c), mate rescue only for whole, good alignments, a partly aligned mate (< 50 % of its bases,
  no second piece) gets MAPQ 0 and so does its partner, unless the mate covers at least 45 % in a
  proper pair; in tandem repeats each anchor diagonal is also aligned alone. GIAB NovaSeq 30x
  whole genomes HG001 to HG007 (Mac, whole GRCh38): SNVs 1334 found / 4 missed / 13 false
  (minimap2 1333 / 5 / 44), indels 233 / 3 / 4 (231 / 5 / 4), exons without error for both, same
  run time (HG001 557 s against 549 s). Cloud, 12 GIAB samples: SNVs 2228 / 4 / 7 (minimap2
  2228 / 4 / 11), indels 390 / 6 / 4 (387 / 9 / 6), 10 of 10 carriers found by both. Switches for
  tests: `BRCA12_MAPQ=old`, `BRCA12_SUBC=0`, `BRCA12_RESCUE=old|0`, `BRCA12_PARTIAL=0`,
  `BRCA12_PARTIAL_MATE=0|1`, `BRCA12_PARTIAL_KEEP`, `BRCA12_DIAG=0`.
- Caller: one read argues at most 5.0 log10 for one allele over another (as GATK's global read
  mismapping rate). Two misplaced reads no longer call a 310 bp deletion against 84 reference reads
  (HG005 HiSeq FASTQ). BAM path, 51 samples: no sample worse; GIAB NovaSeq SNV false positives 3
  (was 7), HPRC 39 samples SNV false positives 118 (was 122), indel 379 (was 382), no true call
  lost. `BRCA12_MISMAP=0` switches it off.
- Exon copy number: GC gate. A sample whose exon depths depend on the GC content of the exons (slope
  of the log2 deviation against GC above 0.2 log2 per 10 % GC) gets "exon copy number not assessable"
  instead of exon deletion calls, and no `candidate` from them. GIAB NovaSeq 30x: HG006 (slope 0.60)
  and HG007 (0.40) had false exon deletions in BRCA1 and BRCA2 (BRCA2 exons 12-13 copy number 0,
  quality 99) and were `candidate` for both genes; now BRCA1 `none`, BRCA2 `not_assessable` (exon
  coverage 75 % / 79 % >= 20x). HG001-HG005 and NA12878 (slope <= 0.11) unchanged, both simulated
  NA12878 exon deletions still called. Spike-in BAMs (simulated reads in the gene windows, -0.29 to
  -0.36 by construction): the false duplications of the negative control are withheld; L1-L4 and L6
  keep their gene results (structural variants or copy number), L5 BRCA1 (17-exon deletion) goes from
  `candidate` to `not_assessable`. The per-exon copy numbers of such a sample
  are left empty in `.exons.tsv`, the JSON and the result page (the deviations stay). `BRCA12_CNV_GATE=0`:
  output byte-identical to before (16 BAMs).
- FASTQ: gzip is recognised by its content, not by the file name (`R1.FASTQ.GZ` works again).
- Software report (`docs/paper`) set like the other PJ Labs reports: text in two columns, head,
  summary, highlights, figures and wide tables across the full width, IBM Plex Mono throughout
  (also in the figures), DOI in the head, page numbers. The head now names the released version
  1.1.0 (22 November 2026) and the DOI of the record. Text and numbers otherwise unchanged.
- Validation, arm B in the cloud (`validation/giab_novaseq`): new NovaSeq 30x reads of HG003 to HG007
  over BRCA1/BRCA2 against GIAB v4.2.1: SNVs 974/974 with 1 false positive (intron), indels 167/167,
  every exonic variant found without a false positive; all five samples pass the preregistered
  test. Not whole genomes; VEP and CNVkit were stand-ins.
- Result files in the form of hla-wgs, named after the sample (`--sample`): `SAMPLE.tsv` (one line
  per gene: result, counts per kind of finding, coverage), `SAMPLE.findings.tsv` (one line per
  finding with level and certainty), `SAMPLE.exons.tsv` (one line per exon with depth, status and
  reasons) and `SAMPLE.json` (schema `genome.brca12.v1`, unchanged content). The JSON, Markdown and
  Excel files were called `brca12_results.json`, `brca12_report.md` and `brca12_report.xlsx`; the
  cohort summary finds both names. Columns in `docs/output.md`.
- The result page is now `SAMPLE.html` (was `brca12_report.html`) and has a table "Result per gene"
  with the statement of `SAMPLE.tsv` in the page language; the findings to review show their
  certainty. `brca12_report.py html SAMPLE.json` writes the page again from the JSON alone.

## 1.1.1 (2026-11-22)

- Result page: new section "How the statements are made": data sources of the run (caller, VEP
  version, MANE transcripts, ClinVar release, gnomAD, ENIGMA specification, exon cohort), which
  entries count as a finding that needs confirmation and which as uncertain, the rule behind the
  overall statement and the cancer types table, and where every value and command is kept.
- The ClinVar release (`##fileDate` of the ClinVar VCF) is recorded under `toolVersions.clinvar` and
  shown in the header of the result page.
- Cancer types table: where nothing was found but a linked gene is thinly covered (an uncertain exon
  or mean depth below the threshold), the row says so instead of a plain "no finding".
- Indels in the poly-T stretch of the BRCA1 3' UTR (chr17:43044804-43044817), where most indel
  errors of the HPRC validation lay, carry the note "known weak spot" with the reason.
- Start file: if a task hangs on a disk that dropped out, Nextflow never ends and the automatic
  resume could not start. A watchdog now stops Nextflow when the input or reference stays unreadable
  for `BRCA12_STALL` seconds (60); the start file then waits for the disk and resumes.
- Known common alleles (the extra 126 bp copy upstream of BRCA1 exon 1, the common intronic BRCA2
  Alu insertion) no longer count as uncertain in the overall statement or set `needsAttention`; the
  statement lists them as known common alleles. Entries of uncertain significance that are common in
  the population (BA1) are named as such, and single entries read in the singular.
- Cancer types table: a column with further genes linked to each cancer that brca12-wgs does not check
  (NCCN; CHEK2 for testicular cancer). "How the statements are made" summarises the validation with
  its numbers (GIAB, HPRC, carriers, spike-ins, structural variants).
- `brca12_report.md` carries English and German like the HTML page (`--report_lang` sets which comes
  first).
- Result page: new table "Cancer types and BRCA1/BRCA2" under the overall statement. For breast cancer
  (women and men), ovarian, prostate, pancreatic and testicular cancer it shows how strongly each is
  linked to BRCA1 and BRCA2 (NCCN, ClinGen), the published risk for carriers of a disease-causing variant (Kuchenbaecker 2017, Tai 2007, Nyberg 2020, Li 2022; AlDubayan 2019 for testicular cancer) and what this result says about it:
  no finding, only entries of uncertain significance, or a finding that needs confirmation, with the
  gene named. It states that other genes for these cancers are not checked.
- CNVkit `access` runs on chr13 and chr17 only (extracted with `samtools faidx`) instead of the whole
  reference: the same intervals, since access works per contig, about four times faster (38 s to 9 s
  on a GRCh38 genome). Checked on a 30x genome: CNV segments, dosage hints, SVs and all variants
  unchanged.
- Tool versions are queried in parallel (each tool starts its own Java, Perl or R runtime).
- A dry run of the start file (`BRCA12_DRYRUN=1`) no longer rewrites the saved settings.

## 1.1.0 (2026-11-22)

- Start packages for macOS, Linux and Windows: `brca12-wgs-macos/-linux/-windows.zip` (no version in
  the name, so `releases/latest/download/` always finds the newest) with
  the start file, `README.txt` (English, then German) and the pipeline, built by `start/build_zips.sh`
  and attached to every release by a GitHub Action. Windows runs the start file in WSL 2
  (`brca12-wgs-start.bat`); Windows paths are translated and the output goes to the Windows
  Downloads folder. The start file is in English, German when the system language is German
  (`BRCA12_LANG` sets it). At every start it checks for a newer release and offers the update (default
  no), which replaces the program files in place and restarts; results and settings stay
  (`BRCA12_NO_UPDATE=1` switches it off). Names and behaviour match the hla-wgs start packages.
- Input file names with spaces or shell characters (for example `S 1.bam`) are linked under a safe
  name before the run; before, such a BAM broke the CNVkit step. `--sample` is checked at the start
  (letters, digits, dot, underscore, hyphen) instead of failing later in a tool command; the start
  file builds the sample name accordingly.
- Read QC: the sequencing platform is recognised from the read-name format (MGI/DNBSEQ or Illumina,
  >= 90 % of up to 1,000 reads of the first calling region). MGI/DNBSEQ reads give a note that the
  pipeline is validated on Illumina data, and a second one when the read group says ILLUMINA. A BAM
  without a duplicate-marking step in its header (samtools/sambamba markdup, Picard/GATK
  MarkDuplicates, bammarkduplicates, umi_tools dedup; a file name such as x.markdup.bam does not
  count) and with 0 % duplicates gives a note too. Seen on a DNBSEQ genome aligned with bwa and
  sorted only, with ILLUMINA in its read group.
- A task killed by a signal (exit > 128, for example a bus error 138 or kill 137 when an external USB
  disk drops out briefly) is run again, at most `--signal_retries` times (2); other errors stop the
  run as before.
- Start file (`start/brca12-wgs-start.command`): removes the macOS download quarantine from its own
  folder so the shipped programs run on other Macs, and after a disk drop-out waits until the input
  and the reference are readable again and continues with `-resume` (at most `BRCA12_RESUME`
  times, 3). The output folder is created only after the start is confirmed, and an unreadable
  confirmation stops the start. Both points follow the hla-wgs start file.
- HTML report rebuilt after the hla-wgs result page: one interactive file in English and German
  (switch at the top, `--report_lang` sets the language shown first, the choice is remembered), tabs
  Result and Details per gene, report header with report number, databases, depth and quality
  (passed or limited with the reason), explanations on hover or tap, an overall statement for BRCA1
  and BRCA2, notices for low depth and read-check notes (platform, duplicate marking; translated),
  collapsible sections per gene with figures and all tables, PJ Labs design with the embedded font,
  DOI and links to the research article and source. New JSON field `pipeline` (name, version, DOI).
- The PDF step (`--report_pdf`, `--chrome`, `bin/brca12_pdf.sh`) is removed: the HTML page is the
  report; printing from the browser prints the open tab with all genes expanded and page numbers.
- Paths with spaces: the pipeline scripts and the reference path are quoted in the process
  commands. Before, a run from a folder such as `brca12-wgs Start 2` failed in the first step with
  `can't open file '/…/brca12-wgs'`, and a reference path with a space failed in the report step.
  The stub test now runs once with a space in the pipeline, input and output folders.
- CNVkit candidates: a segment with copy number != 2 that reaches beyond the gene counts as a
  candidate only if the bins inside the gene show the change too. If their mean log2 lies in
  CNVkit's own two-copy range (above -0.25, at most 0.2) the segment is listed under
  `cnvSegmentsNotSupported` with a limitation instead. In a 30x DNBSEQ genome two segments of 96 Mb
  and 24 Mb (log2 -0.30 and -0.59 against the flat reference) had been reported as whole-gene
  deletion candidates of BRCA2 and BRCA1 although the gene bins were at -0.05 and -0.10 and both
  genes carried heterozygous variants. Segments inside a gene and the simulated deletions of the
  spike-in tests are unchanged.
- Exon coverage: the reads overlapping the analysed intervals are fetched once through the index
  (`samtools view -M -L`) into a small BAM, and mosdepth, `samtools depth` and the insertion
  signals read that file. Before, `mosdepth --by` and `samtools view -L` read the whole alignment
  twice or more, which took hours on a 70 GB genome. Depths are identical (checked on GIAB HG003).
- CNVkit: `Rscript` is resolved explicitly (next to `--cnvkit`, else `PATH`, or `--rscript`) and
  passed with `--rscript-path`; before the run it must load DNAcopy, after `batch` the segments and
  the .cnr must exist, otherwise the step stops with a clear message. Before, an `Rscript` without
  DNAcopy earlier on `PATH` (a conda base) made `batch -p` end without segments and without an
  error message (whole-genome NA18949 run). The DNAcopy version is listed in the tool versions.
- Per-exon dosage: when the chromosome median lies below a quarter of the median exon depth (for
  example when only the gene regions were read), the ratios and hints are switched off with a
  limitation instead of one hint per exon (`exonDosageBaseline`).
- Small variants: before HaplotypeCaller and Mutect2 the reads of the calling regions are written to
  a BAM in which soft-clipped poly-G read-through tails (two-colour chemistry) are hard-clipped
  (`bin/brca12_clip_polyg.py`). GATK assembles soft-clipped bases and made a false three-record
  haplotype from such tails in GIAB HG004. The same step fixes CRAM input on which htsjdk fails
  while converting the .crai ("Attempt to create a bai entry for an unmapped slice", for example
  the 1000 Genomes 30x CRAMs).
- GIAB HG003 to HG007, preregistered (`validation/giab_more/`): every exonic variant found (94 of
  94), no false positive in the exons. Before the poly-G fix 891/894 SNVs with 3 false positives
  and 158/160 indels with 1; two samples missed the 0.99 SNV threshold (HG004 precision 0.977,
  HG005 recall 0.988). After it 1 SNV false positive and no indel false positive; HG005 still
  misses three intronic SNVs in 2x250 bp reads.
- Structural variants: Delly 1.3.3 is the default SV caller (`--sv_caller delly|manta`); it runs
  natively on Apple Silicon. PASS calls with a non-reference genotype; DEL/DUP/INV need both ends in
  the search windows (genes +/- `--sv_padding`) and at least 50 bp, as Manta's call regions
  (`bin/brca12_filter_sv.py`). Manta 1.6 remains available. Report reads Delly DR/DV and RR/RV.
- Delly 1.3.3 versus Manta 1.6, preregistered head-to-head (`validation/sv_delly/`): 40 simulated
  deletions (50 bp-20 kb), 20 inversions and 40 tandem duplications at three depths: Delly 108/120,
  60/60 and 118/120, Manta 105/120, 60/60 and 109/120, no false call for either in 309 simulated analyses;
  200 real 1000 Genomes genomes: 1 call not confirmed by ONT long reads; all 9 ONT-confirmed carriers of
  the 980 bp BRCA1 deletion found. `spike.py` simulates inversions (LINV). Read-pair deletion/inversion
  scan added as an opt-in research arm (`--read-pair-svs`).
- Report languages: English and German only; the Russian report language (`--report_lang ru`,
  added earlier in this release cycle) has been removed.
- Tandem duplications from outward-facing read pairs (`insertionSignals[]`, type
  Tandemduplikation (Lesepaare)): at least 4 outward pairs or joining split reads, MAPQ >= 20,
  span 1 to 200 kb, independent of read depth. Preregistered test with 40 simulated exon-spanning
  duplications (1-20 kb) in real HG002 reads at three depths: 119/120 found (Manta 109/120), no false
  call in 147 simulated analyses, one call in 200 real 1000 Genomes genomes that the ONT reads do not
  confirm. `validation/tandem_dup/`.
- Exon copy number against a reference cohort (`exonCopyNumber`, `--exon_cnv_panel`): depth over
  each exon +/- 200 bp relative to eight single-copy control windows, compared with a panel of 80
  1000 Genomes 30x genomes (`assets/exon_cnv_panel_1kg30x.json`, WGS default), hidden Markov model
  over the exons of each gene, segments with quality >= 10. Rules frozen before a test on 60 new
  1000 Genomes samples with simulated events: 569/600 deletions, 209/360 duplications, BRCA1 exon
  1-2 via BRCA1P1 60/60 and 51/60, no call in the 60 unmodified genomes (current dosage rule: 87
  hints). `validation/exon_cnv/`.
- Exon copy number, step 2: segments with quality 5 to 9 are reported as hints (`exonCopyNumber.hints`),
  and allele balance at heterozygous SNVs of the small-variant calls enters the model. Panel rebuilt
  from reads of the full window. Frozen test on 58 further samples, events simulated on real
  haplotypes: 567/580 deletions and 244/348 duplications at quality >= 5, no false call.
- Exome, hybrid-capture panel and amplicon data (`--assay`, `--targets_bed`): no duplicate marking
  and no per-start downsampling for amplicons, primer clipping with `samtools ampliconclip`
  (`--primers_bed`), CNVkit hybrid/amplicon modes, optional pooled CNV reference
  (`--cnv_reference`, also for WGS), Manta exome mode, exons outside the targets marked uncertain.
- Read and target QC (`qc/read_qc.json`, report section, Excel sheets): reads, mapping, pairing,
  duplicates, insert size, error rate; per target depth, uniformity, fold-80, on-target rate,
  weakly covered targets; share of reads with a clipped primer.
- Mosaic candidates (`--mosaic`): GATK Mutect2 tumour-only with FilterMutectCalls, allele fraction
  limits, minimum supporting reads and depth; VEP-annotated; validated with spike-ins at 5 to 30 %.
- Single-end FASTQ (only `--reads_r1`; Manta skipped) and `--platform iontorrent` (indels flagged,
  mosaic candidates SNVs only).
- Container: `Dockerfile` with all tools at the pinned versions, profiles `docker` and
  `singularity`, image built and smoke-tested in CI. `perl-list-moreutils` added to the conda
  environment (missing VEP dependency).
- Validation on exome and amplicon data (`validation/targeted/`): GIAB HG002 Agilent exome, HG001
  TruSeq exome and HG002 Ion AmpliSeq exome against GIAB v4.2.1; mosaic spike-ins
  (`validation/pathogenic/run_mosaic.sh`, `mosaic_eval.py`).
- README: feature comparison with BRCA-analyzer.
- Validation against assembly-based truth for 39 HPRC samples (`validation/hprc/`) and a long-read
  check of the structural variants in the 1KG-ONT cohort (`validation/longread/`, all 1,019 samples).
- Tandem-copy signature (`brca12_insertion_signals.py --gene-fasta`): extra copies of a repeat unit
  (50 to 1,000 bp) from clipped reads at both unit borders, reported next to the Alu signature.
  Clip positions a few bases apart are pooled, clips from 10 bp count, and the common 126 bp copy
  upstream of BRCA1 exon 1 is also recognised by its marker base (chr17:43128365 C) and by tag SNPs
  of its haplotype; 2 of the 3 signals are required, and the haplotype gives the likely zygosity.
  It is found in 19 of 19 HPRC and 6 of 6 ONT carriers (with allele realignment, below), none in 25 non-carriers, and in an
  independent set of 120 1KG-ONT samples in 67 of 67 carriers and 1 of 53 non-carriers.
- Known-allele genotyping by allele-aware realignment (`brca12_insertion_signals.py`): reads near
  the 126 bp copy and the common intronic BRCA2 Alu insertion are aligned to the reference and the
  allele haplotype (HPRC sequences, Myers bit-vector edit distance, no new dependency); fields
  `realignedReads`, `zygosity`. Preregistered test on 200 new 1KG-ONT samples
  (`validation/longread/frozen/`): tandem copy 116/116 carriers (4/84 non-carriers with calls),
  Alu 25/25 and 0/175 with 25/25 correct genotypes. Deletions in the catalogue: 980 bp BRCA1
  intronic deletion (registered addendum: 10/10 carriers, 0/198 non-carriers, genotype 10/10).
  Head-to-head on the same reads: ExpansionHunter v5 14/19 HPRC and 54/64 independent carriers of
  the tandem copy; Paragraph 114/116 and 23/25 (PASS 102 and 12), same 4 non-carrier calls.
- Pathogenic founder rearrangements in the known-allele catalog, flagged as pathogenic in the
  report (`clinicalSignificance`): BRCA2 c.156_157insAlu (AluYa5 consensus with the published 14 bp
  target site duplication), BRCA1 exon 13 duplication (c.4186-1787_4357+4122dup; realignment across
  the whole segment plus outward-facing read pairs, `discordantPairs`, zygosity unknown) and the
  Dutch BRCA1 exon 13 deletion of 3,835 bp. Preregistered tests with simulated carriers and 200 real
  non-carriers (`validation/pathogenic/founder/`): 89/90, 29/30, duplication 9/30 frozen and 58/60
  in the registered confirmation; Manta 5/90, 27/30, 37/60; no false calls. The 510 bp exon 22
  deletion is left out (published coordinates fail the Alu check). `spike.py --alu-sequence`.
- Paper: sections on targeted data, low allele fractions, assembly truth and long reads; Figure 7.

- GRCh37 position and BIC-style legacy names for every small variant (`grch37Pos`, `bicNames`,
  shown next to HGVS), for comparison with older reports; checked against 4,464 BRCA Exchange BIC
  names (89.3 % identical, 96.9 % same position and type).
- Several samples per run: `bin/brca12_batch.py` reads a sample sheet (FASTQ pair or BAM/CRAM per
  sample), runs each sample and writes a cohort summary (`bin/brca12_cohort.py`: samples, all calls
  with carrier counts, contamination hints when a low-fraction call is clearly present in another
  sample of the batch, `cohort.xlsx`).
- Excel export of every result (`brca12_report.xlsx`, process `XLSX_EXPORT`, no extra packages).
- HTML report with figures per gene: mean depth per exon with threshold lines and an exon dosage
  plot (MLPA-like view of possible exon losses or gains), inline SVG.
- Russian report language (`--report_lang ru`; machine-assisted, not reviewed by a native speaker).
- Optional PDF report (`--report_pdf`, `--chrome`): the HTML report printed with headless
  Chrome/Chromium, A4 with header (sample, RUO) and page numbers; skipped with a note when no
  browser is available.
- ACMG/AMP hints now follow the ClinGen ENIGMA BRCA1/BRCA2 specifications v1.2:
  - BA1, BS1 and the new BS1_Supporting use the filtering allele frequency of gnomAD non-cancer
    non-founder populations (`--gnomad_exomes_vcf`, `--gnomad_genomes_vcf`). Without these files
    the hints are labelled as approximations.
  - PM2_Supporting is no longer given to insertions, deletions or delins, and needs both gnomAD files.
  - PP3, BP4, BP1_Strong and BP7 are evaluated with BayesDel no-AF inside the functional domains
    and SpliceAI (`--bayesdel_tsv`, `--spliceai_vcf`) instead of being reported as open.
  - The blanket "BP4/BP7 candidate" for every non-coding variant is gone.
- New JSON fields per variant: `gnomadFAF`, `spliceAI`, `bayesDel`; top level `evidenceSources`.
- Validation with pathogenic variants (`validation/pathogenic/`): ten real carriers from the
  1000 Genomes Project, 185 small and 12 large variants spiked into real reads, and real Alu
  insertions and deletions in 1000 Genomes samples. Results and limits are in
  `validation/pathogenic/README.md`.
- CNVkit segmentation now runs with `--drop-low-coverage`. Without it, bins without coverage
  dominated the segmentation and no spiked deletion, not even a whole-gene deletion, was reported.
- Exon dosage hints are no longer suppressed for exons that are also flagged as uncertain; a deleted
  exon is both. The hint says that loss and a coverage problem cannot be told apart.
- New: insertion signatures from soft-clipped read ends inside the genes
  (`bin/brca12_insertion_signals.py`, JSON `insertionSignals[]`, listed in the SV table). Only
  signatures whose clipped sequence contains Alu consensus k-mers are listed. Hints, not calls.
- Manta insertions whose inserted sequence carries an Alu signature, and pairs of breakends at the
  same site, are flagged as possible mobile element insertions.
- `--bam` input whose file name equals `<sample>.bam` no longer fails in the CNVkit step.
- PVS1 and PM5_PTC from the ENIGMA decision trees (Table 4) per exon, splice site and initiation
  codon instead of a generic candidate; PS3/BS3 from calibrated functional assays (Table 9); PP4/BP5
  from published combined likelihood ratios. Tables bundled in `assets/enigma` with source and
  checksums (`bin/brca12_make_enigma.py`).
- Exon deletions and duplications (CNV candidates, exon dosage hints) show the Table 4 code.
- Conda environments could not be solved: CNVkit 0.9.11 needs Python 3.10 (was 3.11), and the Manta
  environment no longer pins htslib (conflicts with Python 2.7).

## 1.0.2 (2026-11-13)

- GIAB HG001/HG002 benchmark of the BRCA1/BRCA2 small-variant calls (`validation/`).
- DOI badge and citation in the README, `doi:` in CITATION.cff.
- CNVkit WGS mode now gets one BED for `--targets` and `--access` (the accessible part of chr13/chr17);
  CNVkit rejects two different files there, so the CNV step failed on real runs.
- `envs/brca12.yml` no longer lists Manta, which needs Python 2.7 and made the main environment
  unsolvable; Manta keeps its own environment (`envs/manta.yml`).
- Manta breakend pairs (linked by `MATEID`) are reported once, from the end inside BRCA1/BRCA2,
  instead of twice with an off-gene coordinate.
- Genotypes with a missing allele (`0/.`, `./1`) are shown as "not determined".

## 1.0.1 (2026-11-12)

- Archive release for the Zenodo DOI (Zenodo licence id in lowercase SPDX form). No pipeline changes.

## 1.0.0 (2026-11-12)

- First public release: FASTQ or BAM/CRAM to BRCA1/BRCA2 report on GRCh38.
- SNVs/indels (GATK HaplotypeCaller or DeepVariant), SVs (Manta), CNVs (CNVkit + exon dosage).
- Ensembl VEP with MANE Select, gnomAD and ClinVar; ACMG/AMP hints with ENIGMA thresholds.
- Exon coverage with uncertain exons and low-depth intervals; HTML/Markdown report in English or German.
- Pinned conda environments, command log and tool versions for reproducibility.
