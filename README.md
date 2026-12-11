# brca12-wgs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24173638.svg)](https://doi.org/10.5281/zenodo.24173638)

**BRCA1/BRCA2 germline analysis from whole-genome sequencing, GRCh38 only, in one Rust program.**
From paired FASTQ, BAM or CRAM to a result per gene: SNVs and small indels, structural variants,
exon copy number and exon coverage, HGVS names on the MANE Select transcripts with ClinVar and
gnomAD, uncertain regions flagged. No external tool at run time; macOS, Linux and Windows.

> **Research use only (RUO).** Results must not be interpreted medically without clinically
> validated confirmation (accredited laboratory, e.g. Sanger sequencing or MLPA). ACMG/AMP entries
> are automated hints on individual criteria, never a classification. An unremarkable result does
> not rule out a hereditary BRCA1/BRCA2 predisposition.

Version 2.0.0 (10 December 2026). Software report:
[PDF](docs/paper/brca12-wgs-report.pdf), [HTML](docs/paper/brca12-wgs-report.html). How it works,
step by step: [docs/ablauf.html](docs/ablauf.html) (German: [docs/ablauf.de.html](docs/ablauf.de.html); open in a browser). Changes:
[CHANGELOG.md](CHANGELOG.md). Research page: [pjlabs.dev/forschung/brca12-wgs](https://pjlabs.dev/forschung/brca12-wgs).
Version 1.x, the Nextflow pipeline with exome, panel and amplicon support, stays in this repository
([below](#version-1x-nextflow-pipeline)).

## Quickstart

```bash
# macOS (Linux: brca12-wgs-2-linux-x86_64.tar.gz; Windows: the .zip and brca12-wgs-start.bat, see Start)
curl -fsSL https://github.com/pjlabsdev/brca12-wgs/releases/latest/download/brca12-wgs-2-macos.tar.gz | tar xz
bash brca12-wgs/brca12-wgs-start.command
# drag a BAM, CRAM or the FASTQ pair into the window; the result page opens
```

From the command line (`open` on macOS, `xdg-open` on Linux):

```bash
brca12-wgs/brca12-wgs sample.bam out/sample
open out/sample.html
```

Release 2.0.0 still asks once for a GRCh38 FASTA (`--reference`); the version on main has the
part of GRCh38 it reads built in and needs none (see [CHANGELOG.md](CHANGELOG.md)).

## Why this is different

- **One program instead of a pipeline:** alignment, small variants, structural variants, exon
  copy number, coverage and HGVS annotation with ClinVar and gnomAD, where version 1.x needed
  BWA-MEM, GATK HaplotypeCaller, Manta or Delly, CNVkit, mosdepth and Ensembl VEP. Rust, no
  Docker, no Nextflow; macOS, Linux and Windows.
- **A verdict per gene that says what was not seen:** none, candidate, pathogenic or not
  assessable, with every exon whose coverage is uncertain named instead of silently passed.
- **Close to GATK HaplotypeCaller on 184 unseen genomes** (frozen version, assembly truth):
  SNVs in exons ±20 bp 2,936 found, 1 missed, 8 false, against 2,934, 3 and 1 for GATK. The strand
  filter added since then removes most false SNVs on development genomes; on unseen genomes it is
  not measured yet.
- **All 10 carriers** of pathogenic BRCA1/BRCA2 variants in the 1000 Genomes 30x data are reported
  as pathogenic with the expected HGVS name; from FASTQ (GIAB HG001-HG007) no error in an exon.
- **Fast:** the small-variant step takes 5.0 s wall against 6.1 s for GATK HaplotypeCaller on the
  same reads; every run writes a log of each automatic decision, and `brca12-wgs mcp` is an MCP
  server for agents.

All numbers come from `validation/` and are explained in the section Validation below.

## Start

Each release carries `brca12-wgs-2-macos.zip`, `brca12-wgs-2-linux-x86_64.zip` and
`brca12-wgs-2-windows-x86_64.zip`, always also at
`https://github.com/pjlabsdev/brca12-wgs/releases/latest/download/<name>`. Unpack, then start
`brca12-wgs-start.command` (macOS, Linux) or `brca12-wgs-start.bat` (Windows). Drag a BAM, CRAM or the
two FASTQ files into the window. No reference genome is needed: the part of GRCh38 the analysis
reads is built into the program, also for CRAM. Results go
to `Downloads/brca12-wgs-<sample>`. Nothing is uploaded. By hand:

```bash
brca12-wgs sample.bam out/sample
brca12-wgs R1.fastq.gz R2.fastq.gz out/sample --threads 8
brca12-wgs sample.cram out/sample
brca12-wgs call sample.bam calls.vcf                            # small variants only
```

From source: `cargo build --release`. Manual: [docs/manual](docs/manual/README.md);
output files and schema `genome.brca12.v2`: [docs/output-2.md](docs/output-2.md).

## What it does

| Step | brca12-wgs 2.0 | Replaces (1.x) |
|---|---|---|
| Read selection, alignment (FASTQ) | genome-unique 31-mers of the genes ±250 kb and control windows; own aligner with paralogous decoys | BWA-MEM, samtools |
| Small variants | own caller: candidates from alignments and local assembly, pair-HMM, diploid genotypes, filters QD, FS, SB | GATK HaplotypeCaller |
| Structural variants | read pairs and split reads within 250 kb of each gene; Alu and tandem-copy signatures; known founder alleles | Manta or Delly |
| Exon copy number | exon depth against 80 1000 Genomes 30x genomes, hidden Markov model, GC gate | CNVkit |
| Coverage, read QC | per exon, MAPQ ≥ 20, uncertain intervals; samtools-stats fields | mosdepth, samtools |
| Annotation | HGVS c./p. on MANE Select, ClinVar and gnomAD bundled | Ensembl VEP |
| Result | per gene: none, candidate, pathogenic or not assessable; HTML (German/English), TSV, JSON, report part for Genome | Python report |

Every run writes a log with each step and each automatic decision (`PREFIX.log.txt`,
`genome.log.v1`); `brca12-wgs mcp` is an MCP server for agents; every change of behaviour has a
switch `BRCA12_*=0` ([switches](docs/manual/switches.md)).

## Validation

Every number comes from `brca12-validate`, the second program of the repository
([manual](docs/manual/validate.md)); data lists and commands are in `validation/`.

**Unseen genomes.** 2.0 was frozen (main 9073396) and run once on 184 HPRC release 2 genomes that
were not used during development (1000 Genomes 30x reads, assembly-based truth), next to the GATK
HaplotypeCaller calls of the same reads ([validation/unseen_2_0](validation/unseen_2_0/README.md)).
Found / missed / false:

| Region | Type | 2.0 | GATK HaplotypeCaller |
|---|---|---|---|
| Exons ±20 bp | SNV | 2,936 / 1 / 8 | 2,934 / 3 / 1 |
| Exons ±20 bp | indel | 284 / 16 / 21 | 287 / 13 / 16 |
| Gene loci | SNV | 38,032 / 234 / 304 | 38,015 / 251 / 151 |
| Gene loci | indel | 11,935 / 1,132 / 767 | 11,978 / 1,089 / 878 |

Most exon indel errors of both lie in one poly-T run of the BRCA1 3′ UTR. The surplus of false SNVs
led to the filter SB (one-strand, low-fraction SNVs), added after this measurement: on 38
development HPRC genomes false SNVs 69 → 29 (GATK 26) with no true call lost
([validation/snv_strand](validation/snv_strand/README.md)); it has not been measured on unseen data
yet.

**Carriers.** All 10 carriers of pathogenic BRCA1/BRCA2 variants in the 1000 Genomes 30x data are
reported as pathogenic with the expected HGVS name
([carriers_2.0.tsv](validation/pathogenic/results/carriers_2.0.tsv)).

**From FASTQ.** GIAB NovaSeq 30x HG001-HG007 against GIAB v4.2.1, gene loci: SNVs 1,334 / 4 / 7,
indels 235 / 1 / 2, no error in an exon ([giab_novaseq.tsv](validation/large_deletions/giab_novaseq.tsv)).

**Large deletions.** Simulated heterozygous events at 30x: 7 of 7 found with breakpoints, including
whole-gene deletions ([validation/large_deletions](validation/large_deletions/README.md)).

**Run time.** Small-variant step on the same reads and machine, 4 threads, median of 15 runs: 5.0 s
wall and 18.6 s CPU against 6.1 s and 19.1 s for GATK HaplotypeCaller 4.6.1.0
([call_time_2.0.tsv](validation/results/call_time_2.0.tsv)).

Development measurements: [docs/validation-2.md](docs/validation-2.md).

## Limitations

No clinical validation; the only real carriers have small variants, large events were simulated.
Whole genomes only (exomes, panels, amplicons, single-end reads: version 1.x). Exon copy number is
held back when depth depends strongly on GC content. Indel lengths in long homopolymers are
uncertain in the reads and in the truth.

# Version 1.x (Nextflow pipeline)

Version 1.1.0 (22 November 2026) and the unreleased 1.1.1 on `main` are a Nextflow pipeline of
external tools (BWA-MEM, GATK HaplotypeCaller or DeepVariant, Delly or Manta, CNVkit, Ensembl VEP,
mosdepth) for WGS, exome, panel and amplicon data. Their report:
[PDF](docs/paper/brca12-wgs-application-note.pdf), [HTML](docs/paper/brca12-wgs-application-note.html).
The start packages of 1.x are the ZIPs of the 1.x releases.

### Comparison with BRCA-analyzer

[BRCA-analyzer](https://github.com/aakechin/BRCA-analyzer) (Kechin et al. 2018, last commit February
2020) is the best-known open BRCA1/BRCA2 workflow. The table compares it, as described in its README
and code, with brca12-wgs 1.1.1. Feature by feature, brca12-wgs covers what BRCA-analyzer offers and
adds the rows it lacks; the one area where BRCA-analyzer is ahead is the size of its clinical
validation (last row).

| | brca12-wgs 1.1.1 | BRCA-analyzer |
|---|---|---|
| Data types | WGS, exome, hybrid-capture panels and amplicon panels (`--assay`), paired or single-end, Illumina or Ion Torrent | amplicon panels (MiSeq) |
| Input | FASTQ, BAM or CRAM | FASTQ |
| Reference | GRCh38 built in, no reference genome needed; GRCh37 BAM/CRAM lifted to GRCh38 while read; GRCh37 position given for every small variant | hg19 |
| Primer removal | `samtools ampliconclip` with a primer BED, share of clipped reads reported | cutPrimers, share of trimmed reads reported |
| Duplicates | marked (not for amplicons) | not marked |
| SNVs/indels | GATK 4 HaplotypeCaller or DeepVariant | Pisces (default), GATK 3 UnifiedGenotyper or FreeBayes, GATK 3 realignment/BQSR |
| Low allele fraction | mosaic candidates with GATK Mutect2 (`--mosaic`), validated by spike-ins | Pisces calls low fractions |
| CNVs | CNVkit (WGS, hybrid or amplicon mode, optional pooled normal reference) and per-exon dosage | none |
| Structural variants | Delly 1.3.3 (default) or Manta 1.6 (`--sv_caller manta`), plus read-end signatures for Alu insertions and extra tandem repeat copies, and read-pair tandem duplications | none |
| Annotation | Ensembl VEP (MANE Select, HGVS, gnomAD, SIFT/PolyPhen), your ClinVar VCF, optional SpliceAI/BayesDel | ANNOVAR (licence required), snpEff, ClinVar 2016 bundled |
| Legacy names | BIC-style names (e.g. 185delAG, 5382insC, 6174delT) computed from the MANE CDS | BIC names from the bundled BIC database |
| ACMG/AMP | hints per ClinGen ENIGMA v1.2 criterion incl. ENIGMA tables 4 and 9, never a classification | class from ClinVar/BIC |
| Read QC | reads, mapping, pairing, duplicates, insert size, error rate | read and index counts |
| Coverage | per exon (10/20/30x, MAPQ < 20 share), per target, uniformity, fold-80, on-target rate, every interval below 10x | per amplicon, uniformity figure |
| Several samples | sample sheet, parallel runs, cohort table with carrier counts | yes, joint table |
| Contamination | hint when a low-fraction variant is clearly present in another sample of the batch | same idea |
| Figures | depth per exon and MLPA-like exon dosage plot per gene | amplicon uniformity |
| Output | interactive HTML page, Markdown, Excel and JSON (schema `genome.brca12.v1`) | Excel, Word |
| Report language | English, German | English, Russian |
| Reproducibility | Nextflow, pinned conda environments, Docker/Singularity image, every command and tool version in the report | Python script, Docker image |
| Tests | unit tests and three full pipeline runs in CI | none in the repository |
| Open validation | GIAB HG001/HG002 (WGS, 2 exomes, Ion AmpliSeq), real pathogenic carriers, spike-ins incl. mosaics, real SVs checked in ONT long reads, 39 HPRC samples against assembly-based truth; all scripts in `validation/` | example data only |
| Clinical validation | none (research use only) | more than 900 patient samples, pathogenic variants confirmed by Sanger sequencing |

The last row cannot be matched with open data: it would need sequencing of characterised reference
DNA (e.g. Coriell) or access to a clinical cohort.

### Quick start

```bash
git clone https://github.com/pjlabsdev/brca12-wgs && cd brca12-wgs

# From FASTQ
nextflow run main.nf -profile conda \
  --sample sample --reads_r1 sample_R1.fastq.gz --reads_r2 sample_R2.fastq.gz \
  --reference GRCh38.fa --vep_cache ~/.vep --clinvar_vcf clinvar.vcf.gz \
  --outdir brca12_results --threads 8

# From an existing BAM/CRAM (alignment is skipped)
nextflow run main.nf -profile conda --sample sample --bam sample.bam \
  --reference GRCh38.fa --vep_cache ~/.vep --clinvar_vcf clinvar.vcf.gz

# Amplicon panel, single-end or paired, primers clipped, mosaic candidates, in the container
docker build -t brca12-wgs:1.1.1 .
nextflow run main.nf -profile docker --sample S1 --reads_r1 S1_R1.fastq.gz --reads_r2 S1_R2.fastq.gz \
  --assay amplicon --targets_bed amplicons.bed --primers_bed primers.bed --mosaic \
  --reference GRCh38.fa --vep_cache ~/.vep --clinvar_vcf clinvar.vcf.gz
```

Requirements: Nextflow ≥ 23.10, Java 17, and conda/mamba, Docker or Singularity (or the tools on
`PATH`). The container (`Dockerfile`, profiles `docker` and `singularity`, built in CI) holds every
tool at the pinned versions; VEP cache, reference and ClinVar are mounted from the host. The reference needs
`.fai`, `.dict` and the BWA index next to the FASTA. VEP needs an offline GRCh38 cache
(`vep_install -a cf -s homo_sapiens -y GRCh38`). ClinVar: `clinvar.vcf.gz` + `.tbi` from NCBI (GRCh38).

### Start packages (macOS, Linux, Windows)

Every release carries three ZIPs, `brca12-wgs-macos.zip`, `brca12-wgs-linux.zip` and
`brca12-wgs-windows.zip`; the latest is always at
`https://github.com/pjlabsdev/brca12-wgs/releases/latest/download/brca12-wgs-<system>.zip`. Each holds one folder with
the start file, a `README.txt` (English, then German) and the pipeline in `pipeline/`. Reference genome,
VEP cache, ClinVar and your data are not included; nothing is uploaded.

| System | Start | Needs |
|---|---|---|
| macOS | double-click `brca12-wgs-start.command` (first time: right-click, Open) | Java 17+, Nextflow, conda/mamba or Docker |
| Linux | `bash brca12-wgs-start.sh` | the same |
| Windows | double-click `brca12-wgs-start.bat`; it runs the start file in WSL 2 | WSL 2 (`wsl --install`), the rest inside WSL |

The start file asks for a BAM or CRAM (drag the file into the window, which inserts its path, or type
the path; under WSL a Windows path such as `D:\data\x.bam` is translated), then for the reference the
reads were aligned to, shows input, reference and output folder (`brca12-<sample>` in the Downloads
folder, under WSL the Windows one; always a new folder) and starts the pipeline after Enter, with one
line per finished step. At the end it lists the reports and opens the HTML report. Reference, VEP
cache, ClinVar VCF, the Nextflow program and the profile are asked once and kept in
`~/.config/brca12-wgs/start.conf`; further Nextflow options (for example local tool paths) go into `EXTRA_ARGS` there, environment settings such as `JAVA_HOME` or `PATH` into
`~/.config/brca12-wgs/env.sh`.

- **Language:** English; German when the system language is German. `BRCA12_LANG=en` or `=de` sets it.
- **Updates:** at every start the file asks GitHub for the latest release (one request, nothing about
  you or your data is sent). If it is newer, it offers the update (default no); on `y` the package for your system
  replaces the program files of the folder in place and is started again. Results and settings stay. `BRCA12_NO_UPDATE=1` switches the check off.
- **Disk drop-outs:** if the input or reference disk drops out (external USB disk), it waits until both
  are readable again and continues with `-resume`, at most `BRCA12_RESUME` times (3).
- `BRCA12_DRYRUN=1` stops after the overview. `start/build_zips.sh` builds the three ZIPs from the
  committed state; a GitHub Action attaches them to every published release.

### Several samples (batch) and Excel

Every run also writes `SAMPLE.xlsx` (overview with the research-use note, small variants with
GRCh38/GRCh37 positions, HGVS, BIC names, ClinVar, ACMG/AMP hints and quality flags, CNV, SV, exon
coverage, low-depth intervals, tool versions; no extra Python packages).

For a batch, list the samples in a sample sheet and start them together:

```bash
# samples.csv: sample,reads_r1,reads_r2,bam   (FASTQ pair or BAM/CRAM per line)
python3 bin/brca12_batch.py --samplesheet samples.csv --outdir batch --run-name RUN01 --jobs 2 -- \
  -profile conda --reference GRCh38.fa --vep_cache ~/.vep --clinvar_vcf clinvar.vcf.gz
```

Each sample runs as its own Nextflow run in `batch/<sample>/` (resumable alone with `--resume`).
`bin/brca12_cohort.py` then writes `batch/cohort/`: `cohort_samples.tsv` (one line per sample with
variant counts, uncertain exons, median exon depth), `cohort_variants.tsv` (all calls with the number
of carriers in the batch), `cohort_contamination.tsv` and `cohort.xlsx`. A **contamination hint**
is given when a variant has a low allele fraction (3 to 25 %) in one sample but is clearly
heterozygous or homozygous in another sample of the batch; the hint names the possible source. It is
a reason to check (identity SNPs, repeated library), not a finding.

### Exome, gene panels and amplicons

`--assay exome|panel|amplicon` with `--targets_bed` (the capture or amplicon intervals; contigs with
or without `chr`). Only targets that overlap BRCA1/BRCA2 are used.

- **Amplicons:** no duplicate marking; HaplotypeCaller without per-start downsampling;
  `--primers_bed` clips primers from both read ends with `samtools ampliconclip` (strand-aware when
  the BED has a strand column). Reads shorter than 30 bp after clipping are dropped.
- **CNVs:** CNVkit in hybrid (exome, panel) or amplicon mode. Without a reference from normal
  samples a single sample gives candidates only; build one with `cnvkit.py reference` from normals of
  the same assay and pass it with `--cnv_reference` (also possible for WGS). The per-exon dosage uses
  the median exon depth of both genes as baseline, so a whole-gene loss stays visible.
  The exon copy-number model against a reference cohort needs a panel of normal samples of the same
  assay (`brca12lib.exon_cnv.build_panel`); without one (`--exon_cnv_panel`) it is switched off.
- **R for CNVkit:** CNVkit segments with R and the Bioconductor package DNAcopy. The pipeline uses
  the `Rscript` next to `--cnvkit` (same environment), else the one on `PATH`, or `--rscript
  /path/to/Rscript`, checks before the run that it loads DNAcopy and stops with a clear message if
  not. After `cnvkit.py batch` it checks that segments were written: with `-p` CNVkit does not pass
  on errors of its worker processes.
- **Structural variants:** Delly (default) on the targeted reads, or Manta in exome mode
  (`--sv_caller manta`); skipped for single-end reads.
- **Coverage:** every target with mean and minimum depth and share of bases ≥ 20x; targets below
  `--min_target_depth` (30x) are listed. Summary: uniformity (share of target bases with at least
  0.2 x the mean depth), fold-80 base penalty, on-target rate and, for amplicons, the share of reads
  with a clipped primer. Exons not covered by any target are marked uncertain.
- **Ion Torrent:** `--platform iontorrent` (single-end FASTQ with only `--reads_r1`). Indels are
  flagged as unreliable (homopolymer errors of the platform) and mosaic candidates are SNVs only.

### Read QC and mosaic candidates

Every run writes `qc/read_qc.json` and a report section with reads, mapping, proper pairs,
duplicates, MAPQ 0, insert size, error rate and base quality over the gene regions, with warnings
(for example more than 30 % duplicates, error rate above 1 %).

`--mosaic` adds GATK Mutect2 in tumour-only mode over the gene regions. Calls that pass
FilterMutectCalls, have an allele fraction between `--mosaic_min_af` (0.02) and `--mosaic_max_af`
(0.30), at least `--mosaic_min_alt_reads` (3) supporting reads and `--mosaic_min_depth` (20) reads,
and that the germline caller did not report are listed as **mosaic candidates**, annotated like
germline variants. They always need confirmation by an orthogonal method; detection depends on depth
(see Validation).

### What it does

| Step | Tool | Output |
|---|---|---|
| Input check (GRCh38 via chr13/chr17 lengths, BED inside the loci) | `bin/brca12_prepare.py` | `qc/reference_check.json` |
| Alignment | BWA-MEM, samtools fixmate/sort/markdup/index (single-end and amplicon aware) | `alignment/` |
| Primer clipping (amplicon) | samtools ampliconclip | `alignment/*.primerclip.bam` |
| Read and target QC | samtools stats/idxstats/depth | `qc/read_qc.json` |
| SNVs/indels | GATK HaplotypeCaller (default) or DeepVariant (`--snv_caller deepvariant`) | `calls/<sample>.small.vcf.gz` |
| Mosaic candidates (`--mosaic`) | GATK Mutect2 + FilterMutectCalls | `calls/<sample>.mosaic.vcf.gz` |
| Structural variants | Delly (default; PASS, non-reference genotype, both ends of DEL/DUP/INV within ±1 Mb of the genes, at least 50 bp) or Manta (`--sv_caller manta`, breakpoints within ±1 Mb) | `calls/<sample>.delly.sv.vcf.gz` or `calls/<sample>.manta.diploidSV.vcf.gz` |
| CNVs | CNVkit (WGS, hybrid or amplicon; flat or `--cnv_reference`), plus per-exon dosage and, for WGS, exon copy number against an 80-genome reference cohort (`--exon_cnv_panel`, HMM over exons; `validation/exon_cnv/`) | `calls/cnvkit/`, `coverage/exon_cnv.json` |
| Per-gene extraction | bcftools norm/view with `brca12_regions.bed` | `variants/BRCA1.*`, `variants/BRCA2.*` |
| Annotation | Ensembl VEP (MANE, gnomAD, HGVS) + ClinVar (`--custom`) | `variants/*.vep.vcf.gz` |
| Exon coverage | mosdepth (MAPQ ≥ 20 and ≥ 0), samtools depth | `coverage/` |
| Report | `bin/brca12_report.py` | `SAMPLE.tsv`, `SAMPLE.findings.tsv`, `SAMPLE.exons.tsv`, `SAMPLE.json`, `SAMPLE.md`, `SAMPLE.html`, `brca12_commands.sh` |

The report has separate sections for BRCA1 SNVs/indels, BRCA2 SNVs/indels, BRCA1/BRCA2 CNVs,
BRCA1/BRCA2 structural variants, coverage per exon and uncertain regions, in English and German
(`--report_lang de` puts German first). The JSON (schema `genome.brca12.v1`) is meant for downstream tools; see
[docs/output.md](docs/output.md).

Gene loci (GRCh38, 1-based): BRCA1 chr17:43044295-43170327 (minus strand), BRCA2
chr13:32315077-32400268 (plus strand). Exons: MANE Select ENST00000357654 / NM_007294.4 (23 exons;
BRCA1 also shows the legacy numbering without exon 4) and ENST00000380152 / NM_000059.4 (27 exons),
generated from Ensembl with `bin/brca12_make_exons.py`.

### Figures in the report

The HTML report shows two figures per gene: mean depth per exon with the 10x and minimum-depth lines
(uncertain exons in orange) and the exon dosage relative to the chromosome median with the no-hint
band 0.65 to 1.35, an MLPA-like view of possible exon losses or gains. Plain inline SVG, readable in
print; dosage outliers are candidates, not CNV calls.

### Read QC notes on platform and duplicates

The read QC recognises the sequencing platform from the read-name format and notes MGI/DNBSEQ
reads (the pipeline is validated on Illumina data), a read group that names another platform than
the reads, and a BAM or CRAM without duplicate marking (no duplicate-marking step in the header and
0 % duplicates). Mark duplicates before the analysis (`samtools markdup`, Picard `MarkDuplicates`);
FASTQ input is marked by the pipeline itself. A task killed by a signal (external disk dropping out)
is run again up to `--signal_retries` times (default 2).

### Result page and languages

The HTML report is one interactive file in English and German (switch at the top), built like the
hla-wgs result page. The header gives sample, report number (a checksum over all results), input,
analysis date, program version, databases, depth over the exons and quality (passed or limited, with
the reason); every term explains itself on hover or tap. **Result** shows four counts, the overall
statement for BRCA1 and BRCA2 (no sign in the categories checked, entries of uncertain significance,
or findings that need confirmation), notices for low depth and read-check notes, the entries to
review, coverage per gene and method and limitations. **Details per gene** opens BRCA1 and BRCA2 with
figures, small variants, copy number, structural variants, exon coverage and low-depth regions, and a
run section with read check, tool versions and commands. The chosen language is remembered in the
browser. The font (IBM Plex Mono, SIL OFL 1.1, `assets/fonts/OFL.txt`) is embedded.

The HTML page and the Markdown report carry English and German; `--report_lang en|de` sets which
comes first. The JSON keeps German values (stable schema) and carries the disclaimer and limitations
in both languages.

There is no PDF step: the HTML page is the report. It works offline, and printing from the browser
prints the open tab with all genes expanded, with page numbers.

### Flagging uncertain results

- Exon **uncertain** if mean depth < 20x, fewer than 95 % of bases ≥ 20x, or more than 10 % of reads
  with MAPQ < 20 (pseudogene BRCA1P1, repeats). Thresholds: `--min_exon_depth`, `--min_exon_pct20`,
  `--max_mapq0`.
- Every interval below `--low_depth` (10x) inside the genes is listed.
- Variant quality flags: FILTER, DP < 15, GQ < 20, allele fraction outside 25-75 % for heterozygous
  calls, MQ < 40, location in an uncertain exon.

### ACMG/AMP hints

Automated pre-checks of single criteria following the ClinGen ENIGMA BRCA1/BRCA2 VCEP specifications
v1.2 (Criteria Specification Registry GN092 and GN097). **No classification is assigned.** ClinVar
significance and review status (stars) are shown separately.

| Criterion | Rule as implemented | Needs |
|---|---|---|
| BA1 / BS1 / BS1_Supporting | filtering allele frequency above 0.1 % / above 0.01 % / above 0.002 % in a non-founder population of gnomAD non-cancer, exomes and genomes considered separately | `--gnomad_exomes_vcf`, `--gnomad_genomes_vcf` |
| PM2_Supporting | absent from gnomAD non-cancer exomes and genomes; not for insertions, deletions or delins | both gnomAD files |
| PP3 / BP4 (protein) | missense or in-frame inside a functional domain: BayesDel no-AF ≥ 0.28 (BRCA1) or ≥ 0.30 (BRCA2) for PP3; ≤ 0.15 or ≤ 0.18 together with SpliceAI ≤ 0.1 for BP4 | `--bayesdel_tsv`, `--spliceai_vcf` |
| PP3 (splicing) | SpliceAI ≥ 0.2 for silent, missense, in-frame and intronic variants outside the ±1,2 sites | `--spliceai_vcf` |
| BP1_Strong | silent, missense or in-frame outside the functional domains and SpliceAI ≤ 0.1 | `--spliceai_vcf` |
| BP4 / BP7 | silent inside a domain, or intronic outside ±1,2, with SpliceAI ≤ 0.1; BP7 for silent in a domain and for intronic at or beyond +7/−21 | `--spliceai_vcf` |
| PVS1, PM5_PTC | ENIGMA decision trees, Table 4: strength per exon for termination codons (including the NMD boundaries), per splice-site substitution (±1,2) and for the initiation codon; a candidate hint only where no row applies (e.g. indels at a splice site) | bundled `assets/enigma/pvs1.tsv` |
| PS3 / BS3 | calibrated functional assays, Table 9 (4,729 variants) | bundled `assets/enigma/functional.tsv` |
| PP4 / BP5 | published combined likelihood ratios (multifactorial analysis) | bundled `assets/enigma/multifactorial.tsv` |
| exon DEL / DUP | Table 4 code next to CNV candidates and exon dosage hints (tandem status unknown) | bundled `assets/enigma/pvs1.tsv` |

Functional domains: BRCA1 RING 2-101, coiled-coil 1391-1424, BRCT 1650-1857; BRCA2 PALB2 binding
10-40, DNA binding 2481-3186 (amino acids).

The four evidence files are optional, bgzip-compressed and tabix-indexed, and you download them
yourself: gnomAD is open; SpliceAI scores and BayesDel (for example from dbNSFP) are free for
non-commercial research only and are not redistributed here. `--bayesdel_tsv` expects the columns
chrom, pos, ref, alt, BayesDel no-AF score. Without the gnomAD files the frequency hints fall back
to the highest VEP population frequency and are labelled as approximations. Without SpliceAI the
predictor criteria are reported as open.

The bundled tables come from the [ENIGMA track hub](https://hgdownload.soe.ucsc.edu/hubs/enigma/enigma.html)
(specifications v1.2, ClinGen data, research use only) and are rebuilt with
`bin/brca12_make_enigma.py`; `assets/enigma/SOURCE.json` holds URLs, row counts and checksums. Check
the version against the ClinGen CSpec registry before use.

Not implemented: PS1, PM3, BS2, BS4 and RNA evidence of the sample itself. The gnomAD read-depth conditions (at least 20x for BA1/BS1, 25x
for PM2_Supporting) are not checked; each hint says so. Known exceptions such as BRCA2 p.Lys3326Ter
are noted.

### Legacy names and GRCh37 positions

For comparison with older laboratory reports every small variant also carries its GRCh37 position
and BIC-style legacy names (`grch37Pos`, `bicNames`; shown next to HGVS in the report). Both loci
map to GRCh37 as one contiguous block (Ensembl assembly mapping): BRCA1 −1,847,983 bp, BRCA2
+574,137 bp. BIC numbering: BRCA1 c. + 119, BRCA2 c. + 228 (5'UTR one more, as c. has no position
0); introns use the legacy exon numbers (BRCA1 has no legacy exon 4). BIC itself is inconsistent for
deletions and insertions, so both the HGVS-based and the 5'-shifted name are given
(c.68_69del → 187delAG / 185delAG, c.5266dup → 5385insC / 5382insC, c.5946del → 6174delT).
Against the 4,464 BRCA Exchange entries with a nucleotide BIC name (release of 2026-03-08) one of the
computed names was identical in 89.3 % and matched position and type in 96.9 %; the rest differ in
spelling (for example `343del4` instead of `343delAAAG`). HGVS remains the reference nomenclature.

### Reproducibility

- Pinned versions in `envs/brca12.yml`, `envs/delly.yml` (Delly 1.3.3, native on Apple Silicon; its
  own environment because it needs a newer zlib than the VEP 113 perl stack) and
  `envs/manta.yml` (optional Manta 1.6, Python 2.7; its osx-64 package ships Linux binaries, so on a
  Mac run Manta from the container `quay.io/biocontainers/manta:1.6.0--h9ee0642_2`).
- The report lists the tool versions that actually ran.
- `brca12_commands.sh` contains every executed command verbatim; `pipeline_info/` holds the
  Nextflow trace, timeline and report.

### Limitations

- Single sample: CNVs are candidates only (no cohort for GATK gCNV); confirm by MLPA.
- Mosaics: at about 30x WGS, spiked variants at 5 % allele fraction were reported in 28 of 94 cases and
  at 20 % in 94 of 94; deeper data (panels, exomes) are needed for low fractions. Complex
  rearrangements are not reliably detected by short reads.
- Exome and panel data cover only what the capture covers; untargeted regions (for example the BRCA2
  3' UTR in both tested exomes) are listed as uncertain, not as negative.
- Mobile element insertions have no dedicated caller. Manta missed real Alu insertions in several
  1000 Genomes carriers; the Alu read-end signature recognises Alu sequence only and gives hints, not
  calls (see `validation/pathogenic/README.md`).
- Tandem duplications of 1 to 200 kb found by outward-facing read pairs and split reads are hints
  with approximate breakpoints. Tested on simulated duplications only; real ones between Alu
  elements can give fewer uniquely mapped pairs (`validation/tandem_dup/`).
- Extra copies of a tandem repeat unit are reported as hints from read ends, not as calls. For the
  common 126 bp copy upstream of BRCA1 exon 1 a marker base and the linked haplotype are checked as
  well, and 2 of the 3 signals are required (tuning set: 24 of 25 carriers, 0 of 25 non-carriers;
  independent set: 67 of 67 carriers, 1 of 53 non-carriers); together with allele realignment it
  found 116 of 116 carriers in a preregistered test (4 calls in 84 non-carriers with thin long-read
  coverage). Realignment needs the allele sequence and covers six known alleles so far, three of them pathogenic
  founder rearrangements (simulated carriers only, see below). Other tandem
  copies rely on clipped reads
  alone and can be missed at low depth. Indel lengths in long homopolymers can differ from
  assembly-based truth (BRCA1 3' UTR poly-T).
- DeepVariant on macOS is only available via Docker; the default is GATK HaplotypeCaller.

### Tests

```bash
python3 -m unittest discover -s tests   # report logic on synthetic data
bash tests/run_stub_pipeline.sh         # full Nextflow run with stand-in tools
bash tests/run_stub_batch.sh            # two samples from a sample sheet, then the cohort summary
```

Both run in GitHub Actions on every push. They check the pipeline wiring and the reporting logic,
not the accuracy of the external callers.

### Validation (GIAB HG001, HG002)

Small-variant calls were compared with the GIAB v4.2.1 truth sets inside the GIAB high-confidence
part of BRCA1/BRCA2. Reads were taken from GIAB Illumina data at about 30-36x and run from FASTQ.

| Sample | SNV recall / precision | Indel recall / precision | Exons ±20 bp |
|---|---|---|---|
| HG001 | 269/269 · 0.996 | 48/49 · 0.980 | 22/22 found, 0 FP |
| HG002 | 95/95 · 1.000 | 19/20 · 0.950 | 12/12 found, 0 FP |

Both indel misses are genotype errors in intronic homopolymers at 12-14x, and the report flags both.
This is a targeted benchmark: reads were extracted around the genes and realigned to chr13/chr17
only. Annotation and CNVs were not part of it, and neither sample carries a pathogenic variant.
Method, the three discordant calls, limitations and a script to reproduce it are in
[validation/README.md](validation/README.md).

Five more GIAB genomes (HG003 to HG007, two further ancestries) were tested with a plan frozen
before the first run ([validation/giab_more](validation/giab_more/README.md)): all 94 exonic
variants found, no false positive in the exons; in the whole gene loci 891 of 894 SNVs and 158 of
160 indels. Two samples missed the preset SNV threshold of 0.99 (HG004 precision 0.977, HG005
recall 0.988). The HG004 errors came from soft-clipped poly-G read ends and are fixed (such ends
are now hard-clipped before calling); the three HG005 misses are intronic sites with 8 to 22 reads
in 2x250 bp reads and remain.

### Validation with pathogenic variants, large deletions and Alu insertions

Three further experiments, all for research use and none a clinical validation:

| Experiment | Result |
|---|---|
| 10 real carriers of pathogenic SNVs/indels (1000 Genomes) | 10 of 10 called heterozygous, GQ 99 |
| 185 small variants spiked into real HG002 reads (SNVs, indels up to 40 bp) | 185 of 185 called, no false positive in the exons |
| 12 large events spiked into real reads (120 bp to whole gene, 2 duplications, 1 Alu) | Manta 12 of 12; CNVkit 3 of 12 (0 of 12 before a fix in 1.1.0); exon dosage hint 9 of 11 |
| Real deletions in BRCA1 (1000 Genomes, not disease-causing) | 1,081 bp: 6 of 6 carriers; 271 bp: 2 of 3 |
| Real Alu insertions in BRCA2 (1000 Genomes, not disease-causing) | called in 4 of 11 carriers; read-end signature in 11 of 11 and in 0 of 47 non-carrier evaluations |
| Delly 1.3.3 versus Manta 1.6, preregistered: 40 deletions, 20 inversions, 40 tandem duplications spiked into real reads, 3 depths | deletions 108 vs 105 of 120, inversions 60 vs 60, duplications 118 vs 109 of 120, no false call for either; 200 real genomes: 1 call the long reads do not confirm ([validation/sv_delly](validation/sv_delly/README.md)) |
| 40 tandem duplications of 1 to 20 kb spiked into real reads, 3 depths (preregistered) | outward read pairs 119 of 120 (Manta 109 of 120), no false call in 147 simulated analyses; 1 unconfirmed call in 200 real genomes ([validation/tandem_dup](validation/tandem_dup/README.md)) |

Spiked variants are simulated variants in real reads, not patient samples. Single-sample CNVkit
does not find events below about 10 kb; exon-level events currently rest on Manta. No real sample
with a pathogenic exon deletion, duplication or Alu insertion was available. Details, tables and
limits: [validation/pathogenic/README.md](validation/pathogenic/README.md).

### Validation on exome and amplicon data

Three public GIAB data sets, re-aligned from FASTQ to GRCh38 and compared with GIAB v4.2.1
(`validation/targeted/run_targeted.sh`). Counts are inside the targets and the GIAB confident regions.

| Data set | SNVs found | SNV false positives | Indels | Notes |
|---|---|---|---|---|
| HG002, Agilent SureSelect v5 exome (paired) | 10 of 12 | 0 | 0 of 1 | all misses in the BRCA2 3' UTR with 0-2 reads in the original data; flagged as uncertain |
| HG001, Illumina TruSeq exome (paired, vendor BED) | 15 of 17 | 0 | 1 of 2, 1 FP | same 3' UTR region; the indel FP is a genotype error at 2 reads |
| HG002, Ion AmpliSeq exome (single-end amplicons) | 8 of 8 | 3, all flagged for allele balance | 98 FP | Ion homopolymer errors: indels are flagged with `--platform iontorrent` |

With `--mosaic`, none of the three data sets produced a mosaic candidate. The minimum of 3
supporting reads and 20x depth and the SNV-only rule for Ion Torrent were set after a first run on
these data (which gave 4 candidates for the TruSeq exome, all with 2 supporting reads at 8x, and 23
indel candidates for Ion Torrent), so this is not an independent test of those thresholds. The same
GIAB HG002 WGS benchmark run inside the Docker image gave the same result as the conda run (SNVs
95 of 95, indels 19 of 20, exons ±20 bp 12 of 12, one indel false positive).

### Validation of mosaic candidates

94 small variants (SNVs and indels up to 40 bp) were spiked into real HG002 reads (about 30x) at
allele fractions of 5 to 30 %, plus a negative control (`validation/pathogenic/run_mosaic.sh`).

| Allele fraction | Mosaic candidates | Germline caller | Reported in either list | False positives |
|---|---|---|---|---|
| 5 % | 16 | 12 | 28 of 94 | 0 |
| 10 % | 19 | 46 | 65 of 94 | 0 |
| 15 % | 15 | 70 | 85 of 94 | 0 |
| 20 % | 4 | 90 | 94 of 94 | 0 |
| 30 % | 2 | 92 | 94 of 94 | 0 |
| negative control | 0 | 0 | none spiked | 0 |

Germline calls at these fractions carry the flag "unusual allele balance". At 30x, about 1.5 reads
carry a 5 % variant, which sets the limit; spiked variants are simulated, not patient samples.

### Validation against assembly-based truth (HPRC) and long reads

39 samples of the Human Pangenome Reference Consortium are also in the 1000 Genomes 30x data. Their
haplotype-resolved assemblies give a truth for the whole of both genes that does not depend on
short reads (`validation/hprc/`):

| Region | Type | Truth | Found | False positives |
|---|---|---|---|---|
| Exons ±20 bp | SNV | 590 | 590 | 0 |
| Exons ±20 bp | Indel | 86 | 68 | 10 |
| Gene loci | SNV | 8,095 | 8,026 | 100 |
| Gene loci | Indel | 3,312 | 2,494 | 392 |

16 of the 18 missed and 9 of the 10 false exon indels lie in one poly-T stretch of the BRCA1 3' UTR
(chr17:43044804-43044817); outside it the exon indels are 41 of 43 with 1 false positive. Of the
larger variants, the intronic BRCA2 Alu insertion showed the read-end signature in 6 of 6 carriers
and 0 of 33 non-carriers, a BRCA1 VNTR was called in 8 of 14 carriers, and a 126 bp tandem-repeat
insertion in 0 of 19 by Manta and the small-variant caller. A tandem-copy signature, added for this
reason (allele realignment, or 2 of 3 signals: clipped reads at both unit borders, a marker base of
the extra copy, and tag SNPs of the haplotype the copy sits on), finds it in 19 of 19 HPRC carriers
and 6 of 6 carriers
confirmed by ONT long reads, with no signature in the 25 non-carriers
(`validation/hprc/tandem_copy_eval.py`; the rules were set on these samples). In 120 further
1KG-ONT samples not used for tuning it finds 67 of 67 long-read carriers and 1 of 53 non-carriers;
that sample (HG02687) shows all three signals and has only 8 spanning long reads, 1 with the
insertion. The haplotype count agrees with the long-read zygosity in 66 of 67 carriers.

Known alleles from the assemblies (the 126 bp copy and the common intronic BRCA2 Alu insertion) are
also genotyped by allele-aware realignment of the reads near the site against the reference and the
allele haplotype. This method was frozen and its test registered before the data were fetched
(`validation/longread/frozen/`): in 200 new 1KG-ONT samples it found the tandem copy in 116 of 116
long-read carriers (4 calls in 84 non-carriers, all with 3 to 6 spanning long reads) and the Alu
insertion in 25 of 25 carriers with no call in 175 non-carriers and the right genotype in 25 of 25.
Read-end signatures alone found 97 of 116 and 19 of 25. A registered addendum added the 980 bp
BRCA1 intronic deletion: 10 of 10 carriers, no call in 198 non-carriers, genotype 10 of 10.
Three pathogenic founder rearrangements with published base-pair breakpoints are in the same
catalog and are flagged as pathogenic in the report: BRCA2 c.156_157insAlu, the BRCA1 exon 13
duplication and the Dutch BRCA1 exon 13 deletion of 3,835 bp. No carrier genome is public, so the
preregistered tests use simulated carriers in real HG002 reads at about 30x, 15x and 10x, and 200
real 1000 Genomes genomes as non-carriers (`validation/pathogenic/founder/`): c.156_157insAlu 89 of
90 (Manta on the same reads 5 of 90), exon 13 deletion 29 of 30 (Manta 27 of 30), exon 13
duplication 9 of 30 in the frozen test and 58 of 60 in a registered confirmation after a fix
(Manta 37 of 60); no call in 24 to 27 simulated and 200 real non-carriers per allele.
Paragraph, given the same allele sequences and reads, found 114 of 116 (102 with PASS) and 23 of 25
(12 with PASS) and called the same 4 long-read non-carriers (`validation/longread/paragraph/`). ExpansionHunter v5 with a locus definition
for the tandem copy found 14 of 19 HPRC carriers and 54 of 64 independent carriers.

Oxford Nanopore reads of the 1KG-ONT cohort (`validation/longread/`) confirm the short-read SV
results: for the 11 tested samples the pipeline agrees with the long reads in 26 of 26 sample-site
pairs. The only disagreement with the 1000 Genomes panel (271 bp deletion in HG01796) is absent in
all 26 spanning long reads, so the panel genotype is most likely wrong. Across all 1,019 ONT samples, 18 events of 50 bp or more
were found inside the gene loci, none in an exon; the 126 bp tandem-repeat insertion is carried by
552 of 1,004 samples.

## Deutsch (Kurzfassung)

brca12-wgs 2.0 untersucht BRCA1 und BRCA2 aus Genomdaten (FASTQ, BAM oder CRAM, nur GRCh38) mit
einem Rust-Programm ohne externe Werkzeuge: kleine Varianten, Strukturvarianten, Exon-Kopienzahl
und Abdeckung, Ergebnis je Gen als HTML (Deutsch und Englisch), TSV und JSON. Nur für Forschung
(RUO). Ergebnisse dürfen nicht ohne klinisch validierte Bestätigung medizinisch interpretiert werden.

## Contributing

Bug reports, validation results and code are welcome: see [CONTRIBUTING.md](CONTRIBUTING.md).
Most wanted: genomes with confirmed large deletions or duplications of BRCA1/BRCA2 (MLPA), which so far were only simulated, and validation on other sequencing platforms.

## Citation

Jungwirth P. brca12-wgs: BRCA1/BRCA2 germline analysis from whole-genome sequencing (GRCh38).
Zenodo, 2026. https://doi.org/10.5281/zenodo.24173638 (all versions; it always points to the newest
release; see also [CITATION.cff](CITATION.cff)).

Author: Peter Jungwirth, PJ Labs, ORCID [0009-0001-3351-1179](https://orcid.org/0009-0001-3351-1179)

## Licence

MIT, see [LICENSE](LICENSE). Version 2.0 uses only Rust crates under permissive licences. The 1.x
pipeline calls third-party tools that keep their own licences (GATK BSD-3, Delly BSD-3, Manta GPL-3,
CNVkit Apache-2.0, VEP Apache-2.0, BWA GPL-3, samtools/bcftools MIT, mosdepth MIT); they are
installed separately and not redistributed here.
