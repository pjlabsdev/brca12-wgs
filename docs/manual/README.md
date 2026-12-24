# brca12-wgs 2.0 manual

One page per command, per file format and per procedure of the Rust program `brca12-wgs` 2.0. Every
page is also readable without the others. A test (`tests/manual.rs`) checks that every command of the
program has its page, that every environment switch is documented and that every link resolves.
Research use only.

## Commands

| Command | Page |
|---|---|
| `brca12-wgs INPUT.bam OUTPREFIX`, `brca12-wgs R1.fastq.gz R2.fastq.gz OUTPREFIX`, `brca12-wgs INPUT.cram OUTPREFIX --reference REF.fa` | [Analysis](run.md) |
| `brca12-wgs html PREFIX.json` | [Result page again](html.md) |
| `brca12-wgs report PREFIX.json [--text de\|en]` | [Report part for Genome](report.md) |
| `brca12-wgs diag PREFIX` | [Diagnostic package](diag.md) |
| `brca12-wgs update [--check]` | [Update](update.md) |
| `brca12-wgs mcp` | [MCP server for agents](mcp.md) |
| `brca12-wgs coverage BAM` | [Exon coverage](coverage.md) |
| `brca12-wgs depth BAM chrom:start-end` | [Depth per base](depth.md) |
| `brca12-wgs exons BAM` | [Exon table](exons.md) |
| `brca12-wgs readqc BAM` | [Read statistics](readqc.md) |
| `brca12-wgs call BAM OUT.vcf` | [Small variants as VCF](call.md) |
| `brca12-wgs annotate VCF` | [HGVS annotation](annotate.md) |
| `brca12-wgs exon-cnv BAM` | [Exon copy number](exon-cnv.md) |
| `brca12-wgs sv BAM` | [Structural variants](sv.md) |
| `brca12-wgs pileup BAM chrom:pos` | [Bases at one position](pileup.md) |
| `brca12-wgs build-refpack GRCh38.fa OUT.pack.gz` | [Built-in reference](build-refpack.md) |
| `brca12-wgs --version` (or `-V`) | the version of the program |
| `brca12-validate compare`, `brca12-validate collect` | [Validation program](validate.md) |

## Files

| File | Page |
|---|---|
| `PREFIX.tsv`, `PREFIX.variants.tsv`, `PREFIX.exons.tsv`, `PREFIX.sv.tsv`, `PREFIX.repeats.tsv`, `PREFIX.json` (`genome.brca12.v2`), `PREFIX.html`, `PREFIX.bam` | [Output](../output-2.md) |
| `PREFIX.report.json` (`genome.report.v1`) | [Report part](report.md) |
| `PREFIX.log.jsonl`, `PREFIX.log.txt` | [Run log](log.md) |
| error codes `BW-Ennn` | [Error codes](errors.md) |
| `BRCA12_*` environment variables | [Switches](switches.md) |

## Procedures

| Task | Page |
|---|---|
| First run with the start file | [Start file](start-file.md) |
| Analyse, check a result, follow one variant, report a bug | [Procedures](procedures.md) |
| Reproduce the validation | [Validation](../validation-2.md) |
