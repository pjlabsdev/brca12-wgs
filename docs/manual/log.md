# Run log

Every [analysis](run.md) writes a log next to its results:

- `PREFIX.log.jsonl`: one JSON object per line, schema `genome.log.v1`, for programs
- `PREFIX.log.txt`: the same events as readable lines, for people

Both are written line by line at once, so the log of an interrupted run is readable up to the point
where it stopped. The log names files without their folders and never holds read sequences, base
qualities or read names.

## Fields of every event

| Field | Meaning |
|---|---|
| `schema` | always `genome.log.v1` |
| `seq` | number of the event in the run, from 1 |
| `t` | seconds since the start of the run |
| `kind` | one of the kinds below |

## Kinds

| Kind | When | Further fields |
|---|---|---|
| `header` | after the checks of the inputs | `tool`, `version`, `commit`, `platform` (os, arch, cpus), `mode` (`fastq` or `aligned`), `command`, `parameters`, `environment_set` (every `BRCA12_*` variable that is set), `defaults` (every switch with its default), `inputs` and `reference` (name, `bytes`, `crc32`, `crc32_scope`) |
| `begin` | a step starts | `step` |
| `end` | a step ends | `step`, `seconds`, `peak_mb` (peak memory so far; Linux only, otherwise null), `counts` |
| `decision` | the program decided something on its own | `step`, `subject`, `decision`, `reason`, `values` |
| `trace` | detail for positions named with `--trace` | `element`, `what`, `values` |
| `note` | a message, also the sign of life every 20 million FASTQ pairs | `step`, `text` |
| `warn` | something to look at | `step`, `text` |
| `error` | the run ends with an error | `code`, `message`, `what`, `cause`, `fix` ([error codes](errors.md)) |
| `end_run` | last line of a finished run | `ok`, `seconds`, `peak_mb`, `outputs` (files written) |

A run that ends without `end_run` was interrupted (killed, power loss). A run that fails writes an
`error` event and an `end_run` with `ok: false` as its last lines.

## Steps and their counts

| Step | Counts |
|---|---|
| `align` (FASTQ only) | `bam`; a note with read pairs read, kept and not of the targets |
| `coverage` | `exons`, `low_coverage_intervals` |
| `read_qc` | `reads_in_regions`, `duplicate_pct`, `mapq0_pct` |
| `small_variants` | `alleles`, `pass`, `pathogenic`, `candidate` |
| `exon_copy_number` | `enabled`, `calls`, `hints`, `gc_slope_per_10pct` |
| `structural_variants` | `rows`, `pathogenic`, `candidate` |
| `write_results` | `files` |
| `report_part` | `file` |

## Decisions

The same decisions are in `PREFIX.json` under `decisions` and on the Details tab of the result page.

- `coverage`: every exon marked uncertain, with the reason (depth, share of bases at 20x, share of
  reads with low mapping quality).
- `annotation`: every pathogenic or candidate allele in a gene, with ClinVar, consequence and filter.
- `exon_copy_number`: a copy number not determined (no control windows, or the GC gate with the
  measured slope) and every exon deletion or duplication with its quality.
- `structural_variants`: every structural variant or known allele listed.
- `result`: the result of each gene and why (findings, or the coverage that makes it assessable).
- `read_input`: a retry after an I/O error on the FASTQ input.

## Following one variant

`--trace chr17:43064827` (or `BRCA12_TRACE=chr17:43064827,chr13:32340300`) adds a `trace` event for
every variant site within 10 bp: its alleles, the number of reads, the log10 likelihood of every
genotype, QUAL and whether it was called.
