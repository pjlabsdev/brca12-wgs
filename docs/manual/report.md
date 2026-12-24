# Report part for Genome

    brca12-wgs report PREFIX.json [--text de|en]

Every [analysis](run.md) writes `PREFIX.report.json` (schema `genome.report.v1`), the part of the
overall report of Genome. It is derived only from `PREFIX.json` and the header of the
[run log](log.md); Genome assembles the parts and computes nothing itself. `brca12-wgs report` writes
it again; `--text de` or `--text en` also prints it as plain text.

| Field | Content |
|---|---|
| `head` | title, tool, version, commit, sample, inputs (name, size, crc32), data versions (MANE Select, ClinVar, gnomAD), run time, the result file with its crc32, the research-use notice |
| `findings` | the result of each gene (pathogenic, to confirm, none, not assessable) with the variants or events behind it, how many variants and repeats the reads do not settle (`uncertain-places`, `partial`), and the exon copy number when it could not be judged; each with `certainty` and `source` (path in `PREFIX.json`) |
| `results` | tables of the result per gene (small variants with PASS and uncertain ones side by side) and of the findings, a chart of the exons by status, and, when there are any, tables of the variants with an uncertain genotype (`uncertain_variants`) and of the repeats the reads do not decide (`uncertain_repeats`), see [call](call.md) |
| `quality` | depth of the coding exons per gene (at least 15x and 80 % of bases at 20x), exon copy number determined, reads and duplicates; `ok` false when a requirement fails |
| `method`, `validation`, `limits`, `references` | texts; the validation numbers come from [docs/validation-2.md](../validation-2.md) (a test compares them) |
| `messages` | all texts in German and English (Fluent syntax); texts in the part are keys with arguments |
| `checksum` | crc32 of the part as compact JSON without this field |

"No pathogenic variant found" has the certainty `certain` only when nothing is left open. Otherwise it
is `partial`, and the sentence names what is not ruled out (`not_ruled_out` of the gene in
`PREFIX.json`): exon deletions and duplications when the exon copy number was not determined, variants
in uncertain exons, variants at coding places the reads do not decide. With `BRCA12_LOW_GQ=0` nothing
is marked, and findings, tables and limits are the ones before this change.
