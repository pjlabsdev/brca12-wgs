# Report part for Genome

    brca12-wgs report PREFIX.json [--text de|en]

Every [analysis](run.md) writes `PREFIX.report.json` (schema `genome.report.v1`), the part of the
overall report of Genome. It is derived only from `PREFIX.json` and the header of the
[run log](log.md); Genome assembles the parts and computes nothing itself. `brca12-wgs report` writes
it again; `--text de` or `--text en` also prints it as plain text.

| Field | Content |
|---|---|
| `head` | title, tool, version, commit, sample, inputs (name, size, crc32), data versions (MANE Select, ClinVar, gnomAD), run time, the result file with its crc32, the research-use notice |
| `findings` | the result of each gene (pathogenic, to confirm, none, not assessable) with the variants or events behind it, and the exon copy number when it could not be judged; each with `certainty` and `source` (path in `PREFIX.json`) |
| `results` | tables of the result per gene and of the findings, and a chart of the exons by status |
| `quality` | depth of the coding exons per gene (at least 15x and 80 % of bases at 20x), exon copy number determined, reads and duplicates; `ok` false when a requirement fails |
| `method`, `validation`, `limits`, `references` | texts; the validation numbers come from [docs/validation-2.md](../validation-2.md) (a test compares them) |
| `messages` | all texts in German and English (Fluent syntax); texts in the part are keys with arguments |
| `checksum` | crc32 of the part as compact JSON without this field |
