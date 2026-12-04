# Procedures

## Analyse a genome

1. Double-click the [start file](start-file.md), or run the [analysis](run.md) on the command line.
2. Read the result per gene on the result page; the Details tab shows exons, variants, copy number,
   structural variants and the automatic decisions.

## Check a result

- `PREFIX.log.txt` lists every step with its counts and every automatic decision with its reason
  ([run log](log.md)).
- `brca12-wgs pileup BAM chrom:pos` shows the reads at one position ([pileup](pileup.md)).

## Follow one variant

Run the analysis again with `--trace chrom:pos`; the run log then holds the genotype likelihoods of
every site within 10 bp and whether it was called.

## Follow a run with an agent

Add the [MCP server](mcp.md) to the agent (`brca12-wgs mcp`); it can start a run, follow it and
explain the result of a gene, an exon or a position from the run log.

## Report a bug

`brca12-wgs diag PREFIX` writes `PREFIX.diag.tar` ([diagnostic package](diag.md)) with the run log and
the version, without reads or results. Attach it with a description of the problem.
