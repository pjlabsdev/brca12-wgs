# MCP server for agents

    brca12-wgs mcp

A Model Context Protocol server over stdio (JSON-RPC 2.0, one message per line), so that Claude and
other agents can run brca12-wgs and read what it did. It shows the same data as the result files and
the [run log](log.md), never other data, and works only on this computer: it starts the program
itself as a child process and reads files, nothing goes over the network. Runs it started end with
the server. Example configuration of a client:

    {"mcpServers": {"brca12-wgs": {"command": "/path/to/brca12-wgs", "args": ["mcp"]}}}

Resources: every manual page as `brca12-wgs://manual/NAME` and the result and log files of the runs
the server started.

## run_start

Starts an [analysis](run.md): `inputs` (two FASTQ files or one BAM/CRAM), `prefix`, optional
`reference` (not needed: GRCh38 is built in), `threads` and `trace`. Returns `run_id`, `prefix` and the path of the log.

## run_status

State (`running`, `finished`, `failed`, `interrupted`, `cancelled`), last step, last sign of life and
the error with its [code](errors.md) if the run failed. Give `run_id`, or `prefix` for any run with
a log.

## run_cancel

Stops a run this server started (the only changing action). Its partial files stay; the log ends
without `end_run`.

## result_read

`PREFIX.json` ([output](../output-2.md)); with `gene` only the rows of BRCA1 or BRCA2.

## log_read

Events of `PREFIX.log.jsonl`, filtered by `kind`, `step`, `contains` and `after_seq`, at most `limit`
(default 200, the last ones when more match).

## explain

Everything the run recorded about one `element`: a gene (`BRCA1`), an exon (`BRCA2 Exon 11`) or a
position (`chr17:43064827`, within 10 bp): decisions with reasons and values, trace events, the
variants at a position, the gene result and errors.

## version

Version and commit, the schemas written (`genome.log.v1`, `genome.brca12.v2`, `genome.report.v1`)
and the annotation sources compiled in.
