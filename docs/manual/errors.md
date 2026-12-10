# Error codes

Every way a run of `brca12-wgs` can end with an error has a stable code. The program prints it on
stderr as `error BW-Ennn: message` followed by what to do, writes it as an `error` event to the run log
(`PREFIX.log.jsonl`, see [run log](log.md)) and ends with exit code 1. A code never changes its meaning;
new situations get new numbers. The table in the source is `src/errors.rs`; a test checks that every code
there has a section here. Without arguments the program prints its usage lines and ends with exit code 2.

| Code | What |
|---|---|
| [BW-E001](#bw-e001) | wrong command line |
| [BW-E010](#bw-e010) | input file not found |
| [BW-E011](#bw-e011) | input file empty |
| [BW-E012](#bw-e012) | input is a folder |
| [BW-E013](#bw-e013) | index missing |
| [BW-E014](#bw-e014) | input damaged |
| [BW-E015](#bw-e015) | input not readable |
| [BW-E016](#bw-e016) | FASTQ format error |
| [BW-E017](#bw-e017) | reference missing |
| [BW-E018](#bw-e018) | no reads of BRCA1/BRCA2 |
| [BW-E019](#bw-e019) | reference does not fit |
| [BW-E020](#bw-e020) | results cannot be written |
| [BW-E021](#bw-e021) | result file unreadable |
| [BW-E099](#bw-e099) | internal error |

## BW-E001

**What:** wrong command line.

**Cause:** too few arguments, an unknown subcommand or a value that is not a number.

**What to do:** run brca12-wgs without arguments to see the usage lines, or use the start file.

## BW-E010

**What:** input file not found.

**Cause:** a FASTQ, BAM, CRAM, BED or reference path does not exist.

**What to do:** check the path; paths with spaces must be quoted.

## BW-E011

**What:** input file empty.

**Cause:** a file of size 0, often an interrupted download or copy.

**What to do:** copy or download the file again.

## BW-E012

**What:** input is a folder.

**Cause:** a folder was given where a file is expected.

**What to do:** give the file inside the folder.

## BW-E013

**What:** index missing.

**Cause:** a BAM or CRAM file needs its index (.bai, .csi or .crai) next to it.

**What to do:** create it with: samtools index FILE.

## BW-E014

**What:** input damaged.

**Cause:** the BAM, CRAM or FASTQ file is not valid or ends early (truncated download, failing disk).

**What to do:** check the file (samtools quickcheck, gzip -t) and copy it again.

## BW-E015

**What:** input not readable.

**Cause:** reading failed again after all retries (disconnected drive, network share gone).

**What to do:** reconnect the drive or copy the input to a local disk; BRCA12_IO_RETRIES sets the number of retries.

## BW-E016

**What:** FASTQ format error.

**Cause:** a record is malformed, or the two FASTQ files do not hold the same pairs in the same order.

**What to do:** give the R1 and R2 files of the same run; check them with a FASTQ validator.

## BW-E017

**What:** reference missing.

**Cause:** a read of a CRAM file lies outside the part of GRCh38 built into the program (other --regions), or the FASTA given has no .fai index next to it.

**What to do:** give the GRCh38 FASTA the CRAM was compressed with by --reference, with its index (samtools faidx).

## BW-E018

**What:** no reads of BRCA1/BRCA2.

**Cause:** no read pair of the FASTQ files belongs to the gene regions: wrong files, or another species or reference.

**What to do:** give whole-genome FASTQ of a human sample, or a BAM/CRAM aligned to GRCh38.

## BW-E019

**What:** reference does not fit.

**Cause:** a gene region or transcript is not in the reference, the MANE transcript does not translate on it, or chr13/chr17 of the input have other lengths than in GRCh38 (another assembly).

**What to do:** use data aligned to GRCh38 (chromosome names chr13, chr17), or give the FASTA the data were aligned to by --reference.

## BW-E020

**What:** results cannot be written.

**Cause:** the output folder does not exist or is read-only, or the disk is full.

**What to do:** choose a writable folder with free space as OUTPREFIX.

## BW-E021

**What:** result file unreadable.

**Cause:** the JSON or log given to brca12-wgs html or diag is missing or not a brca12-wgs 2 result.

**What to do:** give the PREFIX.json or PREFIX.log.jsonl written by a run.

## BW-E099

**What:** internal error.

**Cause:** a state the program does not expect (a bug).

**What to do:** send the diagnostic package (brca12-wgs diag PREFIX) with a description to the issue tracker.
