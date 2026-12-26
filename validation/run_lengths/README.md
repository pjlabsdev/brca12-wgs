# Known run lengths and reads split by chromosome

Research use only. Not a clinical validation.

After [certainty](../certainty/README.md) nearly all errors left were lengths of homopolymer runs.
This step gives the call of a run two more sources ([call](../../docs/manual/call.md)):

- **The chromosome of a read pair.** Certain heterozygous SNVs outside the repeats (PASS, GQ 60 and
  more) are put in phase by the pairs that cover two of them; a pair that shows one of them belongs
  to one chromosome. A second length on one chromosome alone is slippage, one on each chromosome is a
  heterozygous run (`src/phase.rs`).
- **What is known of the run.** `assets/brca12_run_lengths.tsv` has for 162 runs how many assembled
  chromosomes of the 130 development genomes have which length, and how far off the true length the
  reads of these genomes show it. Runs of similar length differ much there: of two runs of 26 and 28
  bases one shows its length in 71 % of the reads that span it, the other in 97 %. A length nobody has
  shown keeps a small share, so the reads can still call it.

## Result

Samples, truth and counting are those of [certainty](../certainty/README.md). *main* is the state
before (f213ad4), *new* has both sources. Gene loci, SNVs and indels together; wrong are calls that
differ from the truth plus missed variants (`results/certainty.tsv`, there also by type and exons).

| Samples | Caller | Wrong, stated as certain | Wrong, marked as uncertain | Together |
|---|---|---|---|---|
| check, 92 | main | 179 | 770 | 949 |
| check, 92 | new | 181 | 667 | 848 |
| check, 92 | GATK | 1470 | 0 | 1470 |
| development, 130 | main | 252 | 938 | 1190 |
| development, 130 | new | 251 | 861 | 1112 |
| development, 130 | GATK | 2143 | 0 | 2143 |
| GIAB HG002-HG004, 6 runs | main | 1 | 8 | 9 |
| GIAB HG002-HG004, 6 runs | new | 1 | 10 | 11 |

Each development genome was measured with a table made without it (`BRCA12_RUN_FILE`,
`BRCA12_PANEL_FILE`). The check genomes and GIAB are not in the table; they are **not unseen data**.

**Not better: what passes as certain.** Two statements more on the check genomes, one less on the
development genomes, which is no difference. These are nearly all runs whose reads contradict the
assembly, so another way of weighing the same reads does not change them.

**Not better: samples prepared with PCR.** The two additional GIAB errors are runs at chr13:32344166
(HG002) and chr13:32358476 (HG003) with GQ 6 and 4, both marked as uncertain. The table comes from
PCR-free genomes. Taking the extra slippage of such samples from runs of the same length instead of
from the run itself did not change these two and is left out.

The limits for certain were left as they are: at a limit of GQ 10 instead of 30 about 2 % of the
additional certain lengths would be wrong.

The run time is the same (`call` on the slice of a check genome, median of 3: 2.2 and 2.3 s, 4 cores).

## Off switches

With `BRCA12_PHASE=0 BRCA12_RUN_PRIOR=0` calls and list of repeats are byte-identical to those of main
(10 check genomes, the six GIAB runs, two GRCh37 genomes).

## Again

    BRCA12_DEBUG_POS=0 brca12-wgs call S.bam /dev/null 2>&1 | grep "^run" > SEEN/S.txt
    python3 known_lengths.py RUNS.repeats.tsv ../fewer_errors/development.txt TRUTH SEEN OUT.tsv LEAVE_ONE_OUT

then `compare` and `table.py` as in [certainty](../certainty/README.md).
