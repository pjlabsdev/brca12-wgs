brca12-wgs 2.0: BRCA1 and BRCA2 from whole-genome sequencing, one program without external tools.
Research use only (RUO): every finding needs confirmation in an accredited laboratory.

Start
  macOS    double-click brca12-wgs-start.command
           (first time: System Settings > Privacy & Security > "Open Anyway")
  Linux    ./brca12-wgs-start.command in a terminal
  Windows  double-click brca12-wgs-start.bat

Drag a BAM, CRAM or the two FASTQ files (R1, R2) into the window. No reference genome is needed: the
part of GRCh38 the analysis reads is built into the program. The results
go to Downloads/brca12-wgs-<sample>:
  <sample>.html          result page, German and English
  <sample>.tsv           result per gene; .variants.tsv, .exons.tsv, .sv.tsv, .json all values
  <sample>.report.json   report part for Genome
  <sample>.log.txt       run log (every step and every automatic decision)
  <sample>.bam           the aligned reads of BRCA1/BRCA2 (FASTQ input only)

By hand:
  brca12-wgs SAMPLE.bam OUT/SAMPLE
  brca12-wgs R1.fastq.gz R2.fastq.gz OUT/SAMPLE --threads 8
  brca12-wgs SAMPLE.cram OUT/SAMPLE

Manual: https://github.com/pjlabsdev/brca12-wgs/tree/main/docs/manual
DOI (all versions): https://doi.org/10.5281/zenodo.24173638

Deutsch: brca12-wgs 2.0 untersucht BRCA1 und BRCA2 aus Genomdaten, ein Programm ohne externe
Werkzeuge und ohne Referenzgenom: Der nötige Teil von GRCh38 ist im Programm eingebaut. Start wie
oben, dann BAM, CRAM oder die beiden FASTQ-Dateien ins Fenster ziehen. Nur bei CRAM fragt das
Programm keine Referenz mehr, auch nicht bei CRAM. Die Ergebnisse liegen in Downloads/brca12-wgs-<Probe>.
Nur für Forschung (RUO): Jeder Befund braucht eine Bestätigung in einem akkreditierten Labor.
