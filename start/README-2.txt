brca12-wgs 2.0: BRCA1 and BRCA2 from whole-genome sequencing, one program without external tools.
Research use only (RUO): every finding needs confirmation in an accredited laboratory.

Start
  macOS    double-click brca12-wgs-start.command
           (first time: System Settings > Privacy & Security > "Open Anyway")
  Linux    ./brca12-wgs-start.command in a terminal
  Windows  double-click brca12-wgs-start.bat

On the first start drag the GRCh38 reference FASTA (with its .fai index next to it) into the window;
it is remembered. Then drag a BAM, CRAM or the two FASTQ files (R1, R2) into the window. The results
go to Downloads/brca12-wgs-<sample>:
  <sample>.html          result page, German and English
  <sample>.tsv           result per gene; .variants.tsv, .exons.tsv, .sv.tsv, .json all values
  <sample>.report.json   report part for Genome
  <sample>.log.txt       run log (every step and every automatic decision)
  <sample>.bam           the aligned reads of BRCA1/BRCA2 (FASTQ input only)

By hand:
  brca12-wgs SAMPLE.bam OUT/SAMPLE --reference GRCh38.fa
  brca12-wgs R1.fastq.gz R2.fastq.gz OUT/SAMPLE --reference GRCh38.fa --threads 8

Manual: https://github.com/pjlabsdev/brca12-wgs/tree/main/docs/manual
DOI (all versions): https://doi.org/10.5281/zenodo.24173638

Deutsch: brca12-wgs 2.0 untersucht BRCA1 und BRCA2 aus Genomdaten, ein Programm ohne externe
Werkzeuge. Start wie oben; beim ersten Start die GRCh38-FASTA (mit .fai daneben) ins Fenster ziehen,
danach BAM, CRAM oder die beiden FASTQ-Dateien. Die Ergebnisse liegen in Downloads/brca12-wgs-<Probe>.
Nur für Forschung (RUO): Jeder Befund braucht eine Bestätigung in einem akkreditierten Labor.
