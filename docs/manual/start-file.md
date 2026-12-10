# Start file

`start/brca12-wgs-2-start.command`: double-click on macOS (or `bash start/brca12-wgs-2-start.command`).
It asks for the input (BAM, CRAM or the two FASTQ files, dragged into the window) and once for the
GRCh38 reference FASTA, which it remembers in `~/.brca12-wgs/reference` (or takes from
`BRCA12_WGS_REF`). Then it runs the [analysis](run.md) with a progress display, writes everything to
`~/Downloads/brca12-wgs-SAMPLE` and opens the result page.

On Windows `start/brca12-wgs-2-start.bat` (in the package `brca12-wgs-start.bat`) runs
`brca12-wgs-start.ps1` in PowerShell with the same questions, display and update check; it remembers
the reference in `%USERPROFILE%\.brca12-wgs\reference`. `start/README-2.txt` is the short guide in the
release packages.

| Variable | Effect |
|---|---|
| `BRCA12_LANG` | `de` or `en` for the start file and the result page |
| `BRCA12_WGS_REF` | the reference FASTA without asking |
| `BRCA12_WGS_LANG` | set by the start file for the result page |
| `BRCA12_NO_UPDATE` | `1`: no check for a newer release at the start (start file and program, see [update](update.md)) |
| `BRCA12_UPDATE_URL` | address of the release information (tests) |
| `BRCA12_STALL` | seconds the input or reference may be unreachable before the run is stopped (default 120) |
| `BRCA12_RESTARTS` | restarts after the disk is back (default 3) |
| `BRCA12_NO_OPEN` | `1`: do not open the result folder and page at the end (tests) |
