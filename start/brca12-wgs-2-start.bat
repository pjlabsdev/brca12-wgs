@echo off
rem brca12-wgs 2.0 Start for Windows: double-click. Runs brca12-wgs-start.ps1 next to this file (brca12-wgs-2-start.ps1 in a source checkout).
set "PS1=%~dp0brca12-wgs-start.ps1"
if not exist "%PS1%" set "PS1=%~dp0brca12-wgs-2-start.ps1"
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%PS1%" %*
