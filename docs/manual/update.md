# Update

    brca12-wgs update            newer release from GitHub into the folder of this program
    brca12-wgs update --check    only look (exit code 0 = up to date, 10 = newer release available)

The program updates itself; the start file is not needed for it. `brca12-wgs update` asks GitHub for the
newest release (`api.github.com/repos/pjlabsdev/brca12-wgs/releases/latest`, nothing about you or your
data is sent), downloads the package of this system (`brca12-wgs-2-macos.zip`, `brca12-wgs-2-linux-x86_64.tar.gz`, `brca12-wgs-2-windows-x86_64.zip`) and
replaces the program files in the folder of the program. Reference files, other files of
the folder and the results stay untouched. Each file is written beside its old copy and then put in
its place, so a running start file or program is not damaged; on Windows the old program is kept as
`brca12-wgs.exe.old` until the next start.

At the start of a run in a terminal the program also looks (3 s at most) and asks
`Update now? [y/N]` (default no). After the update the same command runs again with the new
version. Without a terminal (pipelines, other programs) nothing is asked and nothing goes to the
network. `BRCA12_NO_UPDATE=1` switches the check at the start off; `BRCA12_LANG=de|en` sets the language.

A program built from source (`target/release`) is not replaced: update it with `git pull` and
`cargo build --release`. Needs `curl` (macOS, Windows 10 and newer, most Linux systems) or `wget`.

Exit codes of `brca12-wgs update`: 0 done or up to date, 3 GitHub not reachable, 4 built from source,
5 download or install failed, 10 newer release available (`--check`).
