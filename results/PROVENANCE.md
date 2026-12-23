# Provenance of the records, added afterwards

Every other file in `results/` is the unedited output of the command that made it. This file is not program output. It
was written by hand on 2026-11-28, after the runs, from the shell history of the session that ran them, and gives what
a record leaves out about its own command and the conditions under which its timings were taken. The scripts that make
records now print their date, command and commit themselves (`quantum/provenance.py`).

All runs below used one host: 4 cores (Intel(R) Xeon(R) Processor @ 2.30GHz), 15 GB, Linux 6.18.44, Python 3.13.18 in a
virtualenv with pyscf 2.15.1 and numpy 2.5.5, and for MACE mace-torch 0.3.17, torch 2.15.0+cu132 (run on the CPU) and
ASE 3.30.0.

## `NiAl_pyscf_bridge_cost.txt`

Command: `sh quantum/run_nial_pyscf_bridge_cost.sh results/NiAl_pyscf_bridge_cost.txt 4`, at commit a369c10, from
16:15 UTC (the date in the record) to about 16:35. Each of the three `$` lines in the record leaves out one option that
its command had, `--worker-log FILE`. FILE is the temporary file named in that run's `worker log:` line, and the
`[worker]` lines under the run are `grep '^\[worker\] \(pyscf \|E = \)' FILE`. The script prints the option since
commit 3cd6387. Nothing else computed during the run; file edits and an agent's arithmetic ran alongside.

## `NiAl_mace_run.txt` and `NiAl_mace/`

Made at commit bac5a9e, from 10:31 to 10:55 UTC, by a shell command rather than a script: the three header lines were
echoed into the record, and the output of the search was appended to it. The record's `$` line leaves out two parts of
the command that ran, which was

```
time ./build/atomforge search Ni Al --out results/NiAl_mace --no-ss --no-mc --md-steps 300 --phonons \
    --worker-log /tmp/nial_mace_search.log \
    --potential "external:python3 quantum/worker.py mace --model /home/user/mace_models/mace-mpa-0-medium.model --threads 4"
```

and the `[worker]` lines at the end of the record are `grep '^\[worker\]' /tmp/nial_mace_search.log | sort -u`. Two
short PySCF tests ran alongside the search, from 10:31 to 10:35 and from 10:35 to 10:36 UTC, so its 24 minutes of wall
time are an upper bound for an otherwise idle machine.

## `pyscf_multigrid_check.txt`

Command: `python quantum/check_pyscf_multigrid.py --threads 4 > results/pyscf_multigrid_check.txt`, from 17:09 to 17:34
UTC, at commit 517d362 with `quantum/` unmodified (in a second worktree of the repository). The record gives the
versions but not the date, the command or the commit. Nothing else computed during the run; file edits and agents'
arithmetic ran alongside.

## `pyscf_odd_electron_check.txt`

The unedited output of `python quantum/check_pyscf_odd_electrons.py` (about 1.5 min with 2 threads), run on 2026-12-17 at
commit 8c1eaa9 on `main` with `quantum/` unmodified, with pyscf 2.15.1 and numpy 2.5.5 in a throwaway virtualenv
(Python 3.13.5). The script prints its own date, command, commit and host (`quantum/provenance.py`), so the record needs
no note here beyond this one. It replaces the record made at 517d362 on 2026-11-28, which gave the versions but not the
date, the command or the commit; the numbers are identical to that record's, digit for digit.

## `pyscf_probe_log.txt` (from before the Ni–Al work)

The k = 3 run in it is spin-restricted with 3 electrons on 27 k-points, an odd total. PySCF's smeared KRKS then fills
orbitals for 82 electrons (3.037 per cell), a charged cell, so its E = −2.011505 Ha is not the energy of fcc Al: the
unrestricted SCF gives −2.024568 Ha (`pyscf_odd_electron_check.txt`). Its timings stand. `quantum/worker.py` now
refuses such a run.

## `NiAl_pyscf_convergence.txt` and `NiAl_pyscf_convergence.json`

The `.txt` is the output of `python3 quantum/nial_pyscf_convergence.py --table`, which computes nothing: it prints the
tables from the cache, the `.json`. The cache holds each SCF with its worker settings ("name"), the lattice constant of
its cell ("a", when recorded), the energies E, F = E − σS and E0 = (E + F)/2 in Hartree per cell, the magnetic moment,
the SCF cycles and the wall time. It was filled by successive invocations of

```
python3 quantum/nial_pyscf_convergence.py [--cache results/NiAl_pyscf_convergence.json] --set NAME [--set NAME ...]
```

from 11:36 UTC on, at commits f81c45a to 463decd; the last SCF finished before the date in the first line of the `.txt`.
The set names changed between those versions; the SCF code path is `worker.PySCF.scf` throughout. Three runs were
stopped and resumed from the cache: one by the two-hour limit on the session's background jobs (14:05 UTC); the L1₂
Ni₃Al set by hand (17:55 UTC), to move it to a detached process; and the 8×8×8 energy-volume scan by hand 1.5 minutes
after it started (20:43 UTC), to run the ferromagnetic basis check of Ni₃Al first. A stopped SCF is lost; the finished
ones are kept. Recomputing everything from scratch is `python3 quantum/nial_pyscf_convergence.py --cache new.json`.

The wall times are those of single SCFs (energies only) on 4 threads. Two of them shared the machine with other work: an
8-second build of the CLI at the lowest priority (14:33 UTC), and, during the L1₂ Ni₃Al SCF at 10×10×10, C++ builds at
the lowest priority and about five minutes of the bridge's C++ tests, some at priority 10 (18:19 to 18:34 UTC), so that
SCF's wall time is somewhat high. File edits and agents reading files, searching the web and doing arithmetic ran
alongside many of them.

## `CuAg_run.txt`, `CuAu_run.txt` and `NiAl_run.txt`

Unedited search logs, introduced with `CuAg/`, `CuAu/` and `NiAl/` in commit e7d7ae4 (2026-11-24). None of the three
states a date, a command line, a commit or a host, and `tests/check_results_provenance.py` allow-lists them for the
in-file header check for that reason. `NiAl_run.txt` is the Zhou04 EAM search whose numbers `docs/EAM_LIMITATIONS.md`
quotes. The date and the host of the three runs are not known. The command and the build were reconstructed on
2026-12-23, by running the searches again until the committed bytes came out (DIR and LOG are outside the repository):

```
git worktree add --detach DIR e7d7ae4 && cd DIR
cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build
./build/atomforge search Ni Al > LOG 2>&1          # likewise Cu Au and Cu Ag
```

At e7d7ae4 `CMakeLists.txt` compiled the CLI with `-O3 -march=native` in every build; that flag is now the option
`-DATOMFORGE_NATIVE=ON`, off by default. Built with g++ 13.3.0, the three searches rewrote `results/NiAl/`,
`results/CuAu/` and `results/CuAg/` of that worktree, a `report.json` and 92 structure files each, and `git status`
listed no tracked file as changed. Each log equals the committed one except for the seconds in its last line. Commit
85a9615, compiled by `g++ -std=c++17 -O3 -march=native -Iinclude src/main.cpp`, gives the same `report.json` and
structure files for all three systems.

The flag changes the results in one way: with it g++ fuses a multiplication and the addition after it into one
instruction, which rounds once instead of twice. For Ni–Al at 85a9615, `g++ -O3 -mfma` alone gives the committed
files, and `g++ -O3 -march=native -ffp-contract=off` gives those of a build without `-march=native`. clang++ 18.1.3
with `-O3 -march=native` gives a third set of Monte Carlo entries.

Today's `main` (dda3eb8) built with `-DATOMFORGE_NATIVE=ON` still gives the three records. For Cu–Au and Cu–Ag every
file is the same byte for byte. For Ni–Al every number and every structure file is the same, and `report.json` and the
log have in addition the `eam_known_failure` field, the warning and the verdict suffix that were added since. (The
logs differ in their last line, which names the output directory and the time.)

The default build of `main`, without `-march=native`, gives the same elemental, prototype and solid-solution energies
and volumes to the six digits of `report.json`. The Monte Carlo entries differ, because the annealing takes other
paths, and with them the hull, the energies above it and the choice of candidates to screen; some of the screen's
numbers differ as well. g++ 13.3.0 and clang++ 18.1.3 give the same Ni–Al files in that build. Against the records:

- Ni–Al: 15 of the 21 Monte Carlo formation energies differ, by up to 2.2 meV/atom. MC-bcc NiAl₃, the deepest hull
  point, is at −0.0111574 instead of −0.0104136 eV/atom, and B2 NiAl is 0.0750775 instead of 0.0745817 eV/atom above
  the hull. The same seven candidates are screened, with the same verdicts.
- Cu–Au: 11 of 21 differ, by up to 4.5 meV/atom. The hull keeps its six compositions. Its vertex at x = 0.5 is L1₀
  CuAu itself (−0.133099 eV/atom) instead of the Monte Carlo cell at −0.133100, and the one at x = 1/3 is at −0.107785
  instead of −0.108591. L1₀ CuAu is screened in place of that Monte Carlo cell and MC-bcc CuAu₇ in place of MC-fcc
  CuAu₇, each with the verdict of the cell it replaces.
- Cu–Ag: 13 of 21 differ, by up to 3.2 meV/atom. Every formation energy stays positive, the hull is the two elements,
  and the same two candidates are screened, with the same verdict.

These runs used another host than the one named at the top of this file: 4 cores (Intel(R) Xeon(R) Processor @ 2.10GHz,
for which `-march=native` is `sapphirerapids`: AVX2, FMA, AVX-512), 15 GB, Linux 6.18.44. Up to four searches ran at a
time, so their wall times are not comparable with the records'.

## `NiAl_mace_mp0_relax.txt` and `NiAl_mace_mpa0_relax.txt`

Each file's own header states the date, the commit and the host, and the `$` lines are the commands. Introduced in
commit 6a58656. The commands are not copied here, so this note cannot drift from the unedited record.

## `pyscf_bridge_fd_log.txt`

The first line is the command (`python3 quantum/check_pyscf_fd.py`, PySCF 2.15.1, 2 cores). The file does not state a
date or a commit. Introduced in commit 3568660. Allow-listed for the header check because those two fields are absent.
