# Changelog

## [Unreleased]

### Changed
- CI: `.github/workflows/qpuforge-crosscheck.yml` push and pull-request runs always use the pinned qpuforge commit;
  only a `workflow_dispatch` `qpuforge_ref` input overrides it, and the `QPUFORGE_REF` repository variable is no longer
  read. Both checkouts set `persist-credentials: false`, `push` runs only on `main`, and a concurrency group cancels
  superseded runs except on `main` (#62).

### Fixed
- Tests: the CLI helper in `tests/test_eam_limits.cpp` now kills the CLI at its deadline (60 s until the known-failure
  line, else 180 s). The child runs in its own process group; at the deadline the group is SIGKILLed and the child is
  reaped, so a hung CLI cannot outlive the test, and the check fails with a timeout message. A child that closes stdout
  and keeps running no longer blocks the helper. The new `cli_deadline` test (about 4 s) uses a deliberately hung child
  with a grandchild and a 1 s deadline, and checks that both are gone and nothing is left unreaped (#61).
- Tests: hardening of that helper after review of #65. `argv` is built before `fork()`, so the child calls only
  async-signal-safe functions before `exec`; `setpgid` failures are checked (the child exits rather than run outside
  its group, and the parent kills and reaps the child on an unexpected error); the leader itself is SIGKILLed before
  the blocking reap. The process-group sweep now runs on every path before the leader is reaped (`waitid` with
  `WNOWAIT`), so the group ID cannot have been reused, and the old post-reap `killpg` is gone. `cli_deadline` gains a
  case for a child that exits normally and leaves a grandchild behind. Descendants that call `setsid()` leave the
  group and are out of the helper's reach; this is now documented (#65).
- Ni–Al with the built-in Zhou04 EAM: `search` and `relax` warn and name `docs/EAM_LIMITATIONS.md`,
  `report.json` gains `"eam_known_failure": true`, and screen verdicts are suffixed
  `(EAM known failure; not evidence)`. Formation energies are unchanged (#28).

### Added
- CI: the report-only `coverage (gcc)` job in `.github/workflows/ci.yml` is a separate gcc Debug
  build with `--coverage` at `-O0` (no sanitizers), runs `ctest -LE smoke -j2` including tests
  labelled `slow`, captures lcov (excluding `/usr`, `tests` and third-party paths), writes
  `lcov --summary` to the job step summary, and uploads `coverage.info` plus the genhtml report
  as an artifact. The job has `continue-on-error: true` and no coverage threshold, so it never
  gates a merge. Per-test CTest `TIMEOUT` values (sized for the project's usual `-O3` binaries)
  are raised to the job's 1200 s ctest cap. Workflow permissions stay `contents: read`; artifact
  upload uses the Actions runtime token. Existing jobs are unchanged.
- Ni–Al through the bridge. Recorded MACE runs (`results/NiAl_mace_mpa0_relax.txt`, `results/NiAl_mace_mp0_relax.txt`,
  `results/NiAl_mace_run.txt`, `results/NiAl_mace/`; `quantum/run_nial_mace.sh`): fcc Ni, fcc Al, B2 NiAl and L1₂ Ni₃Al
  relaxed with elastic constants and phonons for two models, and a reduced `search Ni Al` with its hull. Periodic DFT
  with PySCF (`quantum/nial_pyscf_convergence.py`, `results/NiAl_pyscf_convergence.txt` and `.json`): convergence
  studies of the formation energies of B2 NiAl (cutoff, smearing, k-points, basis: −0.638 ± 0.008 eV/atom) and of
  ferromagnetic L1₂ Ni₃Al (k-points, smearing, basis: −0.417 ± 0.004 eV/atom), whose best estimates and error bars
  the script prints, and energy–volume scans at 6×6×6 and 8×8×8 for the relaxed lattice constants of Ni, Al and NiAl. The cost of one full bridge evaluation (`quantum/run_nial_pyscf_bridge_cost.sh`,
  `results/NiAl_pyscf_bridge_cost.txt`), and recorded checks of `--multigrid` and of odd electron counts
  (`quantum/check_pyscf_multigrid.py`, `quantum/check_pyscf_odd_electrons.py`). Every record is the unedited output of
  its command; the recording scripts print their date, command and commit (`quantum/provenance.py`), and
  `results/PROVENANCE.md`, written by hand afterwards, gives what earlier records leave out about their commands and the
  conditions of their timings.
- `quantum/worker.py pyscf`: `--spin-polarised` with `--init-polarisation` (KUKS, reply field `moment`), `--multigrid`,
  `--ke-cutoff`, `--max-cycle`. `quantum/worker.py mace`: `--model` accepts a file, `--threads`; versions and the model's
  SHA-256 go to the log. The protocol is unchanged.
- CTest groups `external_pyscf` and `external_mace`, and CI jobs `pyscf backend (gcc)` and `mace backend (gcc)`.
- CI: `.github/workflows/qpuforge-crosscheck.yml` and `tools/qpuforge_crosscheck.sh` (qpuforge decision D3,
  2026-11-28). The job builds qpuforge's sidecar reader at a pinned ref (`qpuforge_ref` input, `QPUFORGE_REF` variable,
  default `main`), runs `search Cu Au --quick --materials` and requires qpuforge to read the sidecar: exit 0, all three
  quantities skipped as placeholders, nothing applied, and the SHA-256 in a `materials apply --out` copy when that
  qpuforge has the command. A failed cross-check fails this workflow (`continue-on-error` removed, #43); `ci.yml` is unchanged.
- README: the contract link points at qpuforge `main` instead of commit `f64238f`; the cross-check is documented.
- `ExternalPotential` (`include/atomforge/external.hpp`): a `Potential` backed by a persistent worker process, speaking
  line-delimited JSON (protocol 1, [docs/EXTERNAL_PROTOCOL.md](docs/EXTERNAL_PROTOCOL.md)). Energy (eV), forces (eV/Å) and
  the virial or stress in the ZhouEAM sign convention. Crashes, timeouts, malformed replies, wrong shapes and non-finite
  numbers raise `ExternalPotentialError` with the tail of the worker's stderr log.
- `quantum/worker.py`: reference worker with `lj` (pure Python), `pyscf` (periodic Kohn–Sham DFT) and `mace` backends;
  `--check BACKEND` exits 77 when a backend's packages are missing.
- `LennardJones` (`include/atomforge/lj.hpp`): native truncated-and-shifted Lennard-Jones, used to cross-check the bridge.
- `atomforge relax`: `--potential eam|lj[:eps,sigma,rc]|external:CMD`, `--volume`, `--cell`, `--fmax`,
  `--elastic`/`--no-elastic`, `--worker-timeout`, `--worker-log`. The default EAM output is unchanged.
- `atomforge search --potential eam|lj[:...]|external:CMD` and `binary_search(A, B, pot, opt)`: the whole search through
  any `Potential`. Also `--volume VA,VB`, `--prototypes`, `--no-ss`, `--no-mc`, and `SearchOptions::volume_per_atom`,
  `prototypes`, `ss_parents`, `ss_fractions`, `phonons`. `ExternalPotential` refuses concurrent `evaluate()` calls.
- Finite-displacement phonons (`include/atomforge/phonons.hpp`): force constants, acoustic sum rule, dynamical matrix,
  dynamical stability on the commensurate q grid, reported as `not assessed` when the supercell is too small (Γ only),
  and the sum-rule violation before correction. `relax --phonons`, `search --phonons` (verdicts `STABLE (... +
  dynamically stable)`, `UNSTABLE (imaginary phonons)`, `phonons not assessed`), and an additive `screen.phonons` block
  in `report.json` (`assessed`, `asr_violation_eV_A2`, `min_width_A`).
- CTest groups `external_search`, `phonons`, `phonons_lj`, `phonons_basis`, `phonons_asr` and `phonons_search`.
- CTest groups `lj`, `external`, `external_relax`, `external_errors` and `external_cli` (`tests/test_external.cpp`).

### Fixed
- `ExternalPotential` waits up to 2 s, not 0.2 s, for the worker's exit once the socket is closed (end of file on
  reading, a broken pipe on writing), so the error message carries the exit status or the signal. On one CI run, on a
  GitHub runner that dumps the cores of crashed processes, `external_errors` failed with "worker closed its output
  (exited?)" and no signal. The supervisor re-raises the worker's signal, and a core dump to a pipe (apport,
  systemd-coredump) is not stopped by its `ulimit -c 0` and can hold its exit longer than 0.2 s. Two new checks close
  the socket 0.5 s before the exit, before the handshake and after it, and fail with the old wait.
- `quantum/worker.py pyscf` refuses a spin-restricted run whose electron count over the k-mesh is odd. PySCF's smeared
  KRKS computed a charged cell there without an error (fcc Al on 3×3×3 k-points: 3.037 electrons per cell and an energy
  0.36 eV per cell too high; `quantum/check_pyscf_odd_electrons.py`, `results/pyscf_odd_electron_check.txt`). The k = 3
  line of `results/pyscf_probe_log.txt` is such a run; `results/PROVENANCE.md` says so, and the record is unchanged.
