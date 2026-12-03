# Changelog

## [Unreleased]

### Added
- EAM known-failure flag (#28; `include/atomforge/eam_limits.hpp`). A Ni–Al run with the built-in Zhou04 EAM, the
  documented failure in `docs/EAM_LIMITATIONS.md`, still runs but is flagged: `binary_search` sets
  `SearchResult::known_failure` and appends `(EAM known failure; not evidence)` to every stability verdict;
  `report.json` gains a top-level `known_failure` object after `potential` (`id` `zhou04-eam:Ni-Al`, `system`,
  `summary`, `doc`, `use_instead`, `verdict_suffix`), and the materials sidecar the same object inside
  `atomforge_computed`; `atomforge search` and `relax` print a warning on stderr naming the page and the
  `--potential external:` route, and `search` repeats it in one line after the results. Reports, sidecars and output of
  every other run are unchanged, and so are exit codes. New CTest group `eam_known_failure` [cli, eam].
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
  qpuforge has the command. Non-blocking (`continue-on-error`); `ci.yml` is unchanged.
- README: the contract link points at qpuforge `main` instead of commit `f64238f`; the cross-check is documented.
- `ExternalPotential` (`include/atomforge/external.hpp`): a `Potential` backed by a persistent worker process, speaking
  line-delimited JSON (protocol 1, [docs/EXTERNAL_PROTOCOL.md](docs/EXTERNAL_PROTOCOL.md)). Energy (eV), forces (eV/Å) and
  the virial or stress in the ZhouEAM sign convention. Crashes, timeouts, malformed replies, wrong shapes and non-finite
  numbers raise `ExternalPotentialError` with the tail of the worker's stderr log.
- `quantum/worker.py`: reference worker with `lj` (pure Python), `pyscf` (periodic Kohn–Sham DFT) and `mace` backends;
  `--check BACKEND` exits 77 when a backend's packages are missing.
- `LennardJones` (`include/atomforge/lj.hpp`): native truncated-and-shifted Lennard-Jones, used to cross-check the bridge.
- `atomforge relax`: `--potential eam|lj[:eps,sigma,rc]|external:CMD`, `--volume`, `--cell`, `--fmax`,
  `--elastic`/`--no-elastic`, `--phonons`, `--phonon-supercell N`, `--worker-timeout S`, `--worker-hello-timeout S`
  (`inf`: no deadline), `--worker-log PATH`. Exit status 1 for usage and argument errors (an unknown option or
  prototype, a bad value, a bad `--potential`), 2 for failures while running (an unsupported element, a worker
  failure). The default EAM output is unchanged.
- `atomforge search --potential eam|lj[:...]|external:CMD` and `binary_search(A, B, pot, opt)`: the whole search through
  any `Potential`. Also `--volume VA,VB`, `--prototypes`, `--no-ss`, `--no-mc`, `--phonons`, `--phonon-supercell N`,
  `--worker-timeout S`, `--worker-log PATH`, and `SearchOptions::volume_per_atom`, `prototypes`, `ss_parents`,
  `ss_fractions`, `phonons`. `ExternalPotential` refuses concurrent `evaluate()` calls.
- Finite-displacement phonons (`include/atomforge/phonons.hpp`): force constants, acoustic sum rule, dynamical matrix,
  dynamical stability on the commensurate q grid, reported as `not assessed` when the supercell is too small (Γ only),
  and the sum-rule violation before correction. `relax --phonons`, `search --phonons` (verdicts `STABLE (... +
  dynamically stable)`, `UNSTABLE (imaginary phonons)`, `phonons not assessed`), and an additive `screen.phonons` block
  in `report.json` (`assessed`, `asr_violation_eV_A2`, `min_width_A`).
- CTest groups `external_search`, `phonons`, `phonons_lj`, `phonons_basis`, `phonons_asr` and `phonons_search`.
- CTest groups `lj`, `external`, `external_relax`, `external_errors`, `external_cli`, `external_json`,
  `external_locale` and `external_cli_args` (`tests/test_external.cpp`).

### Changed
- `external_mace` (#41) checks the formation energies of B2 NiAl and, new, L1₂ Ni₃Al to within 0.01 eV/atom of the
  recorded −0.6593 and −0.4262 (`results/NiAl_mace_mpa0_relax.txt`), instead of only placing B2 between −0.85 and −0.5.
  On the one host measured, 1, 2 and 4 threads and three runs of the test agree with the record to 4e-5 eV/atom; the
  `mace backend (gcc)` job now prints its values, to record the variation between hosts.

### Fixed
- Without a Python 3 interpreter, `ctest` reported the three `nial_results_*` entries as failed ("Could not find
  executable python3", Not Run). They are now registered only when CMake finds one; they still run `python3` from PATH.
- Stale documentation: the README's test count and timings, its list of test sources and table of CTest entries
  (`materials_*`, `nial_results_*`), which `external*` groups need `python3`, the worker timeouts behind "it never
  hangs", and the phonon supercell for a worker without a cutoff; `docs/EXTERNAL_PROTOCOL.md` on what `cutoff` and
  `masses` are used for; CONTRIBUTING's "no CTest suite on `main`"; and the CHANGELOG's lists of `relax` and `search`
  options, exit codes and `external_*` groups.
- The materials sidecar of a search through another potential no longer calls its numbers classical EAM.
  `atomforge_computed.fidelity` is `classical-lj` for `--potential lj`, `external` for `--potential external:...` (whose
  fidelity is that of the worker's backend) and `unknown` for any other `Potential`, and the caveat and the placeholders'
  `reason` say the same. An EAM sidecar is unchanged byte for byte. New CTest group `materials_method`.
- `report.json` escapes every string: the element and potential names, `source` and `parent` were written raw, and
  `json_escape` passed control characters through. A worker names itself in its handshake, so a quote or a newline in
  that name made the report invalid JSON. Control characters now become `\n`, `\t` or `\u00XX`; reports whose strings
  need no escaping are unchanged.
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
