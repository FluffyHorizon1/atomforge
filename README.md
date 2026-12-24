# atomforge — atomistic structure search for alloys (materials layer)

Header-only C++17. Mix elements, generate candidate crystal structures, relax them, and decide which are
stable: thermodynamically (convex hull), mechanically (Born criteria) and thermally (MD heat and quench).

```
elements ──► prototypes (L1₂, L1₀, L1₁, B2, D0₃, C15, B1) ──┐
         ──► random solid solutions (fcc/bcc/hcp)          ├─► FIRE relax (atoms + cell) ──► formation energy ──► convex hull
         ──► Monte Carlo chemical-ordering search          ┘                                                           │
                                                          stability screen: elastic tensor (Born) + MD heat/quench ◄──┘
```

## Build & run

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
./build/atomforge validate          # 17 elements vs experiment; exits non-zero on any failure
./build/atomforge relax L1_2 Cu Au  # one structure + elastic constants
./build/atomforge search Cu Au --out out/CuAu   # full binary search -> out/CuAu/ (report.json, POSCAR, extxyz)
```

`search` writes into the directory given with `--out` (`out/` is in `.gitignore`). Without `--out` it writes to
`results/<A><B>/` under the current directory: run from the repository root, `search Cu Au` overwrites `results/CuAu/`,
a committed record, and a default build gives other Monte Carlo entries than that record (`results/PROVENANCE.md`).

Options: `-DATOMFORGE_NATIVE=ON` adds `-march=native` (off by default, so binaries are portable);
`-DATOMFORGE_BUILD_TESTS=OFF` skips the `tests/` suite (the CLI `validate` CTest entry is always registered). Tests run with `ctest --test-dir build --output-on-failure`
(93 s for all 47 entries run one at a time on a 4-core cloud machine whose `python3` has neither PySCF nor MACE, so that
`external_pyscf`, `external_mace`, `nial_results_table` and `nial_results_scf` are skipped; 43 s for the 40 entries left
by `ctest -LE slow`, the last two of those four still skipped; see [Testing](#testing)).

Every candidate is written as **POSCAR** (VASP / Quantum ESPRESSO via ASE) and **extended XYZ** (OVITO, ASE).
Hull structures can go straight to DFT for verification.

## Materials sidecar (`forge.materials.v0`)

```bash
./build/atomforge search Cu Au --out out/CuAu --materials   # also writes out/CuAu/materials-contract-CuAu.json
```

Writes the interchange sidecar defined in qpuforge
[`docs/DATA_CONTRACT.md`](https://github.com/FluffyHorizon1/qpuforge/blob/main/docs/DATA_CONTRACT.md) (on qpuforge
`main`; first proposed on branch `docs/materials-data-contract`, commit `f64238f`); the writer is
`include/atomforge/materials.hpp`.

- **Real (computed by the search's potential, the EAM unless `--potential` chose another):** `produced_by`, `system`,
  `structures_ref`, and an additive optional block `atomforge_computed` with elemental references and hull phases
  (energies, formation energies, cell edges and angles, Born elastic constants). `atomforge_computed.fidelity` says what
  made them: `classical-eam` for the EAM (not DFT), `classical-lj` for `--potential lj`, or `external` for a worker, whose
  fidelity is that of its backend and settings.
- **Placeholders (not computed, `value: null`, `status: "placeholder"`):** `Q_dielectric`, `loss_tangent`,
  `junction_gap_ueV`. They are listed in the top-level `placeholders` array. Do not copy them into a chip JSON.

The contract is still a proposal, so the format may change.

**Cross-repo check (qpuforge reader).** `.github/workflows/qpuforge-crosscheck.yml` builds qpuforge's sidecar reader at a
pinned ref and runs `tools/qpuforge_crosscheck.sh`: `atomforge search Cu Au --quick --materials` writes the sidecar,
`qpuforge analyze designs/alpha1-v11/alpha1_v11.json --materials <it>` must exit 0 and skip all three quantities as
placeholders, and, when that qpuforge has `materials apply`, the saved chip copy must record the sidecar's SHA-256. It is
the one check that fails when either repository changes the format alone (decision D3, qpuforge
`docs/design/q16-materials-ingestion.md`). A failed cross-check fails the workflow; `ci.yml` stays the merge gate.
Push (on `main` only) and pull-request runs build qpuforge at the pinned commit in the workflow; only the `qpuforge_ref`
input of a manual run (Actions → "qpuforge reader cross-check" → Run workflow) overrides it, and the repository variable
`QPUFORGE_REF` is not read. A private qpuforge needs a read-only token in the secret `QPUFORGE_READ_TOKEN`. Locally:

```bash
bash tools/qpuforge_crosscheck.sh build/atomforge ../qpuforge/build/qpuforge ../qpuforge
```

## Energy model

The Zhou–Johnson–Wadley analytic EAM (Phys. Rev. B 69, 144113, 2004) covers 17 metals: Cu Ag Au Ni Pd Pt Al Pb Fe
Mo Ta W Cr Mg Co Ti Zr. Alloy cross terms come from the paper's mixing rule. Parameter values are recorded in
`tools/zhou04_paper_params.csv` (Cr from Lin et al., Phys. Rev. B 77, 214108, 2008) and generated into
`include/atomforge/zhou04_params.hpp` by `tools/gen_params.py`. That table is not a copy of the LAMMPS
`tools/eam_database/EAM_code` listing, which LAMMPS distributes under GPL-2.0 and which this repository does not
contain. `python3 tools/gen_params.py --fetch-lammps` downloads that listing to a temporary directory and compares
the numbers; it does not add the file to the tree. Forces and virial are analytic and are checked
against central finite differences of the energy and of the strain in `ctest` (worst errors about 8e-9 eV/Å and 4e-8 eV
on rattled Cu/Au cells, including a triclinic one). The `Potential` interface is abstract, so an ML potential or a
DFT backend can replace the EAM without touching the search, relaxation, hull or stability code.

## Validation

`atomforge validate` relaxes every elemental prototype for each of the 17 elements and compares with experiment. It
exits non-zero if any predicted ground state is wrong or any lattice constant is more than 1% from experiment.

* All 17 elements: lattice constants within 0.75% of experiment (largest deviation: Zr, −0.74%), and the correct ground
  state (fcc/bcc/hcp) for all 17. This is checked by the CTest `validate` test (the CLI itself). Cohesive energies are printed for
  comparison but are not pass/fail criteria.
* **Cu–Au:** the search independently rediscovers the experimentally known ordered phases Cu₃Au (L1₂, a = 3.750 Å,
  matching experiment), CuAu (L1₀) and CuAu₃ (L1₂). All are on the hull and pass the mechanical and thermal checks.
  It also predicts three extra phases, which are on the hull and pass the same checks: Cu₇Au and Cu₂Au, which are
  hcp-based and likely artefacts of the potential, and CuAu₂, which is fcc-based. (The test suite checks part of this:
  the Cu₃Au lattice constant (`relax`); on reduced searches, that L1₂ Cu₃Au is bound and the hull is consistent (`hull`)
  and that an L1₂ candidate reaches `STABLE (on hull, mechanically + thermally + dynamically stable)`
  (`phonons_search`); and that `relax L1_2 Cu Au` is Born-stable (`cli`). The full Cu–Au result above is a recorded run
  in `results/`, not a test.)
* **Cu–Ag:** all formation energies positive, so immiscible, as observed (recorded run in `results/`, not a test).
* **Ni–Al: fails with the EAM.** The generic mixing rule gives formation energies near zero or positive (B2 NiAl:
  +0.07 eV/atom), where calorimetry gives −0.685 eV/atom (−0.60 to −0.70 across methods): an error of about
  0.75 eV/atom. Strongly bonding intermetallics need quantum-level energies. Through the external-potential bridge the
  sign and the size come out right. Periodic DFT (PySCF, PBE with GTH pseudopotentials) gives B2 NiAl
  −0.635 ± 0.006 eV/atom and L1₂ Ni₃Al −0.417 ± 0.005 eV/atom (calorimetry −0.685 and −0.428); the ± is an estimate over
  the k-point, smearing, basis and cutoff steps that were varied, not a bound on every setting. A MACE foundation model
  (a machine-learned potential fitted to PBE data, not DFT itself) gives B2 NiAl −0.66 eV/atom and L1₂ Ni₃Al
  −0.43 eV/atom, both on the hull and stable in every screen. See [Ni–Al through the bridge](#nial-through-the-bridge)
  for the runs and their limits.
  The failure is pinned, not hidden: `eam_nial` asserts the current known-bad numbers (and fails if they change), and
  [docs/EAM_LIMITATIONS.md](docs/EAM_LIMITATIONS.md) lists it with the other EAM limitations and the QPU-stack materials the
  EAM cannot treat at all (no O, N, Si or Nb parameters). `search` and `relax` on Ni–Al with this EAM warn and name that
  page; `report.json` sets `eam_known_failure`, and a screen verdict ends with `(EAM known failure; not evidence)`.

## Testing

`ctest` runs five C++ test programs, `tests/test_atomforge.cpp`, `tests/test_external.cpp`, `tests/test_phonons.cpp`,
`tests/test_materials_contract.cpp` and `tests/test_eam_limits.cpp` (custom `CHECK` macros, one CTest entry per group),
five Python checks, `tests/check_nial_results.py` (the three `nial_results_*` entries),
`tests/check_multigrid_kblock.py` (`multigrid_kblock_options`), `tests/check_results_provenance.py`
(`results_provenance`), `tests/check_ctest_skips.py` (`ctest_skip_policy`) and `tools/gen_params.py --check`
(`zhou04_params_table`), and the CLI's own `validate` entry. Labels are shown in brackets:

| group | what it checks |
|-------|----------------|
| `forces` [unit, derivatives] | analytic forces vs central finite differences on rattled fcc, L1₂ and triclinic L1₁ cells; net force = 0 |
| `virial` [unit, derivatives] | analytic virial vs finite strain (all six components, triclinic cell too); symmetry and sign convention |
| `invariance` [unit, symmetry] | energy/forces/virial under translation, rotation, lattice-vector shifts + wrap, and supercell size |
| `relax` [physics] | FIRE convergence on fcc Cu and rattled Cu₃Au, independent residual-force check, relaxation at 5 GPa |
| `born` [physics] | fcc Cu elastic constants and Born stability (bulk modulus cross-checked against E(V)); bcc Cu must be unstable |
| `hull` [physics, slow] | convex hull on synthetic points with a known answer, plus a reduced Cu–Au search |
| `validate` | `atomforge validate` (the CLI); exits 0 and prints `ground state correct for 17/17 elements`. Always registered, even with `-DATOMFORGE_BUILD_TESTS=OFF`. |
| `validate_unit` [unit] | pass and fail paths of the element validation logic (wrong ground state, wrong lattice constant) |
| `unwrapped` [physics, symmetry] | energy and forces unchanged when atoms are displaced by whole lattice vectors (2-7 cells, cubic and triclinic), no wrapping |
| `lj` [unit, derivatives] | native Lennard-Jones forces and virial vs finite differences; dimer minimum at 2^(1/6) σ; a well depth, σ, cutoff or mass that is negative, zero or not finite is refused, each on its own |
| `external` [unit, external] | `ExternalPotential` with the `lj` worker vs the native LJ: energy, forces, virial to 1e-9 (rattled, triclinic, unwrapped, two species) |
| `external_relax` [physics, external] | FIRE with full cell through the bridge: same steps, energy and volume as the native run; residual force and stress |
| `external_errors` [unit, external] | missing worker, early exit, handshake timeout, wrong protocol, crash, hang, NaN, wrong shape, bad JSON, wrong id, worker-side error, stderr log, a worker killed by a signal, an exit status that comes 0.5 s after the socket closes (on reading and on writing) |
| `external_cli` [cli, external] | `atomforge relax --potential external:...` end to end against `--potential lj`, a reduced `search` through the worker (report names the backend, has `screen.phonons`), and the error exits |
| `external_json` [unit, external] | the protocol's JSON reader and number formatting; `\u` escapes read as UTF-8 (each of the 65,536 four-digit escapes, surrogate pairs as one character, half a pair as U+FFFD, malformed escapes refused); a worker that names itself with a quote, a backslash, a tab, a control character and two characters outside ASCII still gives a valid `report.json`, with the name spelt with its escapes (no python3 needed) |
| `external_locale` [unit, external] | JSON numbers and a whole handshake under a de_DE decimal-comma locale, generated with `localedef` into a temporary `LOCPATH`; skipped if that is not possible |
| `external_cli_args` [cli, external] | `relax` argument and failure exit codes: 1 for usage and argument errors (including a bad `--potential`), 2 for failures while running (no python3 needed) |
| `external_search` [physics, external, slow] | `binary_search` through the `lj` worker reproduces the native LJ search exactly; `report.json` names the backend and carries `screen.phonons`; full reduced pipeline (MC included) on the native LJ |
| `external_pyscf` [physics, external, pyscf, slow] | periodic DFT through the bridge (PBE, gth-szv). On the 1-atom cell of fcc Al at 2×2×2 k-points: the regression energy, the isotropic virial against a finite strain of ±0.2% (agreement within 1%), a hydrostatic FIRE relaxation driven by the DFT stress, the spin-polarised path against the restricted one, and the refusal of an odd electron count, answered twice. On a 2-atom Al cell at the Γ point: one force and the shear virial W_xy against finite differences, and `--multigrid` against the standard integrator. About 6 minutes on 2 threads |
| `external_mace` [physics, external, mace, slow] | a MACE model through the bridge: forces and virial against finite differences on rattled, sheared B2 NiAl; lattice constants of Ni, Al and NiAl; B2 NiAl formation energy within 0.001 eV/atom of the measured −0.6593 (`results/NiAl_mace_run.txt`, `results/NiAl_mace_mpa0_relax.txt`, and the same test on torch 2.15.0+cpu; calorimetry −0.685, Rzyman et al.) |
| `phonons` [physics, phonons] | fcc Cu (EAM) stable, acoustic modes 0 at Γ, X-point frequencies vs experiment, supercell convergence; bcc Cu imaginary at N |
| `phonons_basis` [unit, phonons] | 4-atom cubic fcc vs 1-atom primitive at q + G; L1₂ Cu₃Au (unequal masses) vs its doubled cell with a reordered basis |
| `phonons_asr` [unit, phonons] | the sum-rule violation before correction: 1e-13 for the EAM, the finite-difference value for a synthetic egg box |
| `phonons_search` [physics, phonons, slow] | every screen verdict with phonons on synthetic candidates; a reduced Cu–Au search reaches `STABLE (... + dynamically stable)` |
| `phonons_lj` [unit, phonons] | Lennard-Jones fcc phonons vs the analytic dispersion (commensurate and interpolated q); force constants through the bridge equal the native ones |
| `nonfinite` [physics] | no part of the stability screen gives a result on numbers that are not finite. With an energy model that returns NaN or infinity from some evaluation on, a relaxation is not converged and has no energy, the elastic constants and the phonons are not assessed, and the heat-and-quench check does not retain the structure. Neither does it at a temperature no run survives (`inf`, NaN, 1e300, −5). In molecular dynamics each single wrong evaluation is noticed. The Monte Carlo annealing goes on past an energy that is not finite, and phonons with a mass that is not finite and positive are not assessed. The neighbour list refuses a cell, a position or a cutoff that is not finite, and then still serves the structure it was built for. The hull leaves such a point out, whatever the order of the input. A search at 1e300 K gives both L1₂ phases the verdict `NOT ASSESSED` and writes `null`, a candidate without a finite energy is not screened, and an element that has a structure without one stops the search. Controls: fcc Cu is retained at 600 K and not at 1e5 K; relaxations that only do not converge (forces with a small error) still give energies, elastic constants, a heat-and-quench result and references; and the 128 combinations of finite inputs give the verdicts they gave before |
| `md_invariance` [physics, symmetry] | `run_md` averages and final positions unchanged when the start structure's atoms are shifted by lattice vectors (including shifts that make `run_md` wrap) |
| `eam_nial` [physics, eam] | the Ni–Al known failure, pinned: B2 NiAl Ef = +0.0676 eV/atom (calorimetry −0.685), B2 above L1₁/L1₀, no prototype bound by more than 50 meV, and the formation energies of the ten ordered prototypes of `results/NiAl/report.json` equal to a fresh computation within 1e-6 eV/atom. The record's solid-solution and Monte Carlo entries are not compared: the test does not compute them, and the Monte Carlo ones depend on the build (the record is from a `-march=native` build; without that flag MC-bcc NiAl₃ comes out at −11.2 instead of −10.4 meV/atom, see `results/PROVENANCE.md`). Fails, saying what to update, if the failure changes in either direction |
| `eam_warn` [physics, eam, cli] | Ni–Al on the Zhou04 EAM warns (`docs/EAM_LIMITATIONS.md`), sets `eam_known_failure` in `report.json`, and suffixes screen verdicts. In the CLI, `search Ni Al --quick` is stopped once it has warned; a search of L1₂ and B2 alone, without solid solutions or Monte Carlo, runs to its end and its `report.json` is checked; `relax B2 Ni Al` has to warn. Cu–Au and elemental Ni do not warn |
| `cli_deadline` [unit, cli] | the helper that runs the CLI for `eam_warn` kills a hung child at its deadline. A child that ignores SIGTERM and has a grandchild is SIGKILLed with its whole process group at a 1 s deadline and reaped, also when it closed stdout first; a normal exit keeps its status and output; a grandchild left behind by a child that exits is killed too; a child that is stopped early on a marker and ignores SIGTERM is SIGKILLed after the grace period. The test re-executes itself as the child, so it needs neither a shell nor the CLI |
| `eam_scope` [unit, eam] | the Zhou04 table has 17 elements, Al, Ta and Ti among them; O, N, Si and Nb have no parameters and `ZhouEAM` / `binary_search` refuse them, so AlOx, Ta/Nb oxides, TiN and Si cannot be set up |
| `nial_results_table` [pyscf] | `tests/check_nial_results.py table`: `quantum/nial_pyscf_convergence.py --table`, which reprints the Ni–Al convergence tables from the stored SCFs and computes nothing, must reproduce `results/NiAl_pyscf_convergence.txt` exactly, apart from the date and host lines and the pyscf, numpy and Python versions. Skipped without the `pyscf` module |
| `nial_results_best` [pyscf] | `tests/check_nial_results.py best`: both Ni–Al best estimates and their error bars, recomputed from `results/NiAl_pyscf_convergence.json` with the arithmetic written out again in the check, match those of `results/NiAl_pyscf_convergence.txt` to 5e-5 eV/atom; the table's estimates rest on the k-meshes the check uses, its k-mesh lines print the two steps (to 0.005 meV/atom) and the term (to 0.05) that the check recomputes, and its cutoff lines name the check's cutoff rows and print the terms it recomputes, to 0.005 meV/atom; and every formation energy quoted with an error bar to three decimal places in `README.md`, `CHANGELOG.md` and `docs/EAM_LIMITATIONS.md` is one of the two, rounded to that place (each file has to quote at least one). Needs only `python3`, so the main CI jobs run it too |
| `nial_results_scf` [pyscf] | `tests/check_nial_results.py scf`: three SCFs of the study rerun on 4 threads (fcc Ni spin-polarised, fcc Al and B2 NiAl; gth-szv-molopt-sr, 2×2×2 k-points, 400 Ha cutoff, 0.005 Ha smearing) must reproduce the stored `e`, `f` and `e_zero` to 1e-8 Ha. Ni runs with the density built from blocks of 3 k-points (`--multigrid-k-block`), and NiAl once with and once without them; the calls of PySCF's density routine are counted, so a blocked run fails if any call gets more than 3 of the 8 k-points. Skipped without the `pyscf` module |
| `multigrid_kblock_options` [unit, qa, pyscf] | `tests/check_multigrid_kblock.py`: `quantum/check_pyscf_multigrid_kblock.py` refuses a `--block` of 0, below 0 or of all 216 k-points of its mesh before any SCF runs; `quantum/worker.py pyscf` refuses `--multigrid-k-block` when it is negative or given without `--multigrid`; and the number of density calls that `nial_results_scf` accepts has an upper bound as well as a lower one. Without the `pyscf` module the worker part is left out |
| `results_provenance` [unit, qa] | every top-level `results/*.txt` and `results/*.json` is named in `results/PROVENANCE.md` and has a date, a command, a commit and a host. Historical files without all four are an explicit allow-list in `tests/check_results_provenance.py`; they must be named all the same |
| `ctest_skip_policy` [unit, ci] | `tests/check_ctest_skips.py --self-test`: the rule CI applies to CTest's JUnit report, tried on three built-in reports. A skipped `external_pyscf`, which is on the allow-list, is accepted; a skipped `external` is reported; a test that ran is not counted as skipped |
| `zhou04_params_table` [unit, qa] | `tools/gen_params.py --check`: `include/atomforge/zhou04_params.hpp` is what the script generates from `tools/zhou04_paper_params.csv`, and no file of the source tree has the SHA-256 of the GPL-2.0 LAMMPS `EAM_code` listing that was removed from `tools/`. An edited copy of the listing is not recognised, and `.git`, `out`, `__pycache__` and build directories are not searched; nothing is written or downloaded |
| `structure_misc` [unit] | composition, fraction and supercell bookkeeping; errors for unknown elements, prototypes and parent lattices |
| `io` [unit] | writers throw `cannot write` on unwritable paths; POSCAR, extended XYZ and `report.json` writers checked against the in-memory structure, `report.json` parsed as strict JSON (every string escaped, the element and potential names included; bytes that are not UTF-8 written as U+FFFD, with `json_escape` checked on every ASCII byte and on both sides of every edge of the UTF-8 byte ranges; non-finite numbers as `null`, finite ones to six significant digits; empty and real search results) |
| `materials_method` [materials, unit] | the sidecar's `atomforge_computed.fidelity`, caveat and placeholder reasons follow the potential: the EAM text exactly as before, and `classical-lj`, `external` or `unknown` with no mention of EAM otherwise; the EAM and LJ names come from the potentials themselves |
| `cli` [unit, cli, slow] | the `atomforge` executable: unknown, missing, non-numeric and out-of-range `search` arguments fail fast, and so does a value that is not finite (`inf`, `nan`, `1e999`) or only begins with a number (`1e,17`) for `--T`, `--volume`, `--fmax` or an LJ parameter, while the two worker deadlines take `inf`; finite values that give no result (a volume of 1e308 Å³/atom, a compressed LJ well 1e153 eV deep) end with exit status 2; usage and error exit codes, `elements`, `relax` (stable and Born-unstable cases), and a reduced `search` whose `report.json` and structure files are cross-checked. Runs as `test_atomforge cli <path-to-atomforge>`; the executable checks are skipped without the path |
| `materials_schema` [materials, unit] | the `forge.materials.v0` sidecar built from a hand-made search result: the required top-level fields, `produced_by` (tool, commit, potential, ISO-8601 timestamp with offset), the three contract quantities, each with `value`, `unit` and `maps_to`, and the `atomforge_computed` block (references, three hull phases, C11, C12, C44 and `born_stable` of the screened phase; an unscreened phase has no elastic block) |
| `materials_placeholders` [materials, unit] | `placeholders` lists exactly `Q_dielectric`, `loss_tangent` and `junction_gap_ueV`; each has `value: null`, `status` and `provenance` `placeholder` and a reason; the qpuforge defaults appear only under `qpuforge_default_for_reference`, never as a `value`; `atomforge_computed` is not flagged |
| `materials_determinism` [materials, unit] | the same search result and options give the same bytes, from the string builder and from the file writer; the text ends with a newline; the default timestamp is ISO-8601 UTC; an unwritable path throws |
| `materials_roundtrip` [materials, unit] | write, then parse: numbers survive, as does a label with a quote, a backslash and a tab; NaN is written as `null`; a worker name and a label with bytes that are not UTF-8 still give a sidecar that is UTF-8, with U+FFFD for each such byte; the top-level keys keep their fixed order; an empty hull still gives valid JSON; the test's own parser rejects malformed and truncated text |
| `materials_real_search` [materials, physics, slow] | the sidecar of a real Cu–Au search (no Monte Carlo, one solid-solution seed, 200 MD steps): its references and hull phases equal the `SearchResult` (chemical potentials, ids, formation energies, and C11, C44 and verdict of the screened phases), the placeholders are still flagged, and a second run of the search gives a byte-identical sidecar |

It does not cover the Monte Carlo ordering search beyond reduced runs (such as those in `hull`, `io`, `cli` and
`external_search`), or MD thermodynamics beyond the shift-invariance check.

The groups that start the Python worker (`external`, `external_relax`, `external_errors`, `external_search`,
`external_cli`, `external_pyscf` and `external_mace`) need `python3`: without it they exit with 77, which CTest reports
as skipped. `external_json` and `external_cli_args` do not need it, and `external_locale` then leaves out only its
checks through the worker. `external_pyscf` is also skipped without the `pyscf` module, as are `nial_results_table` and
`nial_results_scf`, and `external_mace` without `mace-torch` or without a model file named by `ATOMFORGE_MACE_MODEL`.
The entries that are Python scripts (`nial_results_table`, `nial_results_best`, `nial_results_scf`,
`multigrid_kblock_options`, `results_provenance`, `ctest_skip_policy` and `zhou04_params_table`) cannot start without
`python3`; CTest then counts them as failed (`Not Run`), not as skipped.

In CI a skip is not a pass. The `gcc`, `clang`, `werror` and `asan+ubsan` jobs run `tests/check_ctest_skips.py` on
CTest's JUnit report, and it fails the job for any skipped test outside its allow-list: `external_pyscf`, `external_mace`,
`nial_results_table` and `nial_results_scf`, whose packages those jobs do not install. CI runs `external_pyscf` and
`external_mace` in jobs of their own (`pyscf backend`, `mace backend`), which install the
packages (`pip install pyscf==2.15.1`; torch 2.15.0 CPU, `mace-torch==0.3.17` and `ase==3.30.0`), fetch `mace-mpa-0-medium.model` from
the ACEsuit GitHub release, verify its SHA-256, cache it, and fail if the test is skipped. The `pyscf backend` job runs
every entry labelled `pyscf`, so the three `nial_results_*` entries and `multigrid_kblock_options` run there with PySCF
installed.

## Toward the quantum level

`quantum/pyscf_dft_probe.py` runs periodic Kohn–Sham DFT (PBE, GTH pseudopotentials, k-points) with PySCF. It returns
energy, analytic forces and the stress tensor, which is everything the FIRE relaxer needs. On a 2-core cloud box, fcc Al
with 27 k-points took about 60 s per evaluation (`results/pyscf_probe_log.txt`; that run is spin-restricted with an odd
number of electrons over the k-mesh, so its energy is that of a charged cell, but its timing stands). For Ni–Al this
rung has now been climbed for energies, with the SCF of the bridge's `pyscf` worker: PBE with GTH pseudopotentials gives
the formation energies of B2 NiAl and L1₂ Ni₃Al as −0.635 ± 0.006 and −0.417 ± 0.005 eV/atom, with the ± over the
k-point, smearing, basis and cutoff steps that were varied, where calorimetry gives −0.685 and −0.428 and the EAM +0.07
for NiAl. A MACE foundation model, a machine-learned potential and not DFT, gives formation energies, elastic constants,
phonons and a hull of the right sign and size through the bridge ([Ni–Al through the bridge](#nial-through-the-bridge)).
Still out of reach on a 4-core machine is a relaxation or a search with DFT forces and stress at the settings of that
estimate: the forces and stress of one evaluation of B2 NiAl would take an estimated 12 to 28 hours.

### External potentials (the DFT bridge)

`ExternalPotential` (`include/atomforge/external.hpp`) is a `Potential` that streams structures to a persistent worker
process and reads back the energy, forces and virial. The worker is started once and kept for the whole relaxation or search;
messages are line-delimited JSON, versioned (protocol 1) and specified in [docs/EXTERNAL_PROTOCOL.md](docs/EXTERNAL_PROTOCOL.md).
The worker's stderr goes to a log file. A worker that cannot start, exits, times out, or answers with malformed JSON, the
wrong shape or a NaN raises `ExternalPotentialError` with the end of that log. With the default timeouts every request
has a deadline, 60 s for the start-up and handshake and 3600 s for each evaluation (`ExternalOptions`), so the bridge
does not hang. A timeout of `inf`, or of 1e9 s or more, removes the deadline (`--worker-timeout inf`,
`--worker-hello-timeout inf`): a worker that stays alive without answering is then waited for without limit.

`quantum/worker.py` is the reference worker, with three backends:

| backend | what it is | needs |
|---------|------------|-------|
| `lj` | the truncated-and-shifted Lennard-Jones of `include/atomforge/lj.hpp`, pure Python with periodic images | python3 |
| `pyscf` | periodic Kohn–Sham DFT with the probe's settings; analytic forces and stress; `--spin-polarised`, `--multigrid` with `--multigrid-k-block`, `--ke-cutoff` | numpy, pyscf |
| `mace` | a MACE foundation model through ASE (`--model` name or file); a machine-learned potential, not DFT | numpy, ase, mace-torch |

From the command line:

```bash
./build/atomforge relax A1 Ar --volume 40 --potential lj            # native C++ Lennard-Jones
./build/atomforge relax A1 Ar --volume 40 \
    --potential external:"python3 quantum/worker.py lj"           # the same model through the bridge
./build/atomforge relax A1 Al --cell hydrostatic --fmax 0.01 \
    --potential external:"python3 quantum/worker.py pyscf --kpts 2,2,2 --threads 2" --worker-log al.log
```

Both LJ runs above give E = -0.07762 eV/atom and V = 36.5108 Å³/atom in 33 FIRE steps (34 worker calls). For external
potentials the elastic tensor is off by default (`--elastic` turns it on), because it costs at least 24 more evaluations (12 strained cells, each with an internal relaxation; 24 for fcc Ar with the `lj` worker).
`--worker-timeout S` bounds each evaluation (default 3600 s; `inf` for none). `--worker-hello-timeout S` bounds the
start-up and handshake (default 60 s; MACE downloads its model then; `relax` only). The `pyscf` backend is spin-restricted
unless `--spin-polarised` is given, so Fe, Co and Ni come out non-magnetic by default. With `--spin-polarised` the
smearing width matters as well: in the recorded study (gth-szv-molopt-sr, 4×4×4 k-points) fcc Ni has 0.63 μB per atom at
`--smearing 0.005` and no moment at the default 0.01 Ha, so magnetic Ni needs 0.005 Ha or less
(`results/NiAl_pyscf_convergence.txt`, set 2-smearing). `relax` exits with 0 on success, 1 on usage and argument errors (unknown option or prototype, bad
value, extra arguments), and 2 on failures while running (unsupported element, a worker that fails), as `search` does.

In the tests, the bridge with the `lj` worker reproduces the native LJ energy, forces and virial to better than 1e-9 (the
differences were exactly zero in our runs) on rattled fcc, triclinic and unwrapped cells, and FIRE through the bridge
follows the native path step for step (79 steps, full cell).

The `pyscf` backend was checked against finite differences of its own energy (`quantum/check_pyscf_fd.py`, fcc Al,
gth-szv, 2×2×2 k-points, log in `results/pyscf_bridge_fd_log.txt`): the trace of the virial was -0.6362 eV analytic and
-0.6367 eV by finite strain, and a force on a displaced atom -0.11778 eV/Å analytic and -0.11777 eV/Å by finite
displacement. With Fermi smearing the worker returns the free energy E - σS, because that is what PySCF's forces and
stress are derivatives of; returning E instead put the virial off by a factor of 1.9. One evaluation took 26 s for the
1-atom cell and 131 s for the 4-atom cell on 2 threads. CI runs both optional backends in jobs of their own (see
[Testing](#testing)).

### Ni–Al through the bridge

Two different things were run through `ExternalPotential` for Ni–Al, and they must not be confused. **MACE** is a
machine-learned interatomic potential trained on PBE calculations; it is cheap enough for relaxations, phonons and a
search, and its numbers are predictions of a fitted model. **PySCF** is the DFT calculation itself (PBE, GTH
pseudopotentials); its numbers carry the approximations of the functional, the pseudopotentials and the basis set, and
mean something only once the basis, the k-points, the cutoff and the smearing are converged.

**MACE** (`quantum/run_nial_mace.sh`; records `results/NiAl_mace_mpa0_relax.txt` and `results/NiAl_mace_mp0_relax.txt`;
mace-torch 0.3.17, torch 2.15.0+cu132 run on the CPU, ASE 3.30.0, 4 threads, 2026-11-28). Each line is
`atomforge relax <prototype> ... --fmax 0.001 --elastic --phonons --worker-hello-timeout 300 --worker-log LOG --potential external:"python3 quantum/worker.py mace --model FILE --threads 4"`.
The two models are `mace-mpa-0-medium.model` (SHA-256 `75428afe…4fb638`) and MACE-MP-0 medium,
`2023-12-03-mace-128-L1_epoch-199.model` (SHA-256 `01bfe221…d35845`), both from the ACEsuit `mace-mp` GitHub releases; the
full hashes are in the records.

| | mace-mpa-0 | MACE-MP-0 | PBE, published | experiment |
|---|---|---|---|---|
| fcc Ni, a (Å) | 3.521 | 3.510 | 3.544 | 3.524 |
| fcc Al, a (Å) | 4.039 | 4.061 | 4.036 | 4.050 |
| B2 NiAl, a (Å) | 2.885 | 2.883 | 2.898 | 2.887 |
| L1₂ Ni₃Al, a (Å) | 3.561 | 3.556 | 3.582 | 3.572 |
| B2 NiAl, formation energy (eV/atom) | −0.659 | −0.692 | −0.677 | −0.685 (−0.60 to −0.70) |
| L1₂ Ni₃Al, formation energy (eV/atom) | −0.426 | −0.476 | −0.441 | −0.428 (−0.39 to −0.42) |
| reference energies Ni, Al (eV/atom) | −5.787, −3.740 | −5.732, −3.728 | | |

The published PBE values are from Lechermann, Fähnle and Sanchez, Intermetallics 13, 1096 (2005) (arXiv:cond-mat/0410285,
tables 1 and 2: mixed-basis pseudopotential calculations; fcc Ni and L1₂ Ni₃Al ferromagnetic). The experimental formation energies are
enthalpies of formation measured by aluminium-solution calorimetry at 298–300 K: B2 AlNi −66.1 ± 1.3 and L1₂ AlNi₃
−41.3 ± 1.3 kJ/mol of atoms (direct-reaction calorimetry: −65.7 ± 1.1 and −39.4 ± 0.6). They are taken from tables 7.1.2,
7.1.3, 7.3.2 and 7.3.3 of K. Rzyman, Z. Moser and J.-C. Gachon, "Calorimetric studies of the intermetallic compounds from
Al-Ti and Al-Ni systems", monograph chapter, pp. 93–146, read as the PDF in the RCIN repository of the Polish Academy of
Sciences (https://rcin.org.pl/ippt/Content/67610/PDF/WA727_25873_55602_Rzyman-Calorimetric.pdf; the enclosing volume
could not be confirmed from the PDF; its newest references are from 2004). The AlNi₃ solution values, −41.3 to −42.3
kJ/mol between 300 and 1123 K, were first published by Rzyman et al., J. Phase Equilibria 17, 173 (1996). The earlier
measurements the chapter tabulates (tables 7.1.4 and 7.3.4) span −58.3 to −67.4 kJ/mol of atoms for AlNi and −37.6 to
−40.6 for AlNi₃, the ranges in brackets above; that spread across methods, not the ± of one method, is the experimental
uncertainty. The measured lattice constants are those of `atomforge validate` for Ni and Al (3.5238 and 4.0494 Å in
Swanson and Tatge, NBS Circular 539, vol. 1, 1953), 2.887 Å for B2 NiAl at 50 at.% Ni (A. Taylor and N. J. Doyle,
J. Appl. Cryst. 5, 201 (1972)) and 3.572 Å for stoichiometric L1₂ Ni₃Al at room temperature (I. Halevy et al., "High
pressure study and electronic structure of NiAl and Ni₃Al compounds", Joint 20th AIRAPT–43rd EHPRG Conference, Karlsruhe,
2005, paper T12-O070, X-ray diffraction with Rietveld refinement, 3.572(5) Å, and 2.887(5) Å for NiAl; S. V. Raju et
al., J. Appl. Phys. 129, 225101 (2021), 3.572 ± 0.01 Å). Room-temperature enthalpies are compared here with 0 K energies without zero-point motion,
and room-temperature lattice constants with static 0 K ones. The two models differ by 0.03 eV/atom for NiAl and 0.05 eV/atom for Ni₃Al. mace-mpa-0 lies within
0.03 eV/atom of both the published PBE values and the calorimetric ones; MACE-MP-0 lies within 0.04 eV/atom of the PBE
values, and its Ni₃Al is 0.05 eV/atom more negative than the calorimetric value. These four phases are standard Materials
Project entries, and both models were trained on Materials Project PBE calculations (MPtrj; mace-mpa-0 also on the
Alexandria data), so they have very likely seen these structures; mace-mpa-0's −0.659 eV/atom for NiAl is the Materials
Project value (table below). The agreement checks the fit, not a prediction for unseen phases, where the error can be
larger. With that caveat, the spread of about 0.05 eV/atom is the error bar on
these MACE numbers; the Zhou04 EAM is off by about 0.75 eV/atom.

All four phases are Born-stable and have no imaginary phonon on the commensurate grid with both models (mace-mpa-0, in GPa:
Ni C11 = 290, C12 = 178, C44 = 136; Al 115, 65, 29; NiAl 214, 149, 117; Ni₃Al 199, 136, 124; phonons on 3×3×3 supercells
of the 4-atom cells and 4×4×4 of the B2 cell, highest mode 8.0, 7.9, 10.4 and 9.3 THz). The four relaxations with elastic
constants and phonons take about 2 minutes per model.

The search (`results/NiAl_mace_run.txt`, `results/NiAl_mace/`; the full command line in `results/PROVENANCE.md`):

```bash
./build/atomforge search Ni Al --out results/NiAl_mace --no-ss --no-mc --md-steps 300 --phonons \
    --worker-log nial_mace_search.log \
    --potential external:"python3 quantum/worker.py mace --model mace-mpa-0-medium.model --threads 4"
```

It made 1540 worker evaluations in 24 minutes, an upper bound: two short PySCF tests ran alongside it for about 4 of
them. The hull has L1₂ Ni₃Al (−426 meV/atom) and NiAl (−659 meV/atom), both
`STABLE (on hull, mechanically + thermally + dynamically stable)`. Its limits: it is reduced to the ordered prototypes
(an attempt that also relaxed the 27 solid solutions on 48-site cells was stopped unfinished, and the Monte Carlo stage
would need about 4e5 evaluations); the MD screen is 300 steps; the L1₀ prototype relaxes into B2 (c/a → 1/√2, the bcc
value, same energy), so the hull point is listed as `L1_0 NiAl`; and the prototype list has none of the other known Ni–Al
phases (Ni₅Al₃, Ni₂Al₃, NiAl₃), so the hull says nothing about their compositions.

**PySCF** (`quantum/nial_pyscf_convergence.py`; tables and best estimates in `results/NiAl_pyscf_convergence.txt`, every
SCF with its settings and wall time in `results/NiAl_pyscf_convergence.json`, how the cache was filled in
`results/PROVENANCE.md`; PySCF 2.15.1, 4 threads, 2026-11-28, with 54 SCFs added in December 2026 for the cutoff rows,
the denser k-meshes, and Ni₃Al's basis step and energy–volume scans). This is periodic Kohn–Sham DFT: PBE, GTH-PBE
pseudopotentials (Ni with 18 valence electrons, Al with 3), MOLOPT Gaussian basis sets and Fermi smearing. Each
formation energy comes from total energies at the experimental lattice constants: fcc Ni in its 4-atom cubic cell,
spin-polarised; fcc Al in its 4-atom cubic cell; B2 NiAl; and L1₂ Ni₃Al in its 4-atom cubic cell, spin-polarised. Every
SCF is the
worker's own (`worker.PySCF.scf` with `--multigrid`), run for the energy only on the symmetry-reduced k-mesh, which the
bridge itself does not use. The multigrid integrator reproduces the standard one's energies to a few 10⁻⁶ Ha per cell
and is 4 to 14 times faster for these orthogonal cells, but 6.5 times slower for the non-orthogonal 1-atom fcc cell,
which is why the fcc references use their cubic cells (`quantum/check_pyscf_multigrid.py`,
`results/pyscf_multigrid_check.txt`). Its memory grows with the number of k-points of the full mesh, and the 12×12×12
mesh of fcc Ni did not fit in 14 GB; the script therefore builds the density in blocks of at most 256 k-points, which
gives the same energy to 10⁻¹¹ Ha per cell (`quantum/check_pyscf_multigrid_kblock.py`,
`results/pyscf_multigrid_kblock_check.txt`). In the two tables below, the error terms in the last column are computed
from the unrounded energies of the record.

**B2 NiAl.**

| varied (the rest as in the best estimate) | values | Ef (eV/atom) | error term |
|---|---|---|---|
| density cutoff (SZV, 2×2×2) | 200, 400, 800 Ha, PySCF's default | −1.6417, −1.6236, −1.6235, −1.6235 | (0.11 meV from 400 to 800 Ha; a first check, not in the ±) |
| density cutoff (DZVP, 6×6×6) | 400, 800, 1200 Ha | −0.6184, −0.6184, −0.6184 | 0.08 meV, the largest change from 400 Ha in these two rows |
| density cutoff (TZV2P, 6×6×6) | 400, 800 Ha | −0.6102, −0.6102 | (0.08 meV; counted once, in the row above) |
| smearing σ (DZVP, 8×8×8) | 0.005, 0.0025 Ha | −0.6410, −0.6402 | 0.9 meV |
| k-mesh (DZVP) | 2³, 4³, 6³, 8³, 10³, 12³, 14³ | −0.9599, −0.6745, −0.6184, −0.6410, −0.6465, −0.6433, −0.6428 | 3.2 meV, the larger of the last two steps |
| basis (6×6×6) | SZV, DZVP, TZVP, TZV2P | −1.0367, −0.6184, −0.6087, −0.6102 | 1.6 meV |

Ef here is built from E0 = (E + F)/2 of each total energy, PySCF's zero-smearing estimate. The free energies F
themselves give values up to 0.02 eV/atom higher at σ = 0.005 Ha (the record lists both), and the σ = 0.0025 Ha row
shows that E0 no longer depends on σ. The best estimate combines DZVP at 14×14×14 with the basis correction TZV2P − DZVP
at 6×6×6, +0.008 eV/atom (TZVP − DZVP is +0.010 eV/atom at 4³, 6³ and 8³ alike):

**B2 NiAl, PBE with GTH pseudopotentials: Ef = −0.635 ± 0.006 eV/atom** at the experimental lattice constants. The ± is
the sum of four error terms from the table: for the cutoff, the largest change from 400 Ha to a higher cutoff with DZVP
and with TZV2P, the two basis sets of the estimate (with DZVP, from 800 to 1200 Ha Ef changes by less than 0.01 meV);
for the smearing, the change from the value used (0.005 Ha) to the next; for the k-mesh, the larger of the last two
steps; for the basis, the change at the last step. The k-mesh series oscillates, so its last step alone is a poor
measure: from 12×12×12 to 14×14×14 Ef moves by 0.5 meV/atom, but partly because the changes of fcc Al (−2.5 meV/atom,
which counts half in Ef) and of B2 NiAl (−0.8) offset each other. The ± measures numerical convergence within this
functional, these pseudopotentials and this family of basis sets, not their accuracy.

Relaxed: energy–volume scans (DZVP, 0.005 Ha, five lattice constants from −2% to +2%, third-order Birch–Murnaghan fits)
give at 8×8×8 a = 3.535 Å for Ni (B = 192 GPa), 4.038 Å for Al (78 GPa) and 2.894 Å for B2 NiAl (155 GPa); at 6×6×6 they
gave 3.537, 4.038 and 2.895 Å (193, 77 and 154 GPa), so the k-mesh moves them by at most 0.002 Å and 1.3 GPa. The cubic
cells have no internal coordinates, so the minimum of E(V) is the relaxed structure. Relaxing all three changes Ef by
+0.0003 eV/atom on both meshes, far less than the error bar, so the estimate holds for the relaxed structures too.

**L1₂ Ni₃Al.** Ni₃Al is a weak ferromagnet in spin-polarised PBE, and whether its moment forms here depends on the
smearing: at σ = 0.005 Ha it vanishes, at 0.0025 Ha it is 0.74 μB per formula unit and at 0.00125 Ha 0.80. The best
estimate therefore rests on the magnetic state, at 0.0025 Ha.

| varied (the rest as in the best estimate) | values | Ef (eV/atom) | error term |
|---|---|---|---|
| k-mesh (DZVP, 0.0025 Ha, ferromagnetic) | 6³, 8³, 10³, 12³ | −0.4325, −0.4386, −0.4398, −0.4398 | 1.2 meV, the larger of the last two steps |
| smearing σ (DZVP, 8×8×8) | 0.005 (no moment), 0.0025, 0.00125 Ha | −0.4341, −0.4386, −0.4394 | 0.7 meV |
| basis (8×8×8, 0.0025 Ha, ferromagnetic) | DZVP, TZVP, TZV2P | −0.4386, −0.4143, −0.4163 | 2.0 meV |
| basis (6×6×6, 0.005 Ha, no moment) | DZVP, TZVP, TZV2P | −0.4295, −0.4048, −0.4068 | (1.9 meV; not in the ±) |
| k-mesh (DZVP, 0.005 Ha, no moment) | 6³, 8³, 10³ | −0.4295, −0.4341, −0.4355 | |
| density cutoff (DZVP, 6×6×6, 0.0025 Ha, ferromagnetic) | 400, 800, 1200 Ha | −0.4325, −0.4317, −0.4317 | 0.8 meV |

The best estimate combines DZVP at 12×12×12 and 0.0025 Ha with the basis correction TZV2P − DZVP in the magnetic state
at 8×8×8, +0.022 eV/atom. From 10×10×10 to 12×12×12 Ef moves by only 0.02 meV/atom; by the same rule as for B2 NiAl, the
k-mesh term is the step before it, the larger of the two. Without the moment, at 6×6×6 and 0.005 Ha, the correction is
the same, +0.023; for B2 NiAl it was +0.008. The basis error term is the last basis step, TZVP to TZV2P, at the same
settings as the correction: 2.0 meV; without the moment it is 1.9. Until its cutoff rows were run, Ni₃Al used the 0.1
meV of B2 NiAl. The cutoff term is now Ni₃Al's own, from DZVP alone (TZV2P was not run above 400 Ha for Ni₃Al), and
about ten times that of B2 NiAl. From 400 to 800 Ha the total energy of fcc Ni falls by 0.8 meV/atom and that of B2 NiAl
by 0.3, which cancels in Ef to less than 0.1 meV; that of Ni₃Al rises by 0.2, so its Ef moves by 0.8 meV. From 800 to
1200 Ha it moves by 0.02 meV more, so 800 Ha is converged and the 0.8 meV is the error of the 400 Ha used:

**L1₂ Ni₃Al, PBE with GTH pseudopotentials, ferromagnetic: Ef = −0.417 ± 0.005 eV/atom** at the experimental lattice
constant; the ± is the sum of the four error terms in this table.

Relaxed: energy–volume scans like those of B2 NiAl, for Ni₃Al in its ferromagnetic state and its references at 0.0025
Ha, give a = 3.572 Å and B = 180 GPa for Ni₃Al on both meshes, 8×8×8 and 6×6×6. That is also the measured lattice
constant, which every other row uses. For the references at this smearing they give 3.534 Å and 190 GPa for Ni and 4.038
Å and 78 GPa for Al at 8×8×8, and 3.536 Å, 195 GPa, 4.040 Å and 76 GPa at 6×6×6: here the mesh moves the bulk modulus of
Ni by 5 GPa. Relaxing all three phases changes Ef by +0.0006 eV/atom (+0.0008 at 6×6×6), far less than the error bar, so
at the PBE lattice constants the estimate is −0.417 eV/atom as well.

The moment and its energy agree with published spin-polarised PBE. All-electron PBE at a = 3.568 Å gives 0.77 μB per
formula unit and a magnetic energy, E(non-magnetic) − E(ferromagnetic), of 22 meV per formula unit, 5.5 meV/atom
(F. Tran et al., Phys. Rev. B 102, 024407 (2020), tables III and IV). OQMD (entry 17890, 0.174 μB/atom), the Materials
Project (mp-2593) and Alexandria (agm001828376) give 0.70 to 0.74 μB per formula unit. Here, going from 0.005 to
0.0025 Ha at 8×8×8 turns the moment on and lowers Ef from −0.4341 to −0.4386 eV/atom. Measured, Ni₃Al has 0.23 μB per
formula unit and orders below 41 K (A. Aguayo, I. I. Mazin and D. J. Singh, Phys. Rev. Lett. 92, 147201 (2004), citing
F. R. de Boer et al., J. Appl. Phys. 40, 1049 (1969)): PBE puts the moment about three times too high, and the moment
changes Ef by a few meV/atom.

Comparison. Calorimetry gives −0.685 eV/atom for B2 NiAl (−0.60 to −0.70 across methods) and −0.428 for L1₂ Ni₃Al
(−0.39 to −0.42); MACE, a fitted model, gives −0.659 and −0.426 (mpa-0), −0.692 and −0.476 (MP-0). Published PBE
calculations, each value read in the source:

| PBE source (spin-polarised, ferromagnetic fcc Ni, unless noted) | B2 NiAl Ef (eV/atom) | a (Å) | L1₂ Ni₃Al Ef (eV/atom) | a (Å) |
|---|---|---|---|---|
| Lechermann, Fähnle and Sanchez, Intermetallics 13, 1096 (2005), mixed basis | −0.677 | 2.898 | −0.441 | 3.582 |
| OQMD, VASP PAW (entries 94913 and 17890; Kirklin et al., npj Comput. Mater. 1, 15010 (2015)) | −0.669 | 2.887 | −0.439 | 3.556 |
| L. Wang et al., Surf. Sci. 695, 121532 (2020), VASP; magnetism not stated; −1.324 eV per formula unit, halved here | −0.662 | 2.894 | | |
| Materials Project mp-1487 and mp-2593, as compiled by Kim et al., Sci. Data 4, 170162 (2017) | −0.659 | | −0.433 | |
| AFLOW LIB2, VASP PAW (AlNi_pv/61 and AlNi_pv/ICSD_58038.AB; Curtarolo et al., Comput. Mater. Sci. 58, 227 (2012)) | −0.658 | 2.887 | −0.431 | 3.560 |
| Alexandria PBE (agm001191494 and agm001828376) | −0.653 | 2.892 | −0.428 | 3.563 |
| H. Ruan et al., Mater. Sci. (Medžiagotyra) 23, 307 (2017), CASTEP | | | −0.451 | 3.577 |

Both DFT values here lie inside the experimental spread, and both are less negative than the published PBE values: B2
NiAl by 0.018 to 0.042 eV/atom (published −0.653 to −0.677), three to seven times its error bar, and L1₂ Ni₃Al by 0.011
to 0.034 (published −0.428 to −0.451), two to seven times its error bar. For B2 NiAl the structure agrees with theirs:
relaxed lattice constants 3.535, 4.038 and 2.894 Å (8×8×8) against 3.544, 4.036 and 2.898 Å in Lechermann et al., bulk
moduli 192, 78 and 155 GPa against 189, 75.5 and 155 GPa, and the moment of fcc Ni, 0.64 μB/atom (DZVP, 10×10×10), the
same. The structure of L1₂ Ni₃Al agrees as well: 3.572 Å and 180 GPa against 3.582 Å and 176 GPa there, with a moment of
0.74 μB per formula unit in both; the published PBE lattice constants above span 3.556 to 3.582 Å. The difference in Ef
is therefore more likely in the method (GTH pseudopotentials and Gaussian basis sets, against PAW plane waves or a mixed
basis) than in the settings varied here, but this study has not shown that: the error bars cover only the k-point,
smearing, basis and cutoff steps, and the difference has not been tracked down. The basis correction, three times larger
for Ni₃Al than for B2 NiAl, points at the Gaussian basis sets as one place to look.

Also learned on the way:
- A minimal basis is qualitatively wrong: SZV gives −1.05 eV/atom at 10×10×10, 0.4 eV/atom too negative, where its last
  k-mesh step is 9 meV/atom.
- The smearing must be small enough for the Ni reference to stay magnetic. At σ = 0.01 Ha the moment of fcc Ni vanishes
  (SZV, 4×4×4) and Ef moves by 6 meV/atom; at 0.005 Ha it is 0.63 μB/atom there, and 0.64 μB/atom at the settings of
  the best estimate.
- B2 NiAl started spin-polarised ends with no moment and the same energy, to 2×10⁻⁷ eV per cell.
- Ni₃Al needs a smaller smearing than its Ni reference: its moment is gone at 0.005 Ha, where fcc Ni keeps
  0.64 μB/atom, and forms at 0.0025 Ha.
- DZVP makes the compounds too stable against the elements: TZV2P raises Ef by 0.008 eV/atom for B2 NiAl and by 0.022
  for Ni₃Al.

Cost. Energies only, on 4 threads, at the settings of the best estimates (DZVP): at 14×14×14 and 0.005 Ha one SCF of fcc
Ni took 4407 s, of fcc Al 527 s and of B2 NiAl 501 s; at 12×12×12 and 0.0025 Ha, L1₂ Ni₃Al took 2051 s and fcc Ni 3626
s. A relaxation through the bridge needs forces and stress as well, which PySCF computes on the full k-mesh: one
evaluation of B2 NiAl took 131 s with SZV at 2×2×2 (8 k-points: SCF 12 s, forces 67 s, stress 53 s), 731 s with SZV at
4×4×4 (64 k-points: 24, 420 and 287 s) and 320 s with DZVP at 2×2×2 (31, 154 and 135 s)
(`quantum/run_nial_pyscf_bridge_cost.sh`, `results/NiAl_pyscf_bridge_cost.txt`). The free energies of these runs equal
those of the energy-only study at the same settings. Forces and stress grew 5.9-fold for 8 times the k-points; carried
from DZVP at 2×2×2 to the 2744 k-points of 14×14×14, that gives about 12 hours for the forces and stress of one
evaluation, 28 hours if the growth were linear, and the SCF on the full mesh adds to that. A FIRE relaxation from the
experimental lattice constant needs some 10 to 30 evaluations (MACE needed 31 at `--fmax 0.001`), so B2 NiAl alone would
take 5 to 34 days on these 4 cores, 500 to 3300 core-hours, and the spin-polarised 4-atom Ni cell more. That is not
affordable here, which is why the relaxed lattice constants come from energy-only scans. The CI test `external_pyscf`
exercises a DFT relaxation through the bridge on a small cell.

### The whole search through any potential

`atomforge search` takes the same `--potential` option, and every stage then uses that potential: the elemental
references, prototypes, solid solutions, Monte Carlo ordering, relaxation, hull, Born and MD screen, and the optional phonons.
All evaluations are made one at a time on a single `Potential`, with no threading over candidates. One worker process
therefore serves the whole search, and `ExternalPotential` refuses a concurrent call from a second thread rather than
interleaving requests. `report.json` names the backend in `"potential"` (for example `"external:lj(eps=0.0104,sigma=3.4,rc=8.5)"`).

```bash
./build/atomforge search Ar Kr --out out/ArKr --potential external:"python3 quantum/worker.py lj" --volume 38,38 \
    --prototypes L1_2,B2 --no-ss --no-mc --md-steps 50 --phonons --phonon-supercell 1
```

That run made 785 worker calls in 14.8 s, and the native `--potential lj` search gives identical energies and volumes
(test `external_search`). `--volume VA,VB` sets the starting volumes per atom for elements outside the Zhou04 table.
`--prototypes`, `--no-ss` and `--no-mc` cut the candidate list. That matters at DFT cost: with the default options the
Monte Carlo stage alone makes about 4e5 evaluations (21 runs of 400 sweeps over 48 sites). Even a search cut down in
`SearchOptions` to all prototypes, one fcc solid solution and one fcc MC run of one sweep, with 50 MD steps and Γ-only
phonons, made 2347 (Ar–Kr, LJ cut off at 5 Å, 18 candidates).

For QPU materials (Al/AlOx junction barriers, Nb and Ta surface oxides, TiN, the Si substrate) EAM is not enough. (Which of these the EAM can treat at all: [docs/EAM_LIMITATIONS.md](docs/EAM_LIMITATIONS.md).)
Oxides, nitrides and covalent solids need DFT or reactive potentials.

## Phonons

`include/atomforge/phonons.hpp` computes harmonic phonons by finite displacements. Each atom of the cell is displaced
by ±0.01 Å in a supercell, which gives the force constants by central differences. Unless `--phonon-supercell N` sets
its size (N cells along every lattice vector), the supercell is the smallest whose faces are at least twice the
potential's cutoff apart, limited to 8 cells along a lattice vector. For a potential that reports no cutoff, as the
`pyscf` and `mace` workers do, the faces are at least 10 Å apart instead. The acoustic sum rule is imposed on the self
term, and the dynamical matrix is built with minimum-image
weights. Frequencies at the q-points commensurate with the supercell are exact for those force constants, so the
stability check samples that grid, not a band path. A structure is dynamically stable when no mode is below −0.1 THz on
that grid. The check counts only when the supercell has at least two cells along every lattice vector and faces at least
one cutoff apart; without a cutoff, only the first condition applies. Otherwise it is reported as `not assessed`: a
Γ-only (1×1×1) check always passes, because the sum rule
zeroes the acoustic modes there, so bcc Cu at 1×1×1 is `not assessed`, not stable. Imaginary modes on any grid still mean
`dynamically UNSTABLE`. The size of the sum-rule correction, max |Σⱼ Φ|, is reported as `asr_violation`. It is 1e-13
eV/Å² for the EAM, and it shows egg-box errors of a DFT grid: a synthetic 0.05 eV/Å² egg box is reported as 0.0498, the
finite-difference value. `atomforge relax ... --phonons` prints the check. `search --phonons` adds it to the stability
screen (`STABLE (on hull, mechanically + thermally + dynamically stable)`, `UNSTABLE (imaginary phonons)`, or `phonons
not assessed` in the verdict) and to `report.json` as `screen.phonons`.

| | this code (Zhou04 EAM) | experiment, Cu at 80 K (Svensson, Brockhouse and Rowe, Phys. Rev. 155, 619 (1967)) |
|---|---|---|
| fcc Cu, X transverse | 5.11 THz | 5.10 THz |
| fcc Cu, X longitudinal | 8.34 THz | 7.25 THz |
| fcc Cu, highest mode (L point) | 8.39 THz | |
| fcc Cu, acoustic modes at Γ | 1e-7 THz | 0 |
| bcc Cu | imaginary, −1.12 THz at N | (bcc Cu is not stable) |

The longitudinal modes come out 15% stiff with this potential (16% for the highest mode); the transverse X mode is within
0.2%. That is the Zhou04 potential's stiffness, not a supercell effect: at a q that is commensurate with neither supercell,
(0.31, 0.12, 0.05) 2π/a, the 6×6×6 and 8×8×8 supercells agree to 4.5e-4 THz. (At X and L they agree exactly by
construction.) The `phonons` test therefore allows 20% for the longitudinal X mode and the highest frequency, and 5% for
the transverse X mode. Multi-atom cells are checked by folding: the 4-atom cubic fcc cell reproduces the primitive cell's
frequencies at q + G to 1e-7 THz, and L1₂ Cu₃Au (masses 63.5 and 197.0) matches its doubled 8-atom cell to 3e-10 THz.
For the native Lennard-Jones fcc lattice, the finite-displacement
frequencies agree with the analytic lattice-sum dispersion to 2e-4 THz, and the force constants through the `lj` worker
are identical to the native ones. The cost is 6 evaluations per atom of the cell, on the supercell, which is small for EAM
but dominant for DFT.

## Limitations

The Monte Carlo search runs on 48-site cells. Dynamical stability is checked by MD heat-and-quench, and by phonons when
`--phonons` is given; the phonon check samples only the q-points commensurate with its supercell, so a small supercell
(`--phonon-supercell 1` is Γ only, and is reported as `not assessed`) can miss an instability.
There is no magnetism and no charge transfer (EAM). Alloy energies are qualitative.

The neighbour list accepts atoms anywhere in space: the periodic-image range grows with how far atoms lie outside the home
cell (earlier versions silently dropped pairs for atoms two or more cells away, or one cell away in a small triclinic cell).
The cost of building the list grows with that distance, so long simulations should keep positions wrapped; `run_md` wraps atoms
that drift more than one cell outside the home cell. The list refuses a cell, a position or a cutoff that is not finite.

A number that is not finite is no evidence for or against a structure. A relaxation, the elastic constants, the
heat-and-quench run and the phonon check have no result when a number they use is not finite (an energy model that returns
NaN, a temperature no run survives). Through the bridge a worker's NaN raises an error instead, which ends the run. In a
search, a candidate without a finite energy is neither a point of the hull nor screened. A screened candidate without
elastic constants or a heat-and-quench run gets the verdict `NOT ASSESSED (...)`, with the reason, unless another check
failed; without phonons the verdict says `phonons not assessed`. The missing numbers are `null` in `report.json`, and so
is `born_stable` in the materials sidecar. An element with a structure that has no finite energy stops the search,
because its reference is then not known.

## Licence

Copyright (c) 2026 Secured Cyber Solutions Ltd. All rights reserved.

This is proprietary software of Secured Cyber Solutions Ltd, licensed under the
[Secured Cyber Solutions Proprietary Software Licence v1.0](LICENSE). It is **not open source**:
no use, copying, modification or distribution is permitted without written permission from SCS.
Third-party components are listed in [NOTICE](NOTICE).

Licensing enquiries: https://securedcybersolutions.co.uk
