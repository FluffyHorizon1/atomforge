# What the built-in EAM cannot do

atomforge's built-in energy model is the Zhou–Johnson–Wadley (2004) embedded-atom method (`include/atomforge/potential.hpp`,
parameters in `include/atomforge/zhou04_params.hpp`, generated from `tools/zhou04_paper_params.csv`). It is fast and it gets
elemental metals and weakly-bonded alloys qualitatively right. This page states where it does not, with the numbers, so
that the DFT / `ExternalPotential` work has an explicit baseline to beat rather than a footnote to find. Everything here is
software screening; nothing on it is a fabrication claim.

Three groups of `tests/test_eam_limits.cpp` (`ctest -L eam`) assert parts of this page and fail if one of them changes.
`eam_nial` checks the elemental references and the formation energies of the ordered prototypes in section 1; `eam_warn`
checks the CLI's warning, the `eam_known_failure` field and the verdict suffix; `eam_scope` checks that the Zhou04 table
(section 3) has 17 elements and lacks O, N, Si and Nb. No test checks the numbers in section 1 that only the full search
gives, and these groups do not cover section 2.

## 1. Ni–Al is a known failure

`README.md` ("Validation") says the search fails for Ni–Al. The committed record is `results/NiAl/` (`report.json`, run log
`results/NiAl_run.txt`, potential `Zhou04-EAM`). The numbers, in eV/atom, relative to the lowest elemental reference
(Ni fcc −4.4500 eV, Al fcc −3.5800 eV):

| structure | x(Al) | formation energy Ef | above hull | note |
|---|---|---|---|---|
| B2 NiAl | 0.50 | **+0.0676** | +0.0746 (full search) | calorimetry: −0.685 (README) |
| L1₁ NiAl | 0.50 | +0.0121 | | lowest equiatomic ordered prototype |
| L1₀ NiAl | 0.50 | +0.0162 | | |
| L1₂ Ni₃Al | 0.25 | +0.0334 | | |
| L1₂ NiAl₃ | 0.75 | −0.0092 | | the most strongly bound ordered prototype |
| MC-bcc NiAl₃ (Monte Carlo ordering) | 0.75 | −0.0104 | 0 (on hull) | the deepest point in the whole search |

What this shows:

- **Wrong sign and size.** B2 NiAl, the structure NiAl is observed in, is predicted *unbound* by +0.07 eV/atom against −0.685
  by calorimetry (−0.60 to −0.70 across methods; README): an error of about 0.75 eV/atom. The deepest hull point in the whole search is −0.010 eV/atom.
- **Wrong ordering.** Among the equiatomic ordered phases the EAM puts B2 about 56 meV *above* L1₁ and 51 meV above L1₀.
- **Spurious "stable" verdicts.** The stability screen is relative to the model's own hull. In `results/NiAl_run.txt` the
  only two candidates it calls `STABLE (on hull, mechanically + thermally …)` are Al-rich Monte Carlo cells that started on
  a bcc lattice and relaxed to fcc packing (NiAl₃ at −10.4 meV and NiAl₇ at −9.8 meV/atom). Those are artefacts of an
  almost flat energy landscape, not predictions; do not read a Ni–Al `STABLE` from this potential as evidence a compound
  exists.
- **The CLI says so.** `atomforge search` and `atomforge relax` on Ni–Al with the built-in EAM
  (the default `--potential eam`) print a warning on stderr that names this page and
  `--potential external`. `report.json` gains an additive field `"eam_known_failure": true`.
  Each screen verdict is suffixed ` (EAM known failure; not evidence)`. The formation energies
  are unchanged, and `eam_nial` still pins them. An external potential does not warn and does
  not set the field.
- The README gives the reason: strongly bonding intermetallics need quantum-level energies (DFT). The EAM's alloy energies
  come from combining single-element fits with a generic mixing rule, which has no term for the charge transfer and
  directional d-band bonding that bind Ni–Al.

`eam_nial` pins B2 Ef (+0.0676 ± 0.002), the lowest prototype (−0.0092, L1₂ NiAl₃), the equiatomic ordering and the
prototype-only hull, states the failure as inequalities (Ef > 0, more than 0.5 eV from experiment, no prototype binding by
more than 50 meV), and compares the ten ordered prototypes of `results/NiAl/report.json`, B2 among them, with a fresh
computation: all ten have to be found, each with its formation energy within 1e-6 eV/atom. It runs in well under a second
(prototypes only: no solid solutions, no Monte Carlo, no screening), so it is in the default `ctest`.

The record's other numbers are not compared, its nine solid-solution and 21 Monte Carlo entries among them. The test does
not compute those (it stops after the ordered prototypes; the full search takes minutes), and the Monte Carlo entries
depend on how the CLI was built. The record is from a `-march=native` build: at e7d7ae4, the commit that introduced it,
g++ with `-O3 -march=native` reproduces `results/NiAl/` byte for byte. Built the same way, `main` at dda3eb8 (2026-12-17)
gives the same numbers and structures and adds only the `eam_known_failure` field and the verdict suffix
(`results/PROVENANCE.md`). The default build of dda3eb8, without that flag, gives the same references, the same prototype
and solid-solution formation energies to the six digits of `report.json` and, apart from the suffix, the same seven
screen verdicts, whether g++ or clang++ compiles it, but its annealing takes other paths: 15 of the 21 Monte Carlo
formation energies differ, nine of them by 0.08 to 2.2 meV/atom. MC-bcc NiAl₃, the deepest hull point, comes out at −11.2
instead of −10.4 meV/atom, and B2 NiAl at +0.0751 instead of +0.0746 eV/atom above the hull. The full-search numbers on
this page are the record's.

A failure of `eam_nial` means that the EAM's Ni–Al numbers moved away from the pins, in either direction, or that the
record's ordered prototypes no longer match the code. The message lists what to update together, this page included.

Both kinds of backend now give Ni–Al the right sign and size through `ExternalPotential` (README, "Ni–Al through the
bridge"): periodic DFT (PySCF, PBE with GTH pseudopotentials) gives B2 NiAl −0.635 ± 0.006 eV/atom
(`results/NiAl_pyscf_convergence.txt`), and a MACE foundation model, a machine-learned potential, gives −0.66 eV/atom and
puts NiAl and L1₂ Ni₃Al on the hull (`results/NiAl_mace_*`). The acceptance test therefore went to the backends rather
than replacing this pin: `external_mace` asserts the B2 formation energy for MACE, and `eam_nial` stays as it is, because
it pins the built-in EAM, which has not changed.

## 2. Other limitations of the model and the search

From `README.md` ("Limitations", "Validation") and the committed runs:

- **No magnetism and no charge transfer.** Fe, Co and Ni are treated as non-magnetic metals; ionic and mixed ionic–covalent
  bonding is out of reach. Alloy energies are qualitative.
- **Spurious phases.** The Cu–Au search predicts extra hcp-based phases that are likely artefacts of the potential
  (README, "Cu–Au"). Treat the on-hull phases that experiment does not know as suspect until checked with DFT.
- **Stiff longitudinal phonons.** For fcc Cu the EAM's X-point longitudinal mode is about 15% above experiment (8.34 vs 7.25
  THz); the `phonons` test allows 20% for it and 5% for the transverse mode (`README.md`, Phonons).
- **Small cells.** The Monte Carlo ordering search runs on 48-site cells, so it can only see orderings commensurate with them.
- **Stability screen.** Dynamical stability is the MD heat-and-quench check, and the finite-displacement phonon check only when
  `--phonons` is given and only at q-points commensurate with the phonon supercell (`--phonon-supercell 1` is Γ only and
  is reported as `not assessed`).

These are requirements on a DFT (or ML) backend, not caveats to carry silently: charge transfer for oxides and
intermetallics, and a route to phonon stability, are what the `ExternalPotential` bridge (`docs/EXTERNAL_PROTOCOL.md`) is for.

## 3. Which QPU-stack materials the EAM cannot treat

The Zhou04 table covers **17 metals only**: Cu, Ag, Au, Ni, Pd, Pt, Al, Pb, Fe, Mo, Ta, W, Mg, Co, Ti, Zr, Cr. There is no
oxygen, nitrogen, silicon or niobium. `ZhouEAM` refuses them (`ZhouEAM: no parameters for O (supported: …)`), and the
search cannot be started for a pair containing one; it never falls back to a guess. For the materials stack named in
qpuforge's `ROADMAP.md` Phase 0 and in the README ("Toward the quantum level"):

| QPU-stack material | needs | EAM can treat it? |
|---|---|---|
| Al metal | Al | **yes**, as an elemental fcc metal only (all 17 elements pass `validate`) |
| Al/AlOx junction barrier (amorphous or crystalline oxide) | Al, O | **no**: no O |
| Ta metal | Ta | **yes**, as an elemental bcc metal only |
| Ta surface oxide | Ta, O | **no**: no O |
| Nb metal | Nb | **no**: Nb is not in the table |
| Nb surface oxide | Nb, O | **no**: no Nb, no O |
| TiN | Ti, N | **no**: no N (Ti alone is in the table) |
| Si substrate | Si | **no**: no Si (covalent; needs DFT or a reactive potential) |

Even where an element is in the table, "treatable" means *bulk elemental metal structure and metal–metal alloy energies at
the qualitative level of section 2*: not oxides, nitrides, interfaces, surfaces, dielectric loss, or superconducting
properties. Oxides, nitrides and covalent solids need DFT or reactive potentials (README, "Toward the quantum level"), which
is the planned "Materials loop" work after `ExternalPotential`. `eam_scope` pins the number of elements in the table (17),
that O, N, Si and Nb are absent, and that each compound row above cannot be set up, so adding or removing an element cannot
silently make this page wrong.

Note on Nb: the backlog text for this item lists O, N and Si as missing; Nb is missing from the table too (checked against
`zhou04_params.hpp`), which matters because Nb is one of the stack's superconductors.
