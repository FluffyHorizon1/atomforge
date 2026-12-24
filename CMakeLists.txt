cmake_minimum_required(VERSION 3.16)
project(atomforge VERSION 0.1.0 LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# Host-specific codegen; leave OFF for reproducible CI and release binaries.
option(ATOMFORGE_NATIVE "Enable -march=native for the CLI, test_atomforge and test_materials_contract" OFF)
option(ATOMFORGE_BUILD_TESTS "Build the tests/ CTest suite (the CLI validate test is always registered)" ON)

# --- forge.materials.v0 sidecar: record the git commit ("unknown" outside a git checkout).
find_package(Git QUIET)
set(ATOMFORGE_GIT_COMMIT "unknown")
if(GIT_FOUND)
  execute_process(COMMAND ${GIT_EXECUTABLE} rev-parse HEAD
                  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                  OUTPUT_VARIABLE _af_commit OUTPUT_STRIP_TRAILING_WHITESPACE
                  RESULT_VARIABLE _af_rc ERROR_QUIET)
  if(_af_rc EQUAL 0 AND _af_commit)
    set(ATOMFORGE_GIT_COMMIT "${_af_commit}")
  endif()
endif()
# --- end forge.materials.v0 sidecar (commit) ---

add_library(atomforge INTERFACE)
target_include_directories(atomforge INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
# --- forge.materials.v0 sidecar: embed the commit in the sidecar writer.
target_compile_definitions(atomforge INTERFACE ATOMFORGE_GIT_COMMIT="${ATOMFORGE_GIT_COMMIT}")
# --- end forge.materials.v0 sidecar (commit define) ---
add_executable(atomforge_cli src/main.cpp)
set_target_properties(atomforge_cli PROPERTIES OUTPUT_NAME atomforge)
target_link_libraries(atomforge_cli PRIVATE atomforge)
target_compile_options(atomforge_cli PRIVATE -Wall -Wextra -O3)
if(ATOMFORGE_NATIVE)
  target_compile_options(atomforge_cli PRIVATE -march=native)
endif()

enable_testing()
add_test(NAME validate COMMAND atomforge_cli validate)
# Gate on the process exit code (cmd_validate returns 1 on any GS mismatch).
# Do not set PASS_REGULAR_EXPRESSION: CTest then ignores the exit code, so a
# future check that still prints "ground state correct for 17/17 elements" but
# returns non-zero (for example a lattice-constant failure) would be reported
# as a pass.
# "MISMATCH" is printed only on a wrong predicted ground state; it does not
# appear in a passing run's output.
set_tests_properties(validate PROPERTIES
  FAIL_REGULAR_EXPRESSION "MISMATCH")

if(ATOMFORGE_BUILD_TESTS)
  add_executable(test_atomforge tests/test_atomforge.cpp)
  target_link_libraries(test_atomforge PRIVATE atomforge)
  target_compile_options(test_atomforge PRIVATE -Wall -Wextra -O3)
  if(ATOMFORGE_NATIVE)
    target_compile_options(test_atomforge PRIVATE -march=native)
  endif()

  # One CTest entry per test group; labels allow e.g. `ctest -L derivatives` or `ctest -LE slow`.
  # The CLI test is named `validate` (from ci/actions-ctest) so the unit-test group is `validate_unit`.
  function(atomforge_add_group group)
    add_test(NAME ${group} COMMAND test_atomforge ${group})
    set_tests_properties(${group} PROPERTIES LABELS "${ARGN}" TIMEOUT 120)
  endfunction()
  atomforge_add_group(forces        unit derivatives)
  atomforge_add_group(virial        unit derivatives)
  atomforge_add_group(invariance    unit symmetry)
  atomforge_add_group(relax         physics)
  atomforge_add_group(born          physics)
  atomforge_add_group(hull          physics slow)
  atomforge_add_group(validate_unit unit)
  atomforge_add_group(io             unit)

  # Regression tests for the NeighborList fix: atoms displaced by whole lattice vectors, and MD invariance under such shifts.
  atomforge_add_group(unwrapped     physics symmetry)
  atomforge_add_group(md_invariance physics symmetry)

  # The stability screen with numbers that are not finite: a temperature no run survives, an energy model that returns
  # NaN or infinity. No part of the screen may give a result on them.
  atomforge_add_group(nonfinite     physics)

  # Coverage groups: bookkeeping and error paths, file writers (POSCAR / extxyz / report.json), and the CLI itself.
  # `io` (registered above) now also runs the writer round trips.
  atomforge_add_group(structure_misc unit)
  # The cli group (a01 argument checks + the coverage checks) drives the real executable and runs a reduced `search`,
  # so it needs the path as a second argument.
  add_test(NAME cli COMMAND test_atomforge cli $<TARGET_FILE:atomforge_cli>)
  set_tests_properties(cli PROPERTIES LABELS "unit cli slow" TIMEOUT 600)
endif()

# ExternalPotential bridge (include/atomforge/external.hpp), the native Lennard-Jones potential and quantum/worker.py.
# Groups that need python3 exit 77 when it is missing, which CTest reports as skipped.
if(ATOMFORGE_BUILD_TESTS)
  add_executable(test_external tests/test_external.cpp)
  find_package(Threads REQUIRED)
  target_link_libraries(test_external PRIVATE atomforge Threads::Threads)
  target_compile_options(test_external PRIVATE -Wall -Wextra -O3)
  target_compile_definitions(test_external PRIVATE ATOMFORGE_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
  function(atomforge_add_external_group group)
    add_test(NAME ${group} COMMAND test_external ${group})
    set_tests_properties(${group} PROPERTIES LABELS "${ARGN}" TIMEOUT 300 SKIP_RETURN_CODE 77)
  endfunction()
  atomforge_add_external_group(lj              unit derivatives)
  atomforge_add_external_group(external        unit external)
  atomforge_add_external_group(external_relax  physics external)
  atomforge_add_external_group(external_errors unit external)
  atomforge_add_external_group(external_search physics external slow)
  add_test(NAME external_cli COMMAND test_external external_cli $<TARGET_FILE:atomforge_cli>)
  set_tests_properties(external_cli PROPERTIES LABELS "cli external" TIMEOUT 300 SKIP_RETURN_CODE 77)
  # Python-independent checks in their own entries, so the python3 groups above can report "skipped" without python3.
  atomforge_add_external_group(external_json   unit external)
  atomforge_add_external_group(external_locale unit external)
  add_test(NAME external_cli_args COMMAND test_external external_cli_args $<TARGET_FILE:atomforge_cli>)
  set_tests_properties(external_cli_args PROPERTIES LABELS "cli external" TIMEOUT 300 SKIP_RETURN_CODE 77)
  # The optional backends end to end. Skipped (exit 77) unless the Python packages are installed; external_mace also needs
  # ATOMFORGE_MACE_MODEL to name a model file. CI runs them in jobs of their own (`ctest -L pyscf`, `ctest -L mace`).
  add_test(NAME external_pyscf COMMAND test_external external_pyscf)
  set_tests_properties(external_pyscf PROPERTIES LABELS "physics;external;pyscf;slow" TIMEOUT 1500 SKIP_RETURN_CODE 77)
  add_test(NAME external_mace COMMAND test_external external_mace)
  set_tests_properties(external_mace PROPERTIES LABELS "physics;external;mace;slow" TIMEOUT 900 SKIP_RETURN_CODE 77)
endif()
# --- forge.materials.v0 sidecar tests (self-contained block).
# Sits after the CLI validate test so it composes with ci/actions-ctest and with
# chore/atomforge-tests-suite: if both if(ATOMFORGE_BUILD_TESTS) blocks appear,
# keep both. Labels follow the suite's scheme (`ctest -L materials`, `-L unit`,
# `-LE slow`).
if(ATOMFORGE_BUILD_TESTS)
  add_executable(test_materials_contract tests/test_materials_contract.cpp)
  target_link_libraries(test_materials_contract PRIVATE atomforge)
  target_compile_options(test_materials_contract PRIVATE -Wall -Wextra -O3)
  if(ATOMFORGE_NATIVE)
    target_compile_options(test_materials_contract PRIVATE -march=native)
  endif()
  foreach(group schema placeholders determinism roundtrip method)
    add_test(NAME materials_${group} COMMAND test_materials_contract ${group})
    set_tests_properties(materials_${group} PROPERTIES LABELS "materials;unit" TIMEOUT 120)
  endforeach()
  # Tiny Cu-Au search (no MC, 1 seed, short MD), run twice for determinism.
  add_test(NAME materials_real_search COMMAND test_materials_contract real_search)
  set_tests_properties(materials_real_search PROPERTIES LABELS "materials;physics;slow" TIMEOUT 300)
endif()
# --- end forge.materials.v0 sidecar tests ---

# Finite-displacement phonons (include/atomforge/phonons.hpp).
if(ATOMFORGE_BUILD_TESTS)
  add_executable(test_phonons tests/test_phonons.cpp)
  target_link_libraries(test_phonons PRIVATE atomforge)
  target_compile_options(test_phonons PRIVATE -Wall -Wextra -O3)
  target_compile_definitions(test_phonons PRIVATE ATOMFORGE_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
  add_test(NAME phonons COMMAND test_phonons phonons)
  set_tests_properties(phonons PROPERTIES LABELS "physics phonons" TIMEOUT 300)
  add_test(NAME phonons_lj COMMAND test_phonons phonons_lj)
  set_tests_properties(phonons_lj PROPERTIES LABELS "unit phonons" TIMEOUT 300)
  add_test(NAME phonons_basis COMMAND test_phonons phonons_basis)
  set_tests_properties(phonons_basis PROPERTIES LABELS "unit phonons" TIMEOUT 300)
  add_test(NAME phonons_asr COMMAND test_phonons phonons_asr)
  set_tests_properties(phonons_asr PROPERTIES LABELS "unit phonons" TIMEOUT 300)
  add_test(NAME phonons_search COMMAND test_phonons phonons_search)
  set_tests_properties(phonons_search PROPERTIES LABELS "physics phonons slow" TIMEOUT 600)
endif()

# EAM limits (tests/test_eam_limits.cpp): the Ni-Al known failure pinned as it is, and which elements the Zhou04 EAM cannot treat.
if(ATOMFORGE_BUILD_TESTS)
  add_executable(test_eam_limits tests/test_eam_limits.cpp)
  add_dependencies(test_eam_limits atomforge_cli)
  target_link_libraries(test_eam_limits PRIVATE atomforge)
  target_compile_options(test_eam_limits PRIVATE -Wall -Wextra -O3)
  target_compile_definitions(test_eam_limits PRIVATE ATOMFORGE_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
                             "ATOMFORGE_CLI=\"$<TARGET_FILE:atomforge_cli>\"")
  add_test(NAME eam_nial COMMAND test_eam_limits eam_nial)
  set_tests_properties(eam_nial PROPERTIES LABELS "physics eam" TIMEOUT 300)
  add_test(NAME eam_warn COMMAND test_eam_limits eam_warn)
  set_tests_properties(eam_warn PROPERTIES LABELS "physics eam cli" TIMEOUT 300)
  add_test(NAME cli_deadline COMMAND test_eam_limits cli_deadline)
  set_tests_properties(cli_deadline PROPERTIES LABELS "unit cli" TIMEOUT 120)
  add_test(NAME eam_scope COMMAND test_eam_limits eam_scope)
  set_tests_properties(eam_scope PROPERTIES LABELS "unit eam" TIMEOUT 120)
endif()

# Headline Ni-Al numbers. nial_results_best needs only Python, so every CI job that runs ctest runs it, except the
# mace job (`ctest -L mace`).
# nial_results_table and nial_results_scf need PySCF and exit 77 without it (CTest skip). The existing
# pyscf job runs `ctest -L pyscf` and fails if a labelled test is skipped, so those two run there.
if(ATOMFORGE_BUILD_TESTS)
  set(_nial_results ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_nial_results.py)
  add_test(NAME nial_results_table COMMAND python3 ${_nial_results} table)
  set_tests_properties(nial_results_table PROPERTIES LABELS "pyscf" TIMEOUT 180 SKIP_RETURN_CODE 77
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
  add_test(NAME nial_results_best COMMAND python3 ${_nial_results} best)
  set_tests_properties(nial_results_best PROPERTIES LABELS "pyscf" TIMEOUT 60
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
  add_test(NAME nial_results_scf COMMAND python3 ${_nial_results} scf)
  set_tests_properties(nial_results_scf PROPERTIES LABELS "pyscf" TIMEOUT 600 SKIP_RETURN_CODE 77
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endif()

# #51: every results/*.txt and results/*.json is named in results/PROVENANCE.md, and carries date,
# command, commit and host unless tests/check_results_provenance.py allow-lists it. The allow-list
# lifts only that header rule: an allow-listed file must still be named.
# No SKIP_RETURN_CODE: a missing python3 fails the test. The plain ctest jobs pick this up;
# the label-filtered pyscf and mace jobs run it explicitly.
if(ATOMFORGE_BUILD_TESTS)
  add_test(NAME results_provenance COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_results_provenance.py)
  set_tests_properties(results_provenance PROPERTIES LABELS "unit;qa" TIMEOUT 30
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endif()

# Post-merge follow-ups of #71: --block of quantum/check_pyscf_multigrid_kblock.py, --multigrid-k-block without
# --multigrid in quantum/worker.py, and the upper bound of blocks_used() in tests/check_nial_results.py. Needs only
# Python; without the pyscf module the worker checks are left out. The plain ctest jobs run it, and the pyscf job,
# which installs pyscf and runs only the tests labelled pyscf, runs it too, so the worker checks are not left out in CI.
if(ATOMFORGE_BUILD_TESTS)
  add_test(NAME multigrid_kblock_options COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_multigrid_kblock.py)
  set_tests_properties(multigrid_kblock_options PROPERTIES LABELS "unit;qa;pyscf" TIMEOUT 120
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endif()

# #52: the skip allow-list itself. Runs in every job that executes plain ctest.
# A missing python3 fails the test (no SKIP_RETURN_CODE), which is the point.
if(ATOMFORGE_BUILD_TESTS)
  add_test(NAME ctest_skip_policy COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_ctest_skips.py --self-test)
  set_tests_properties(ctest_skip_policy PROPERTIES LABELS "unit;ci" TIMEOUT 30
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endif()

# The Zhou04 parameter header is generated from tools/zhou04_paper_params.csv, and the
# GPL-2.0 LAMMPS EAM_code listing must not be committed back. Python only; no network.
if(ATOMFORGE_BUILD_TESTS)
  add_test(NAME zhou04_params_table COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/tools/gen_params.py --check)
  set_tests_properties(zhou04_params_table PROPERTIES LABELS "unit;qa" TIMEOUT 30
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endif()
