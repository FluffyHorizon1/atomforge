#!/usr/bin/env bash
# Cross-repo check of the forge.materials.v0 contract (qpuforge docs/DATA_CONTRACT.md, decision D3 of qpuforge
# docs/design/q16-materials-ingestion.md): atomforge writes a sidecar, qpuforge's own reader reads it.
#
#   tools/qpuforge_crosscheck.sh <atomforge-binary> <qpuforge-binary> <qpuforge-source-dir> [work-dir]
#
# 1. `atomforge search Cu Au --quick --materials` writes materials-contract-CuAu.json (three null placeholders today).
# 2. `qpuforge analyze <Alpha-1 v1.1> --materials <that file>` must exit 0, print that it read a forge.materials.v0
#    sidecar, report every quantity as a skipped placeholder and apply nothing.
# 3. When the qpuforge source contains `materials apply` (src/qpuforge.cpp defines cmd_materials; the pinned
#    reader 9b3b54d does), the sidecar is also saved into a chip copy, whose materials_source must carry the
#    sidecar's SHA-256. A failed `qpuforge materials --help` is not a reason to skip that check.
# Exit 0 when every check passes, 1 when a check fails, 2 on bad usage or a missing input.
# Needs bash, grep and sha256sum. Commands are run directly; nothing is eval'd.
set -euo pipefail

usage() {
  echo "usage: tools/qpuforge_crosscheck.sh <atomforge-binary> <qpuforge-binary> <qpuforge-source-dir> [work-dir]" >&2
  exit 2
}

if [ "$#" -lt 3 ] || [ "$#" -gt 4 ]; then
  usage
fi

AF=$1
QF=$2
QSRC=$3
WORK=${4:-qpuforge-crosscheck}

missing() {
  echo "$1" >&2
  exit 2
}

if [ ! -f "$AF" ] || [ ! -x "$AF" ]; then
  missing "atomforge binary missing or not executable: $AF"
fi
if [ ! -f "$QF" ] || [ ! -x "$QF" ]; then
  missing "qpuforge binary missing or not executable: $QF"
fi
if [ ! -d "$QSRC" ]; then
  missing "qpuforge source dir missing: $QSRC"
fi
CHIP="$QSRC/designs/alpha1-v11/alpha1_v11.json"
if [ ! -f "$CHIP" ]; then
  missing "qpuforge chip missing: $CHIP"
fi

mkdir -p "$WORK"
fails=0

pass() { echo "PASS  $1"; }
fail() { echo "FAIL  $1"; fails=$((fails + 1)); }

# $1 name, $2 exit code. 0 is pass.
expect_zero() {
  if [ "$2" -eq 0 ]; then
    pass "$1"
  else
    fail "$1 (exit $2)"
  fi
}

# $1 name, $2 wanted exit code, $3 actual exit code.
expect_code() {
  if [ "$3" -eq "$2" ]; then
    pass "$1"
  else
    fail "$1 (exit $3, wanted $2)"
  fi
}

set +e
"$AF" search Cu Au --quick --materials --out "$WORK/af" >"$WORK/atomforge.log" 2>&1
af_rc=$?
set -e
expect_zero "atomforge search Cu Au --quick --materials exits 0" "$af_rc"

SIDECAR="$WORK/af/materials-contract-CuAu.json"
if [ -s "$SIDECAR" ]; then
  pass "atomforge wrote $SIDECAR"
else
  fail "atomforge wrote $SIDECAR"
fi

set +e
grep -q '"schema": "forge.materials.v0"' "$SIDECAR"
schema_file_rc=$?
set -e
expect_zero "the sidecar says forge.materials.v0" "$schema_file_rc"

set +e
"$QF" analyze "$CHIP" --materials "$SIDECAR" >"$WORK/analyze.log" 2>&1
an_rc=$?
set -e
expect_zero "qpuforge analyze --materials <atomforge sidecar> exits 0" "$an_rc"

# qpuforge prints this from the schema it parsed (print_materials), not from atomforge's file.
# The trailing space keeps forge.materials.v0-broken from matching.
set +e
grep -F -q -- "materials sidecar ${SIDECAR}: forge.materials.v0 " "$WORK/analyze.log"
reader_rc=$?
set -e
expect_zero "qpuforge reports reading a forge.materials.v0 sidecar" "$reader_rc"

for q in Q_dielectric loss_tangent junction_gap_ueV; do
  set +e
  grep -Eq "^  skipped +${q} +placeholder" "$WORK/analyze.log"
  skip_rc=$?
  set -e
  expect_zero "qpuforge skips $q as a placeholder" "$skip_rc"
done

set +e
grep -Eq '^  applied ' "$WORK/analyze.log"
applied_rc=$?
set -e
expect_code "qpuforge applies nothing from a placeholder sidecar" 1 "$applied_rc"

set +e
grep -q 'error:' "$WORK/analyze.log"
error_rc=$?
set -e
expect_code "qpuforge reports no error" 1 "$error_rc"

# The command is in the source when the CLI defines cmd_materials. The pinned reader has it.
# Do not skip just because `qpuforge materials --help` fails.
cli="$QSRC/src/qpuforge.cpp"
has_apply=1
if [ -f "$cli" ]; then
  set +e
  grep -q 'cmd_materials' "$cli"
  has_apply=$?
  set -e
  if [ "$has_apply" -gt 1 ]; then
    echo "could not read $cli (grep exit $has_apply)" >&2
    exit 2
  fi
fi

if [ "$has_apply" -eq 0 ]; then
  set +e
  "$QF" materials apply "$CHIP" "$SIDECAR" --out "$WORK/chip-applied.json" >"$WORK/apply.log" 2>&1
  apply_rc=$?
  set -e
  expect_zero "qpuforge materials apply --out exits 0" "$apply_rc"
  if [ -f "$SIDECAR" ]; then
    sha=$(sha256sum "$SIDECAR" | cut -d' ' -f1)
    set +e
    grep -F -q -- "\"sidecar_sha256\": \"$sha\"" "$WORK/chip-applied.json"
    sha_rc=$?
    set -e
    expect_zero "materials_source records the sidecar SHA-256 ($sha)" "$sha_rc"
  else
    fail "materials_source records the sidecar SHA-256 (sidecar missing)"
  fi
else
  echo "SKIP  qpuforge materials apply (not in this qpuforge source)"
fi

echo "--- qpuforge analyze output (materials lines)"
set +e
grep -E '^(materials sidecar|  (applied|skipped) )' "$WORK/analyze.log"
show_rc=$?
set -e
if [ "$show_rc" -ne 0 ] && [ -f "$WORK/analyze.log" ]; then
  cat "$WORK/analyze.log"
fi

if [ "$fails" -ne 0 ]; then
  echo "$fails check(s) failed"
  exit 1
fi
echo "all cross-repo checks passed"
