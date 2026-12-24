#!/usr/bin/env python3
"""Fail if CTest skipped a test outside the allow-list (#52).

The gcc, clang, werror and asan jobs run plain ``ctest``. Several tests use
``SKIP_RETURN_CODE 77``, and CTest reports a skip as success. A missing
``python3`` would then leave those jobs green.

Allowed skips, and only these, are the optional backends the main jobs do not
install:

    external_pyscf, external_mace, nial_results_table, nial_results_scf

Anything else that comes out skipped fails the process. ``--self-test`` checks
that policy on three small JUnit fixtures and does not read a results file.

    python3 tests/check_ctest_skips.py ctest-junit.xml
    python3 tests/check_ctest_skips.py --self-test
"""
import sys
import xml.etree.ElementTree as ET

# Issue #52. Do not add a name here because a job happened to skip it.
ALLOW = frozenset({
    "external_pyscf",
    "external_mace",
    "nial_results_table",
    "nial_results_scf",
})


def skipped_names(junit_xml):
    """Test names CTest marked skipped in a ``--output-junit`` document."""
    root = ET.fromstring(junit_xml)
    found = []
    for case in root.iter("testcase"):
        status = (case.get("status") or "").lower()
        has_skipped = any(child.tag == "skipped" for child in case)
        if status == "skipped" or has_skipped:
            name = case.get("name") or ""
            found.append(name)
    return found


def unexpected(names):
    return sorted(name for name in names if name not in ALLOW)


def main(argv):
    if len(argv) == 2 and argv[1] == "--self-test":
        return self_test()
    if len(argv) != 2:
        print("usage: check_ctest_skips.py ctest-junit.xml | --self-test", file=sys.stderr)
        return 2
    with open(argv[1], encoding="utf-8") as handle:
        names = skipped_names(handle.read())
    bad = unexpected(names)
    allowed = sorted(name for name in names if name in ALLOW)
    if allowed:
        print("allowed skips: " + ", ".join(allowed))
    if bad:
        print("unexpected skips (not in the #52 allow-list): " + ", ".join(bad), file=sys.stderr)
        return 1
    print("no unexpected skips")
    return 0


def self_test():
    """An allow-listed skip passes. A skip of ``external`` fails. A passing test passes."""
    only_backend = """<?xml version="1.0" encoding="UTF-8"?>
<testsuite tests="1" skipped="1">
  <testcase name="external_pyscf" classname="external_pyscf" time="0.01" status="skipped">
    <skipped message="SKIP_RETURN_CODE"/>
  </testcase>
</testsuite>
"""
    unexpected_lj = """<?xml version="1.0" encoding="UTF-8"?>
<testsuite tests="2" skipped="1">
  <testcase name="lj" classname="lj" time="0.01" status="run"/>
  <testcase name="external" classname="external" time="0.02">
    <skipped/>
  </testcase>
</testsuite>
"""
    # status="run" with no skipped child is a pass, even if the suite lies.
    clean = """<?xml version="1.0" encoding="UTF-8"?>
<testsuite tests="1">
  <testcase name="forces" classname="forces" time="0.1" status="run"/>
</testsuite>
"""
    failures = []
    if unexpected(skipped_names(only_backend)):
        failures.append("allow-listed external_pyscf was reported as unexpected")
    if unexpected(skipped_names(unexpected_lj)) != ["external"]:
        failures.append("a skipped external test was not reported: %r" % unexpected(skipped_names(unexpected_lj)))
    if unexpected(skipped_names(clean)):
        failures.append("a passing test was reported as skipped")
    if set(skipped_names(only_backend)) != {"external_pyscf"}:
        failures.append("did not read the skipped test name")
    if failures:
        print("self-test failed:\n  " + "\n  ".join(failures), file=sys.stderr)
        return 1
    print("self-test passed: allow-listed skip accepted, other skip rejected")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
