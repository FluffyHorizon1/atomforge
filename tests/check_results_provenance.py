#!/usr/bin/env python3
"""Fail if a results record has no provenance (#51).

A record is a ``results/*.txt`` or ``results/*.json`` file in that directory
only (not a file under a subdirectory). It passes when both are true:

1. The file contains a date, a command, a commit and a host. The recording
   header from ``quantum/provenance.py`` is the form this looks for
   (``Date:``, ``Command:``, the word ``commit``, ``Host:``). A line that
   starts with ``$ `` counts as the command, and ``N cores`` counts as the
   host, because several hand-written headers use those instead of the words.
2. ``results/PROVENANCE.md`` names the file.

Exceptions are ``ALLOW_HEADER`` below. An allow-listed file still has to be
named in ``PROVENANCE.md``. The list is the historical records whose unedited
bytes do not carry all four fields; a new record does not belong on it.

    python3 tests/check_results_provenance.py
    python3 tests/check_results_provenance.py --self-test
"""
import os
import re
import sys
import tempfile

# Filename -> why the unedited bytes are missing at least one of the four fields.
# Each of these is named in results/PROVENANCE.md. Do not add a file to hide a
# new record.
ALLOW_HEADER = {
    "CuAg_run.txt": "search log; no date, command, commit or host; PROVENANCE.md records the reconstructed command and build",
    "CuAu_run.txt": "search log; no date, command, commit or host; PROVENANCE.md records the reconstructed command and build",
    "NiAl_run.txt": "search log; no date, command, commit or host; PROVENANCE.md records the reconstructed command and build",
    "NiAl_pyscf_convergence.json": "SCF cache; the sibling .txt carries the provenance.py header",
    "pyscf_bridge_fd_log.txt": "command and core count only; no date or commit in the file",
    "pyscf_multigrid_check.txt": "versions and core count; PROVENANCE.md records the missing date, command and commit",
    "pyscf_probe_log.txt": "output of quantum/pyscf_dft_probe.py, older than quantum/worker.py; no date, command, commit or host",
}

DATE = re.compile(r"\bDate\s*:|\b20\d{2}-\d{2}-\d{2}")
COMMAND_WORD = re.compile(r"\bCommand\s*:")
COMMAND_LINE = re.compile(r"^\$ ", re.MULTILINE)
COMMIT = re.compile(r"\bcommit\b")
HOST = re.compile(r"\bHost\s*:|\d+ cores\b")


def fields(text):
    return {
        "date": bool(DATE.search(text)),
        "command": bool(COMMAND_WORD.search(text) or COMMAND_LINE.search(text)),
        "commit": bool(COMMIT.search(text)),
        "host": bool(HOST.search(text)),
    }


def records(results_dir):
    names = []
    for name in sorted(os.listdir(results_dir)):
        path = os.path.join(results_dir, name)
        if os.path.isfile(path) and name.endswith((".txt", ".json")):
            names.append(name)
    return names


def check(results_dir, provenance_text):
    """Return a list of error strings. Empty means the tree passes."""
    errors = []
    for name in records(results_dir):
        if name not in provenance_text:
            errors.append("%s is not named in PROVENANCE.md" % name)
        if name in ALLOW_HEADER:
            continue
        text = open(os.path.join(results_dir, name), encoding="utf-8", errors="replace").read()
        missing = [label for label, ok in fields(text).items() if not ok]
        if missing:
            errors.append("%s lacks %s" % (name, ", ".join(missing)))
    return errors


def repo_root():
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def self_test():
    with tempfile.TemporaryDirectory() as tmp:
        os.makedirs(os.path.join(tmp, "results"))
        good = os.path.join(tmp, "results", "good.txt")
        with open(good, "w", encoding="utf-8") as handle:
            handle.write("# Date: 2026-01-01T00:00Z. Command: python3 x.py. atomforge commit abcdef0.\n# Host: 4 cores.\n")
        bare = os.path.join(tmp, "results", "bare.txt")
        with open(bare, "w", encoding="utf-8") as handle:
            handle.write("just a log\n")
        listed = os.path.join(tmp, "results", "listed.txt")
        with open(listed, "w", encoding="utf-8") as handle:
            handle.write("no header, but allow-listed\n")
        provenance = "good.txt is described here. listed.txt is described here.\n"
        saved = dict(ALLOW_HEADER)
        try:
            ALLOW_HEADER.clear()
            ALLOW_HEADER["listed.txt"] = "fixture"
            errors = check(os.path.join(tmp, "results"), provenance)
        finally:
            ALLOW_HEADER.clear()
            ALLOW_HEADER.update(saved)
    expected_bits = ["bare.txt is not named", "bare.txt lacks"]
    failures = []
    blob = "\n".join(errors)
    for bit in expected_bits:
        if bit not in blob:
            failures.append("missing error %r in %r" % (bit, errors))
    if any("good.txt" in item or "listed.txt" in item for item in errors):
        failures.append("a valid or allow-listed file failed: %r" % errors)
    if failures:
        print("self-test failed:\n  " + "\n  ".join(failures), file=sys.stderr)
        return 1
    print("self-test passed")
    return 0


def main(argv):
    if len(argv) == 2 and argv[1] == "--self-test":
        return self_test()
    if len(argv) != 1:
        print("usage: check_results_provenance.py [--self-test]", file=sys.stderr)
        return 2
    if self_test() != 0:
        return 1
    root = repo_root()
    results_dir = os.path.join(root, "results")
    provenance_path = os.path.join(results_dir, "PROVENANCE.md")
    with open(provenance_path, encoding="utf-8") as handle:
        provenance = handle.read()
    errors = check(results_dir, provenance)
    if errors:
        print("provenance check failed:", file=sys.stderr)
        for item in errors:
            print("  " + item, file=sys.stderr)
        return 1
    print("provenance check passed (%d records)" % len(records(results_dir)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
