#!/usr/bin/env python3
"""Checks of the k-point block options added in #71 (post-merge QA follow-ups).

    python3 tests/check_multigrid_kblock.py

1. quantum/check_pyscf_multigrid_kblock.py rejects --block 0, negative values and a block of the whole mesh (216
   k-points) with argparse's error and exit 2, before any SCF runs; its default --block is accepted.
2. quantum/worker.py pyscf rejects --multigrid-k-block N (N > 0) without --multigrid, as it rejects a negative N:
   exit 2 and an error reply on the protocol stream. With --multigrid, or with N = 0, it starts.
3. blocks_used() of tests/check_nial_results.py has an upper bound on the number of calls it accepts.

Needs only Python, except part 2, which needs the pyscf module: without it the worker exits 77 before it checks its
options, and part 2 is left out.
"""
import importlib.util
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CHECK = os.path.join(ROOT, "quantum", "check_pyscf_multigrid_kblock.py")
WORKER = os.path.join(ROOT, "quantum", "worker.py")
failures = []


def fail(msg):
    failures.append(msg)
    print("FAIL " + msg)


def run(args, stdin=""):
    out = subprocess.run([sys.executable] + args, input=stdin, capture_output=True, text=True, timeout=120)
    return out.returncode, out.stdout, out.stderr


def check_block_option():
    for value, message in (("0", "--block must be a positive number of k-points, got 0"),
                           ("-3", "--block must be a positive number of k-points, got -3"),
                           ("216", "--block must be fewer than the 216 k-points of the mesh, got 216")):
        code, stdout, stderr = run([CHECK, "--block", value])
        if code != 2 or message not in stderr or "Traceback" in stderr or stdout:
            fail("--block %s: exit %d, stdout %r, stderr %r" % (value, code, stdout, stderr))
        else:
            print("ok   --block %s rejected: exit 2, %s" % (value, stderr.strip().splitlines()[-1]))
    code, stdout, stderr = run([CHECK, "--help"])
    if code != 0 or "--block" not in stdout:
        fail("--help: exit %d" % code)
    else:
        print("ok   --help still exits 0")


def have_pyscf():
    return importlib.util.find_spec("pyscf") is not None


def check_worker_dependency():
    if not have_pyscf():
        print("--   worker checks left out: the pyscf module is not installed")
        return
    request = '{"id": 1, "op": "quit"}\n'
    rejected = [
        (["--multigrid-k-block", "4"], "--multigrid-k-block needs --multigrid"),
        (["--multigrid", "--multigrid-k-block", "-1"], "--multigrid-k-block must not be negative"),
    ]
    for opts, message in rejected:
        code, stdout, stderr = run([WORKER, "pyscf"] + opts, request)
        if code != 2 or message not in stdout or message not in stderr:
            fail("worker %s: exit %d, stdout %r, stderr %r" % (" ".join(opts), code, stdout, stderr))
        else:
            print("ok   worker %s rejected: exit 2" % " ".join(opts))
    accepted = [
        ["--multigrid", "--multigrid-k-block", "4"],
        ["--multigrid-k-block", "0"],
        ["--multigrid"],
        [],
    ]
    for opts in accepted:
        code, stdout, stderr = run([WORKER, "pyscf"] + opts, "")
        if code != 0 or "needs --multigrid" in stderr:
            fail("worker %s: exit %d, stderr %r" % (" ".join(opts), code, stderr))
        else:
            print("ok   worker %s accepted" % (" ".join(opts) or "(no options)"))


def check_blocks_bound():
    sys.path.insert(0, os.path.join(ROOT, "tests"))
    spec = importlib.util.spec_from_file_location("check_nial_results", os.path.join(ROOT, "tests", "check_nial_results.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    # (calls, nk, block, cycles, expected). The first four are the counts of nial_results_scf on pyscf 2.15.1:
    # cycles + 2 densities, each in ceil(nk / size) calls.
    cases = [
        ([3, 3, 2] * 9, 8, 3, 7, True),    # Ni, spin-polarised, in blocks of 3
        ([8] * 5, 8, 256, 3, True),        # Al, unblocked
        ([8] * 10, 8, 256, 8, True),       # NiAl, unblocked
        ([3, 3, 2] * 10, 8, 3, 8, True),   # NiAl in blocks of 3
        ([8] * 8, 8, 256, 8, True),        # cycles densities: the lower bound
        ([8] * 7, 8, 256, 8, False),       # fewer calls than cycles densities
        ([8] * 11, 8, 256, 8, False),      # one density more than cycles + 2
        ([8] * 20, 8, 256, 8, False),      # every call counted twice
        ([3, 3, 2] * 11, 8, 3, 8, False),  # blocked, one density more than cycles + 2
        ([3, 3, 2] * 20, 8, 3, 8, False),  # blocked, every call counted twice
        ([4] * 10, 8, 3, 8, False),        # a call with more than 3 k-points
        ([], 8, 3, 8, False),             # no call at all
    ]
    for calls, nk, block, cycles, expected in cases:
        got = bool(mod.blocks_used(calls, nk, block, cycles))
        if got != expected:
            fail("blocks_used(%d calls of at most %d, nk=%d, block=%d, cycles=%d) = %s, expected %s"
                 % (len(calls), max(calls, default=0), nk, block, cycles, got, expected))
    if not any(f.startswith("blocks_used") for f in failures):
        print("ok   blocks_used: %d cases" % len(cases))


def main():
    check_block_option()
    check_worker_dependency()
    check_blocks_bound()
    if failures:
        print("%d check(s) failed" % len(failures), file=sys.stderr)
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
