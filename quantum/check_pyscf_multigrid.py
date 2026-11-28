#!/usr/bin/env python3
"""Recorded check of the pyscf backend's --multigrid option: same energy as the standard integrator, and the speed.

Runs the worker's SCF (worker.PySCF.scf, full k-mesh, no symmetry reduction) with PySCF's standard FFT integrator and
with the multigrid one, on
  - B2 NiAl (orthogonal 2-atom cell, a = 2.887 A, Ni with the 18-electron GTH potential), at the 400 Ha cutoff used by
    the Ni-Al study and at PySCF's default cutoff (estimated from the basis);
  - fcc Ni (spin-polarised), in the 1-atom primitive cell (non-orthogonal) and in the 4-atom cubic cell, at 400 Ha.
gth-szv-molopt-sr basis, 2x2x2 k-points, Fermi smearing 0.005 Ha, conv_tol 1e-8.

    python3 quantum/check_pyscf_multigrid.py [--threads 4] > results/pyscf_multigrid_check.txt
"""
import argparse
import os
import platform
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import worker  # noqa: E402


def provenance():
    """First line of the record: UTC date, the command and the atomforge commit ("with local changes" when quantum/
    differs from it)."""
    import datetime
    import shlex
    import subprocess
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        rev = subprocess.run(["git", "-C", here, "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                             check=True).stdout.strip()
        if subprocess.run(["git", "-C", here, "diff", "--quiet", "HEAD", "--", "."]).returncode != 0:
            rev += " with local changes in quantum/"
    except (OSError, subprocess.CalledProcessError):
        rev = "unknown (not a git checkout)"
    cmd = " ".join(shlex.quote(a) for a in [os.path.basename(sys.executable), os.path.relpath(sys.argv[0])] + sys.argv[1:])
    return "# Date: %s. Command: %s. atomforge commit %s." % (
        datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%MZ"), cmd, rev)


def scf(cell, pos, sym, cut, multigrid, polarised, threads):
    args = ["pyscf", "--basis", "gth-szv-molopt-sr", "--kpts", "2,2,2", "--smearing", "0.005", "--conv-tol", "1e-8",
            "--threads", str(threads)]
    if cut is not None:
        args += ["--ke-cutoff", str(cut)]
    if multigrid:
        args += ["--multigrid"]
    if polarised:
        args += ["--spin-polarised"]
    model = worker.PySCF(worker.build_parser().parse_args(args))
    t0 = time.time()
    _, info = model.scf(cell, pos, sym)
    return info, time.time() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--threads", type=int, default=4)
    o = ap.parse_args()
    import numpy
    import pyscf
    print(provenance())
    print("# pyscf %s, numpy %s, Python %s, %d threads, %d cores (%s)." % (
        pyscf.__version__, numpy.__version__, platform.python_version(), o.threads, os.cpu_count(), platform.processor() or "cpu"))
    print("# Free energy F in Hartree (per cell); wall time of one SCF, in seconds.")
    b = 2.887
    h = 3.524 / 2
    a = 3.524
    cases = [
        ("B2 NiAl, 400 Ha", ([[b, 0, 0], [0, b, 0], [0, 0, b]], [[0, 0, 0], [b / 2, b / 2, b / 2]], ["Ni", "Al"]), 400, False),
        ("B2 NiAl, default cutoff", ([[b, 0, 0], [0, b, 0], [0, 0, b]], [[0, 0, 0], [b / 2, b / 2, b / 2]], ["Ni", "Al"]), None, False),
        ("fcc Ni, 1-atom primitive cell, 400 Ha", ([[0, h, h], [h, 0, h], [h, h, 0]], [[0, 0, 0]], ["Ni"]), 400, True),
        ("fcc Ni, 4-atom cubic cell, 400 Ha", ([[a, 0, 0], [0, a, 0], [0, 0, a]],
                                               [[0, 0, 0], [0, h, h], [h, 0, h], [h, h, 0]], ["Ni"] * 4), 400, True),
    ]
    print("%-40s %10s | %18s %8s | %18s %8s | %9s %8s" % ("case", "mesh", "F standard", "t (s)", "F multigrid", "t (s)",
                                                         "|dF| Ha", "speed-up"))
    for name, (cell, pos, sym), cut, pol in cases:
        std, ts = scf(cell, pos, sym, cut, False, pol, o.threads)
        mg, tm = scf(cell, pos, sym, cut, True, pol, o.threads)
        print("%-40s %10s | %18.10f %8.1f | %18.10f %8.1f | %9.1e %8.1f" % (
            name, "x".join(str(m) for m in std["mesh"]), std["f"], ts, mg["f"], tm, abs(std["f"] - mg["f"]), ts / tm), flush=True)


if __name__ == "__main__":
    main()
