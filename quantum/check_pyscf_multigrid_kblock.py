#!/usr/bin/env python3
"""Recorded check of the pyscf backend's --multigrid-k-block option: the same energy from less memory.

PySCF's multigrid integrator builds the density from the density matrices of every k-point of the mesh at once, in the
primitive Gaussians of each grid level, and unfolds a symmetry-reduced mesh to do so. Its memory therefore grows with
the number of k-points of the full mesh: the 4-atom fcc Ni cell with DZVP on 12x12x12 was killed at 14 GB. With
--multigrid-k-block N the worker builds the density from blocks of at most N k-points and adds them up.

Runs the SCF of the Ni-Al study (run() of quantum/nial_pyscf_convergence.py: symmetry-reduced mesh, 400 Ha, smearing
0.005 Ha, conv_tol 1e-8) once with the whole mesh and once in blocks, each in a process of its own so that its peak
resident memory can be read, on
  - B2 NiAl, DZVP, 6x6x6 (216 k-points), spin-restricted;
  - fcc Ni in its 4-atom cubic cell, DZVP, 6x6x6 (216 k-points), spin-polarised.
Both energies are also in the study's cache, computed with the whole mesh on another day; the last column compares.

    python3 quantum/check_pyscf_multigrid_kblock.py [--threads 4] [--block 54] > results/pyscf_multigrid_kblock_check.txt
"""
import argparse
import json
import os
import platform
import resource
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import provenance  # noqa: E402

CASES = [("B2 NiAl", "NiAl", False), ("fcc Ni, 4-atom cubic cell", "Ni", True)]
K, SIGMA = 6, 0.005


def child(system, polarised, block, threads):
    import nial_pyscf_convergence as study
    study.K_BLOCK = block
    info = study.run(system, study.DZVP, K, SIGMA, study.CUT, polarised, threads)
    info["maxrss_kb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print("RESULT " + json.dumps(info))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--block", type=int, default=54, help="k-points per block in the blocked run (216 = 4 x 54)")
    ap.add_argument("--child", nargs=3, metavar=("SYSTEM", "POLARISED", "BLOCK"), help=argparse.SUPPRESS)
    o = ap.parse_args()
    # --child is this script's own whole-mesh run, which passes BLOCK 0; --block is the blocked run's block size.
    if not o.child and o.block < 1:
        ap.error("--block must be a positive number of k-points, got %d" % o.block)
    # A block that holds the whole mesh is no block: the "blocked" run would repeat the whole-mesh run.
    if not o.child and o.block >= K ** 3:
        ap.error("--block must be fewer than the %d k-points of the mesh, got %d" % (K ** 3, o.block))
    if o.child:
        child(o.child[0], o.child[1] == "1", int(o.child[2]), o.threads)
        return
    import numpy
    import pyscf
    import nial_pyscf_convergence as study
    cache = {}
    path = os.path.join(os.path.dirname(HERE), "results", "NiAl_pyscf_convergence.json")
    if os.path.exists(path):
        with open(path) as f:
            cache = json.load(f)
    print(provenance.header())
    print("# pyscf %s, numpy %s, Python %s, %d threads." % (pyscf.__version__, numpy.__version__, platform.python_version(), o.threads))
    print("# DZVP, %dx%dx%d (%d k-points), %g Ha cutoff, smearing %g Ha, multigrid, symmetry-reduced mesh." % (K, K, K, K ** 3, study.CUT, SIGMA))
    print("# E0 = (E + F)/2 in Hartree per cell. Peak: the largest resident memory of the process, in GB. t: wall time of the SCF, s.")
    print("%-26s %6s | %18s %6s %5s %6s | %18s %6s %5s %6s | %9s %9s" % (
        "case", "blocks", "E0 whole mesh", "peak", "cyc", "t", "E0 in blocks", "peak", "cyc", "t", "|dE0| Ha", "|E0-cache|"))
    for label, system, polarised in CASES:
        res = []
        for block in (0, o.block):
            out = subprocess.run([sys.executable, os.path.abspath(__file__), "--threads", str(o.threads), "--child", system,
                                  "1" if polarised else "0", str(block)], capture_output=True, text=True)
            line = [x for x in out.stdout.splitlines() if x.startswith("RESULT ")]
            if out.returncode != 0 or not line:
                sys.stderr.write(out.stderr)
                raise SystemExit("%s, block %d: the SCF process failed (exit %d)" % (label, block, out.returncode))
            res.append(json.loads(line[0][7:]))
        whole, blocked = res
        stored = cache.get(study.key(system, study.DZVP, K, SIGMA, study.CUT, polarised))
        vs_cache = "%9.1e" % abs(blocked["e_zero"] - stored["e_zero"]) if stored and "e_zero" in stored else "%9s" % "-"
        print("%-26s %6d | %18.10f %6.2f %5d %6.0f | %18.10f %6.2f %5d %6.0f | %9.1e %s" % (
            label, -(-K ** 3 // o.block), whole["e_zero"], whole["maxrss_kb"] / 1e6, whole["cycles"], whole["wall"],
            blocked["e_zero"], blocked["maxrss_kb"] / 1e6, blocked["cycles"], blocked["wall"],
            abs(blocked["e_zero"] - whole["e_zero"]), vs_cache), flush=True)


if __name__ == "__main__":
    main()
