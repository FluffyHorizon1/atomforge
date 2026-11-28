#!/usr/bin/env python3
"""Recorded check: spin-restricted smeared SCF with an odd electron count over the k-mesh computes a charged cell.

fcc Al (1-atom primitive cell, a = 4.05 A, gth-szv, GTH-PBE, PBE, Fermi smearing 0.01 Ha: the settings of
quantum/pyscf_dft_probe.py). With 3 valence electrons per cell, a 3x3x3 mesh has 81 electrons in all, an odd number.
PySCF's KRKS with smearing then fills orbitals as if there were 82 and does not say so. The script prints the electron
count per cell, tr(D S) averaged over the k-points, and the energies, for KRKS and KUKS on 2x2x2 (even total) and
3x3x3 (odd total), and shows that quantum/worker.py refuses the restricted 3x3x3 case.

    python3 quantum/check_pyscf_odd_electrons.py > results/pyscf_odd_electron_check.txt
"""
import os
import platform
import sys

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


def run(k, unrestricted):
    import numpy as np
    from pyscf import lib
    from pyscf.pbc import gto, dft
    from pyscf.pbc.scf.addons import smearing_
    lib.num_threads(2)
    h = 4.05 / 2
    cell = gto.Cell()
    cell.atom = "Al 0 0 0"
    cell.a = [[0, h, h], [h, 0, h], [h, h, 0]]
    cell.unit = "A"
    cell.basis = "gth-szv"
    cell.pseudo = "gth-pbe"
    cell.verbose = 0
    cell.build()
    kpts = cell.make_kpts([k, k, k])
    if unrestricted:
        cell.spin = (cell.nelectron * len(kpts)) % 2      # what worker.py does for --spin-polarised
        mf = dft.KUKS(cell, kpts)
    else:
        mf = dft.KRKS(cell, kpts)
    mf = smearing_(mf.set(xc="pbe", conv_tol=1e-9), sigma=0.01, method="fermi")
    e = mf.kernel()
    dm = np.asarray(mf.make_rdm1())
    s = np.asarray(mf.get_ovlp())
    if dm.ndim == 4:
        dm = dm[0] + dm[1]
    nel = sum(np.einsum("ij,ji->", dm[i], s[i]).real for i in range(len(kpts))) / len(kpts)
    return nel, float(e), float(mf.e_free), bool(mf.converged)


def main():
    import numpy
    import pyscf
    print(provenance())
    print("# pyscf %s, numpy %s, Python %s, 2 threads." % (pyscf.__version__, numpy.__version__, platform.python_version()))
    print("# fcc Al, 1-atom cell, a = 4.05 A, gth-szv, PBE, Fermi smearing 0.01 Ha. Energies in Hartree per cell.")
    print("%-6s %-5s %-8s %14s %16s %16s %s" % ("mesh", "e/cell", "SCF", "electrons/cell", "E", "F", "converged"))
    for k in (2, 3):
        for u in (False, True):
            nel, e, f, ok = run(k, u)
            print("%-6s %-5s %-8s %14.6f %16.8f %16.8f %s" % ("%dx%dx%d" % (k, k, k), "3", "KUKS" if u else "KRKS", nel, e, f, ok),
                  flush=True)
    o = worker.build_parser().parse_args(["pyscf", "--basis", "gth-szv", "--kpts", "3,3,3", "--threads", "2"])
    h = 4.05 / 2
    try:
        worker.PySCF(o).scf([[0, h, h], [h, 0, h], [h, h, 0]], [[0, 0, 0]], ["Al"])
        print("worker.py, restricted, 3x3x3: no refusal (unexpected)")
    except RuntimeError as e:
        print("worker.py, restricted, 3x3x3: refused: %s" % e)


if __name__ == "__main__":
    main()
