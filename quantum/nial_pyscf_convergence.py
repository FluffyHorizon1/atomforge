#!/usr/bin/env python3
"""Convergence study: formation energies of B2 NiAl and L1_2 Ni3Al with the pyscf backend of quantum/worker.py.

Periodic Kohn-Sham DFT, PBE, GTH pseudopotentials (Ni q18, Al q3), Gaussian basis, Fermi smearing. Three total energies
per setting, at the experimental lattice constants (the energy-volume sets 8-eos* scale them by 0.98 to 1.02):

    fcc Ni   a = 3.524 A, 4-atom cubic cell, spin-polarised (KUKS)
    fcc Al   a = 4.050 A, 4-atom cubic cell, spin-restricted
    B2 NiAl  a = 2.887 A, 2-atom cubic cell, spin-restricted (one setting is repeated spin-polarised)
    L1_2 Ni3Al  a = 3.572 A, 4-atom cubic cell with Al at the corner, spin-polarised (sets 9-ni3al* and 8-eos-ni3al*)

    E_f = E(NiAl)/2 - E(Ni)/8 - E(Al)/8,  E_f = E(Ni3Al)/4 - 3 E(Ni)/16 - E(Al)/16      eV per atom

The fcc elements are computed in the cubic cell, not the 1-atom primitive one, because PySCF's multigrid integrator is
much slower in a non-orthogonal cell: 6.5 times slower than the standard integrator for the 1-atom fcc Ni cell, and
3.9 times faster for the 4-atom cubic one (results/pyscf_multigrid_check.txt). The same k-mesh "k" is therefore a denser
sampling for the larger fcc cells than for B2 NiAl; each energy has to converge on its own.

Every SCF is the worker's (worker.PySCF.scf with --multigrid), but run on the symmetry-reduced k-mesh, which the bridge
itself does not use: PySCF has no forces or stress there. The wall times here are therefore those of energies only, not
the cost of an evaluation through the bridge (for that see quantum/run_nial_pyscf_bridge_cost.sh). quantum/worker.py
refuses a spin-restricted run whose electron count over the k-mesh is odd (Al has 3 valence electrons, NiAl 21), so the
meshes here are even.

    python3 quantum/nial_pyscf_convergence.py --cache results/NiAl_pyscf_convergence.json [--threads 4] [--set NAME ...]

Every finished SCF is stored in the cache file at once, so an interrupted run continues where it stopped. The table is
printed from the cache; --table prints it without computing anything. Each entry records the worker settings ("name"),
the lattice constant of its cell ("a"; entries made before that field existed were all computed at the experimental
lattice constants below, which have not changed) and the wall time ("wall"). An entry whose "a" does not match the
cell asked for is an error, not a cache hit.
"""
import argparse
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import provenance  # noqa: E402
import worker  # noqa: E402

# Measured lattice constants (A): fcc Ni 3.5238 and fcc Al 4.0494 (Swanson and Tatge, NBS Circular 539, vol. 1, 1953;
# the values of `atomforge validate` are used), B2 NiAl 2.887 at 50 at.% Ni (Taylor and Doyle, J. Appl. Cryst. 5, 201,
# 1972), L1_2 Ni3Al 3.572 (stoichiometric, room temperature: Halevy et al., Joint 20th AIRAPT-43rd EHPRG Conference,
# Karlsruhe 2005, paper T12-O070; Raju et al., J. Appl. Phys. 129, 225101, 2021).
A_NI, A_AL, A_B2, A_L12 = 3.524, 4.050, 2.887, 3.572


def structures(scale=1.0):
    """The cells at the experimental lattice constants times `scale`."""
    def cubic4(a, els):   # conventional cubic cell of the fcc lattice: corner, then the three face centres
        return ([[a, 0, 0], [0, a, 0], [0, 0, a]], [[0, 0, 0], [0, a / 2, a / 2], [a / 2, 0, a / 2], [a / 2, a / 2, 0]], els)
    b = A_B2 * scale
    return {
        "Ni": cubic4(A_NI * scale, ["Ni"] * 4),
        "Al": cubic4(A_AL * scale, ["Al"] * 4),
        "NiAl": ([[b, 0, 0], [0, b, 0], [0, 0, b]], [[0, 0, 0], [b / 2, b / 2, b / 2]], ["Ni", "Al"]),
        "Ni3Al": cubic4(A_L12 * scale, ["Al", "Ni", "Ni", "Ni"]),
    }


# formation energy per atom = E(compound cell) * c - E(Ni cell) * n - E(Al cell) * m  (cells as in structures())
FORMATION = {"NiAl": (1 / 2, 1 / 8, 1 / 8), "Ni3Al": (1 / 4, 3 / 16, 1 / 16)}
POLARISED = {"Ni": True, "Al": False, "NiAl": False, "Ni3Al": True}


# name -> list of (basis, k, sigma in Hartree, ke_cutoff in Hartree or None). The sets are sized for a 4-core machine.
SZV, DZVP, TZVP, TZV2P = "gth-szv-molopt-sr", "gth-dzvp-molopt-sr", "TZVP-MOLOPT-SR-GTH", "TZV2P-MOLOPT-SR-GTH"
CUT = 400.0     # Hartree; the cutoff sets (1-cutoff, 1-cutoff-basis, 9-ni3al-magnetic-cutoff) measure the error of this choice
BASE = (DZVP, 4, 0.005, CUT)
# The multigrid density is built from blocks of at most this many k-points (worker.py --multigrid-k-block): PySCF holds
# density matrices in primitive Gaussians for all k-points of the full mesh at once, about 10 MB per k-point for the
# 4-atom spin-polarised Ni cell with DZVP, so its 12x12x12 mesh did not fit in 14 GB. The blocks add up to the same
# density (results/pyscf_multigrid_kblock_check.txt). A mesh of up to 256 k-points is one block.
K_BLOCK = 256
# The cutoff rows behind the cutoff term of each error bar: (basis, k, sigma, the cutoffs above CUT that were run).
CUTOFF_ROWS = {"NiAl": [(DZVP, 6, 0.005, (800.0, 1200.0)), (TZV2P, 6, 0.005, (800.0,))],
               "Ni3Al": [(DZVP, 6, 0.0025, (800.0, 1200.0))]}
SETS = {
    "1-cutoff": [(SZV, 2, 0.005, c) for c in (200.0, 400.0, 800.0, None)],
    "1-cutoff-basis": [(b, k, s, c) for b, k, s, higher in CUTOFF_ROWS["NiAl"] for c in (CUT,) + higher],
    "2-smearing": [(SZV, 4, s, CUT) for s in (0.01, 0.005, 0.0025)],
    "3-kpoints-szv": [(SZV, k, 0.005, CUT) for k in (2, 4, 6, 8, 10)],
    "4-kpoints-dzvp": [(DZVP, k, 0.005, CUT) for k in (2, 4, 6, 8, 10, 12, 14)],
    "5-kpoints-tzvp": [(TZVP, k, 0.005, CUT) for k in (4, 6, 8)],
    "6-basis": [(b, 6, 0.005, CUT) for b in (SZV, DZVP, TZVP, TZV2P)],
    "7-smearing-dzvp": [(DZVP, 8, s, CUT) for s in (0.005, 0.0025)],
}
# L1_2 Ni3Al (spin-polarised), same references: k-mesh, smearing and basis, as for B2 NiAl. Ni3Al is a weak
# ferromagnet in PBE; a smearing of 0.005 Ha quenches its moment and 0.0025 Ha does not, so the second set converges
# the magnetic state: a denser mesh at 0.0025 Ha, a smaller smearing at 8x8x8, and the basis correction in the magnetic
# state (TZV2P at 8x8x8 and 0.0025 Ha, against DZVP there). The other three sets, also at 0.0025 Ha, are its basis steps
# (DZVP, TZVP, TZV2P at 8x8x8), its cutoff rows and its k-mesh series. Rows shared between sets are computed once.
SETS_NI3AL = {
    "9-ni3al": [(DZVP, k, 0.005, CUT) for k in (6, 8, 10)] + [(DZVP, 8, 0.0025, CUT)]
               + [(b, 6, 0.005, CUT) for b in (TZVP, TZV2P)],
    "9-ni3al-magnetic": [(DZVP, 10, 0.0025, CUT), (DZVP, 8, 0.00125, CUT), (TZV2P, 8, 0.0025, CUT)],
    "9-ni3al-magnetic-basis": [(b, 8, 0.0025, CUT) for b in (DZVP, TZVP, TZV2P)],
    "9-ni3al-magnetic-cutoff": [(b, k, s, c) for b, k, s, higher in CUTOFF_ROWS["Ni3Al"] for c in (CUT,) + higher],
    "9-ni3al-magnetic-k": [(DZVP, k, 0.0025, CUT) for k in (6, 8, 10, 12)],
}
# energy-volume scans for the relaxed lattice constants: lattice constant = experiment * scale. B2 NiAl at the smearing
# of its best estimate; L1_2 Ni3Al at 0.0025 Ha, where it is ferromagnetic, with its references at the same settings.
EOS_SETS = {"8-eos": (DZVP, 6, 0.005, CUT), "8-eos-k8": (DZVP, 8, 0.005, CUT)}
EOS_NI3AL = {"8-eos-ni3al": (DZVP, 6, 0.0025, CUT), "8-eos-ni3al-k8": (DZVP, 8, 0.0025, CUT)}
SCALES = (0.98, 0.99, 1.0, 1.01, 1.02)


def key(system, basis, k, sigma, cut, polarised, scale=1.0):
    kk = "%s|%s|k%d|s%g|c%s|%s" % (system, basis, k, sigma, "auto" if cut is None else "%g" % cut, "u" if polarised else "r")
    return kk if scale == 1.0 else kk + "|x%.3f" % scale


def run(system, basis, k, sigma, cut, polarised, threads, scale=1.0):
    args = ["pyscf", "--basis", basis, "--kpts", "%d,%d,%d" % (k, k, k), "--smearing", "%g" % sigma, "--multigrid",
            "--conv-tol", "1e-8", "--max-cycle", "150", "--threads", str(threads)]
    if K_BLOCK:
        args += ["--multigrid-k-block", str(K_BLOCK)]
    if cut is not None:
        args += ["--ke-cutoff", "%g" % cut]
    if polarised:
        args += ["--spin-polarised"]
    model = worker.PySCF(worker.build_parser().parse_args(args))
    model.kpoint_symmetry = True       # energies only: the SCF runs on the irreducible k-points
    cell, pos, sym = structures(scale)[system]
    t0 = time.time()
    _, info = model.scf(cell, pos, sym)
    info["wall"] = time.time() - t0
    info["name"] = model.name
    info["a"] = cell[0][0]
    return info


def need(system, basis, k, sigma, cut, polarised, cache, path, threads, compute, scale=1.0):
    kk = key(system, basis, k, sigma, cut, polarised, scale)
    a_want = structures(scale)[system][0][0][0]
    if kk in cache and "a" in cache[kk] and abs(cache[kk]["a"] - a_want) > 1e-9:
        raise ValueError("cache entry %s was computed with a = %.6f A, not %.6f A: use another --cache" % (kk, cache[kk]["a"], a_want))
    if kk not in cache and compute:
        print("# running %s" % kk, file=sys.stderr, flush=True)
        try:
            cache[kk] = run(system, basis, k, sigma, cut, polarised, threads, scale)
        except Exception as e:  # an SCF that does not converge is a result too
            cache[kk] = {"error": str(e)}
        tmp = path + ".tmp"
        with open(tmp, "w") as f:
            json.dump(cache, f, indent=1, sort_keys=True)
        os.replace(tmp, path)
    return cache.get(kk)


def table(name, points, cache, path, threads, compute, compound="NiAl"):
    ev = worker.HARTREE_EV
    wc, wn, wa = FORMATION[compound]
    print("\n## %s  (%s)" % (name, compound))
    print("%-19s %2s %7s %6s %4s %9s | %10s %10s | %7s %7s | %8s %8s %8s" % (
        "basis", "k", "sigma", "cut", "nao", "mesh", "Ef(F)", "Ef(s->0)", "m(Ni)", "m(cmp)", "t(Ni)", "t(Al)", "t(cmp)"))
    print("%-19s %2s %7s %6s %4s %9s | %10s %10s | %7s %7s | %8s %8s %8s" % (
        "", "", "Ha", "Ha", "cmp", "cmp", "eV/atom", "eV/atom", "muB/at", "muB/at", "s", "s", "s"))
    for basis, k, sigma, cut in points:
        r = {s: need(s, basis, k, sigma, cut, POLARISED[s], cache, path, threads, compute) for s in ("Ni", "Al", compound)}
        cuts = "auto" if cut is None else "%g" % cut
        bad = [s for s, v in r.items() if v and "error" in v]
        if bad:
            print("%-19s %2d %7g %6s   failed: %s" % (basis, k, sigma, cuts, "; ".join("%s: %s" % (s, r[s]["error"]) for s in bad)))
            continue
        if any(v is None for v in r.values()):
            print("%-19s %2d %7g %6s   (not computed)" % (basis, k, sigma, cuts))
            continue
        ef = (r[compound]["f"] * wc - r["Ni"]["f"] * wn - r["Al"]["f"] * wa) * ev
        ez = (r[compound]["e_zero"] * wc - r["Ni"]["e_zero"] * wn - r["Al"]["e_zero"] * wa) * ev
        nat = len(structures()[compound][2])
        print("%-19s %2d %7g %6s %4d %9s | %10.4f %10.4f | %7.3f %7.3f | %8.0f %8.0f %8.0f" % (
            basis, k, sigma, cuts, r[compound]["nao"], "%d^3" % r[compound]["mesh"][0], ef, ez, r["Ni"]["moment"] / 4,
            r[compound]["moment"] / nat, r["Ni"]["wall"], r["Al"]["wall"], r[compound]["wall"]))


def ef_zero(cache, compound, basis, k, sigma, cut=CUT):
    """Ef from E0 = (E + F)/2 in eV/atom, or None if an energy is missing or failed."""
    wc, wn, wa = FORMATION[compound]
    e = {}
    for s in ("Ni", "Al", compound):
        r = cache.get(key(s, basis, k, sigma, cut, POLARISED[s]))
        if r is None or "error" in r:
            return None
        e[s] = r["e_zero"] * worker.HARTREE_EV
    return e[compound] * wc - e["Ni"] * wn - e["Al"] * wa


# How each best estimate is built: the compound's smearing; the (k, sigma) of the basis correction TZV2P - DZVP, where
# the basis error term, the step TZVP -> TZV2P, is taken too.
BEST = {"NiAl": (0.005, (6, 0.005)), "Ni3Al": (0.0025, (8, 0.0025))}
# The last three k-meshes of each compound's DZVP series. The densest is the base of the estimate. The error term is the
# larger of the last two steps: the B2 NiAl series oscillates, so its last step alone can be small by chance (#38).
K_MESHES = {"NiAl": (10, 12, 14), "Ni3Al": (8, 10, 12)}
PHASE = {"NiAl": "B2 NiAl", "Ni3Al": "L1_2 Ni3Al"}
SHORT = {SZV: "SZV", DZVP: "DZVP", TZVP: "TZVP", TZV2P: "TZV2P"}


def cutoff_step(cache, compound):
    """The cutoff term: the largest |Ef(cutoff) - Ef(CUT)| over the compound's cutoff rows, in eV/atom. None if an
    energy is missing or failed."""
    worst = 0.0
    for basis, k, sigma, higher in CUTOFF_ROWS[compound]:
        pair = [ef_zero(cache, compound, basis, k, sigma, c) for c in (CUT,) + higher]
        if None in pair:
            return None
        worst = max([worst] + [abs(ef - pair[0]) for ef in pair[1:]])
    return worst


def summary(cache):
    """Best estimate and error bar of each formation energy, from the energies in the cache (nothing is computed).
    Best estimate: DZVP at the densest k-mesh (K_MESHES) plus the basis correction TZV2P - DZVP. Error bar: the sum of
    the k-mesh term, the larger of the last two steps of the series; the smearing step from the width used to half of it
    (8x8x8); the basis step TZVP -> TZV2P at the settings of the basis correction; and the cutoff term, the largest
    change of Ef from 400 Ha to a higher cutoff in the compound's own cutoff rows (CUTOFF_ROWS). It measures numerical
    convergence within PBE, these pseudopotentials and these basis sets, not their accuracy."""
    print("\n## Best estimates of Ef(s->0), eV/atom: DZVP at the densest k-mesh plus the basis correction TZV2P - DZVP; the")
    print("## error bar is the sum of the terms listed (meV per atom). The k-mesh term is the larger of the last two steps.")
    for compound, (sigma, (kb, sb)) in BEST.items():
        meshes = K_MESHES[compound]
        series = [ef_zero(cache, compound, DZVP, k, sigma) for k in meshes]
        terms = {
            "sigma": (ef_zero(cache, compound, DZVP, 8, sigma), ef_zero(cache, compound, DZVP, 8, sigma / 2)),
            "basis": (ef_zero(cache, compound, TZVP, kb, sb), ef_zero(cache, compound, TZV2P, kb, sb)),
        }
        corr = (ef_zero(cache, compound, DZVP, kb, sb), ef_zero(cache, compound, TZV2P, kb, sb))
        cut = cutoff_step(cache, compound)
        if cut is None or any(v is None for pair in list(terms.values()) + [corr, series] for v in pair):
            print("# %s: (incomplete)" % PHASE[compound])
            continue
        steps = {name: abs(b - a) for name, (a, b) in terms.items()}
        steps["cutoff"] = cut
        ksteps = [abs(b - a) for a, b in zip(series, series[1:])]
        steps["k"] = max(ksteps)
        c = corr[1] - corr[0]
        best = series[-1] + c
        print("# %s, sigma %g Ha: %.4f at %d^3 %+.4f (TZV2P - DZVP at %d^3, %g Ha) = %.4f +- %.4f" % (
            PHASE[compound], sigma, series[-1], meshes[-1], c, kb, sb, best, sum(steps.values())))
        print("#   k-mesh, the larger of %s: %.1f" % (" and ".join(
            "%.2f (%d->%d)" % (d * 1e3, a, b) for a, b, d in zip(meshes, meshes[1:], ksteps)), steps["k"] * 1e3))
        print("#   sigma %g->%g: %.1f, basis TZVP->TZV2P at %d^3, %g Ha: %.1f"
              % (sigma, sigma / 2, steps["sigma"] * 1e3, kb, sb, steps["basis"] * 1e3))
        rows = "; ".join("%s at %d^3, %g Ha, to %s Ha" % (SHORT[b], k, s, " and ".join("%g" % c for c in higher))
                         for b, k, s, higher in CUTOFF_ROWS[compound])
        print("#   cutoff, the largest change from %g Ha (%s): %.2f" % (CUT, rows, steps["cutoff"] * 1e3))
        alt = (ef_zero(cache, compound, DZVP, 6, 0.005), ef_zero(cache, compound, TZV2P, 6, 0.005))
        if (kb, sb) != (6, 0.005) and None not in alt:
            print("#   for comparison, TZV2P - DZVP at 6^3, 0.005 Ha: %+.4f" % (alt[1] - alt[0]))


def eos_fit(vols, energies):
    """Third-order Birch-Murnaghan fit (a cubic polynomial in V^(-2/3)). Returns V0, E0, B0 (eV/A^3) and whether V0
    lies inside the scanned range."""
    import numpy as np
    x = np.asarray(vols, float) ** (-2.0 / 3)
    c = np.polyfit(x, np.asarray(energies, float), 3)
    best = None
    for root in np.roots([3 * c[0], 2 * c[1], c[2]]):
        if abs(root.imag) > 1e-12 or root.real <= 0:
            continue
        x0 = root.real
        curv = 6 * c[0] * x0 + 2 * c[1]            # d2E/dx2; a minimum in V needs it positive
        if curv > 0 and (best is None or abs(x0 - x.mean()) < abs(best - x.mean())):
            best = x0
    if best is None:
        return None
    v0 = best ** -1.5
    e0 = float(np.polyval(c, best))
    b0 = v0 * (6 * c[0] * best + 2 * c[1]) * (2.0 / 3 * v0 ** (-5.0 / 3)) ** 2
    return v0, e0, b0, min(vols) <= v0 <= max(vols)


def eos(name, settings, cache, path, threads, compute, compounds=("NiAl",)):
    ev = worker.HARTREE_EV
    basis, k, sigma, cut = settings
    print("\n## %s: energy-volume scans (%s, k=%d, sigma=%g Ha, cut %g Ha), lattice constant = experiment x %s"
          % (name, basis, k, sigma, cut, ", ".join("%g" % x for x in SCALES)))
    print("# Third-order Birch-Murnaghan fit of E(s->0) per cell. The cubic cells have no internal degrees of freedom,")
    print("# so the minimum is the relaxed structure.")
    print("%-6s %10s %10s %9s %13s" % ("", "a0 (A)", "a_exp (A)", "B0 (GPa)", "E0-E(a_exp)"))
    print("%-6s %10s %10s %9s %13s" % ("", "", "", "", "meV/atom"))
    fit = {}
    for system in ("Ni", "Al") + tuple(compounds):
        pts = [need(system, basis, k, sigma, cut, POLARISED[system], cache, path, threads, compute, x) for x in SCALES]
        bad = ["x%g: %s" % (x, p["error"]) for x, p in zip(SCALES, pts) if p and "error" in p]
        if bad:
            print("%-6s failed: %s" % (system, "; ".join(bad)))
            continue
        if any(p is None for p in pts):
            print("%-6s (not computed)" % system)
            continue
        cell0 = structures()[system]
        nat = len(cell0[2])
        a_exp = cell0[0][0][0]
        vols = [(a_exp * x) ** 3 for x in SCALES]
        res = eos_fit(vols, [p["e_zero"] * ev for p in pts])
        if res is None:
            print("%-6s no minimum" % system)
            continue
        v0, e0, b0, inside = res
        fixed = pts[SCALES.index(1.0)]["e_zero"] * ev
        fit[system] = e0
        print("%-6s %10.4f %10.3f %9.1f %13.2f%s" % (system, v0 ** (1.0 / 3), a_exp, b0 * 160.21766, (e0 - fixed) / nat * 1000,
                                                     "" if inside else "   (outside the scanned range)"))
    for compound in compounds:
        if all(s in fit for s in ("Ni", "Al", compound)):
            wc, wn, wa = FORMATION[compound]
            r = {s: cache[key(s, basis, k, sigma, cut, POLARISED[s])]["e_zero"] * ev for s in ("Ni", "Al", compound)}
            ef_rel = fit[compound] * wc - fit["Ni"] * wn - fit["Al"] * wa
            ef_fix = r[compound] * wc - r["Ni"] * wn - r["Al"] * wa
            print("# %s: Ef(s->0) relaxed %.4f eV/atom, at the experimental lattice constants %.4f eV/atom; relaxation changes it by %+.4f eV/atom"
                  % (compound, ef_rel, ef_fix, ef_rel - ef_fix))


def main():
    allsets = sorted(SETS) + sorted(SETS_NI3AL) + sorted(EOS_SETS) + sorted(EOS_NI3AL)
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache", default="results/NiAl_pyscf_convergence.json")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--set", action="append", choices=allsets, help="which table(s) to compute (default: all)")
    ap.add_argument("--table", action="store_true", help="print the tables from the cache, compute nothing")
    o = ap.parse_args()
    cache = {}
    if os.path.exists(o.cache):
        with open(o.cache) as f:
            cache = json.load(f)
    import numpy
    import pyscf
    import platform
    print(provenance.header())
    print("# Formation energies of B2 NiAl (and L1_2 Ni3Al) with periodic DFT through quantum/worker.py pyscf:")
    print("# PBE, GTH-PBE pseudopotentials (Ni q18, Al q3), Gaussian basis sets, Fermi smearing, multigrid SCF, symmetry-reduced k-mesh.")
    if o.table:
        print("# --table: every number below is read from %s (%d SCFs); nothing is computed. pyscf %s, numpy %s, Python %s here."
              % (o.cache, len(cache), pyscf.__version__, numpy.__version__, platform.python_version()))
    else:
        print("# pyscf %s, numpy %s, Python %s, %d threads." % (pyscf.__version__, numpy.__version__, platform.python_version(), o.threads))
    print("# Cells: fcc Ni a = %.3f (4-atom cubic, spin-polarised), fcc Al a = %.3f (4-atom cubic), B2 NiAl a = %.3f (2 atoms),"
          % (A_NI, A_AL, A_B2))
    print("# L1_2 Ni3Al a = %.3f (4 atoms, spin-polarised); experimental lattice constants unless scanned."
          % A_L12)
    print("# Ef(F): from the Mermin free energies. Ef(s->0): from E0 = (E + F)/2, the usual zero-smearing estimate.")
    print("# m: magnetic moment per atom. t: wall time of one SCF, energy only.")
    for name in sorted(SETS):
        if o.set is None or name in o.set:
            table(name, SETS[name], cache, o.cache, o.threads, not o.table)
    # NiAl spin-polarised at the base setting: does a moment survive, does the energy change?
    basis, k, sigma, cut = BASE
    u = need("NiAl", basis, k, sigma, cut, True, cache, o.cache, o.threads, not o.table and (o.set is None or "4-kpoints-dzvp" in o.set))
    r = cache.get(key("NiAl", basis, k, sigma, cut, False))
    if u and r and "error" not in u and "error" not in r:
        print("\n## B2 NiAl from a spin-polarised start (%s, k=%d, sigma=%g): moment %.4f muB per cell, F(unrestricted) - F(restricted) = %.2e eV per cell"
              % (basis, k, sigma, u["moment"], (u["f"] - r["f"]) * worker.HARTREE_EV))
    for name in sorted(EOS_SETS):
        if o.set is None or name in o.set:
            eos(name, EOS_SETS[name], cache, o.cache, o.threads, not o.table)
    for name in sorted(SETS_NI3AL):
        if o.set is None or name in o.set:
            table(name, SETS_NI3AL[name], cache, o.cache, o.threads, not o.table, compound="Ni3Al")
    for name in sorted(EOS_NI3AL):
        if o.set is None or name in o.set:
            eos(name, EOS_NI3AL[name], cache, o.cache, o.threads, not o.table, compounds=("Ni3Al",))
    if o.set is None:
        summary(cache)


if __name__ == "__main__":
    main()
