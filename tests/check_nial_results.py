#!/usr/bin/env python3
"""Headline Ni-Al formation energies. One of: table, best, scf.

    python3 tests/check_nial_results.py table
    python3 tests/check_nial_results.py best
    python3 tests/check_nial_results.py scf

table  Rerun quantum/nial_pyscf_convergence.py --table and diff it against
       results/NiAl_pyscf_convergence.txt. Exact match, apart from the Date and
       Host lines and the pyscf, numpy and Python version strings. Needs PySCF
       (exit 77 without it).

best   Recompute both best estimates and their error bars from the JSON, without
       calling the printer. Match the table to 5e-5 eV/atom, its k-mesh lines
       (the meshes, both steps and the term) to this check's own k-meshes, and its
       cutoff lines (the rows named and the term) to this check's own cutoff rows.
       Every published "-0.ddd ± 0.ddd" in the README, the changelog and
       docs/EAM_LIMITATIONS.md must be that value rounded to three decimal places.
       Python only.

scf    Rerun SZV, 2x2x2, 400 Ha for Ni, Al and NiAl and match the stored energies
       to 1e-8 Ha. Ni, spin-polarised, runs with its density built in blocks of
       k-points (worker.py --multigrid-k-block), and NiAl both ways. Needs PySCF
       (exit 77 without it).
"""
import difflib
import json
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = os.path.join(ROOT, "results", "NiAl_pyscf_convergence.json")
RECORD = os.path.join(ROOT, "results", "NiAl_pyscf_convergence.txt")
DOCS = ("README.md", "CHANGELOG.md", "docs/EAM_LIMITATIONS.md")
SKIP = 77

# Hartree to eV. The same factor as quantum/worker.py; the table is built with it.
HARTREE_EV = 27.211386245988
SZV = "gth-szv-molopt-sr"
DZVP = "gth-dzvp-molopt-sr"
TZVP = "TZVP-MOLOPT-SR-GTH"
TZV2P = "TZV2P-MOLOPT-SR-GTH"
# ef = E(cell) * wc - E(Ni cell) * wn - E(Al cell) * wa, eV per atom.
FORMATION = {"NiAl": (1 / 2, 1 / 8, 1 / 8), "Ni3Al": (1 / 4, 3 / 16, 1 / 16)}
POLARISED = {"Ni": True, "Al": False, "NiAl": False, "Ni3Al": True}
# Smearing of the estimate, and the (k, sigma) of the TZV2P - DZVP correction.
BEST = {"NiAl": (0.005, 6, 0.005), "Ni3Al": (0.0025, 8, 0.0025)}
# The last three DZVP k-meshes: the densest is the base, the larger of the last two steps is the k-mesh term.
K_MESHES = {"NiAl": (10, 12, 14), "Ni3Al": (8, 10, 12)}
# The cutoff rows of each compound: basis, k, sigma, and the cutoffs above 400 Ha that were run.
CUTOFF_ROWS = {
    "NiAl": ((DZVP, 6, 0.005, (800.0, 1200.0)), (TZV2P, 6, 0.005, (800.0,))),
    "Ni3Al": ((DZVP, 6, 0.0025, (800.0, 1200.0)),),
}
PHASE = {"NiAl": "B2 NiAl", "Ni3Al": "L1_2 Ni3Al"}
SHORT = {SZV: "SZV", DZVP: "DZVP", TZVP: "TZVP", TZV2P: "TZV2P"}

# The table prints the estimate with %.4f eV/atom. Half of that last place (1e-4)
# is 5e-5: a larger gap means the printed digit is not the recomputed value.
TABLE_TOL_EV = 5e-5

# The table prints each cutoff term with %.2f meV/atom. Half of that last place is
# 0.005 meV: enough to tell the 0.08 of the DZVP and TZV2P rows from the 0.11 of SZV.
CUTOFF_TOL_MEV = 0.005

# The k-mesh line prints its two steps with %.2f meV/atom and the larger one, the
# term, with %.1f.
KSTEP_TOL_MEV = 0.005
KTERM_TOL_MEV = 0.05

# The study's SCF uses --conv-tol 1e-8 Ha. Each stored energy of a rerun has to
# agree to that tolerance.
SCF_TOL_HA = 1e-8

QUOTE = re.compile(r"[−-](0\.\d{3}) ± (0\.\d{3})")
HEAD = re.compile(
    r"^# (B2 NiAl|L1_2 Ni3Al), sigma \S+ Ha: "
    r"[-+]?\d+\.\d+ at (?P<mesh>\d+)\^3 [-+]\d+\.\d+ \(TZV2P - DZVP at \d+\^3, \S+ Ha\) = "
    r"(?P<best>[-+]?\d+\.\d+) \+- (?P<bar>\d+\.\d+)$")
# These two patterns accept only the number of decimals the script prints, which the tolerances above assume. A line
# in another format counts as missing.
KLINE = re.compile(
    r"^#   k-mesh, the larger of (?P<first>\d+\.\d\d) \((?P<a>\d+)->(?P<b>\d+)\) "
    r"and (?P<second>\d+\.\d\d) \((?P<c>\d+)->(?P<d>\d+)\): (?P<mev>\d+\.\d)$")
CUTLINE = re.compile(r"^#   cutoff, the largest change from 400 Ha \((?P<rows>.*)\): (?P<mev>\d+\.\d\d)$")
VERSION = re.compile(r"\b(pyscf|numpy|Python) +[0-9][0-9A-Za-z.+-]*")


def key(system, basis, k, sigma, cut):
    return "%s|%s|k%d|s%g|c%g|%s" % (system, basis, k, sigma, cut, "u" if POLARISED[system] else "r")


def ef_zero(cache, compound, basis, k, sigma, cut=400.0):
    """Ef from E0 = (E + F)/2, eV/atom. None when a total energy is missing."""
    wc, wn, wa = FORMATION[compound]
    total = {}
    for system, weight in (("Ni", wn), ("Al", wa), (compound, wc)):
        row = cache.get(key(system, basis, k, sigma, cut))
        if row is None or "e_zero" not in row:
            return None
        total[system] = row["e_zero"] * HARTREE_EV * weight
    return total[compound] - total["Ni"] - total["Al"]


def best_estimates(cache):
    """Both headline formation energies and the bars, from the cached total energies.

    Best estimate: DZVP at the densest k-mesh plus (TZV2P - DZVP). The bar is the sum of
    the k-mesh term, the larger of the last two steps of the DZVP series; the smearing
    step down by half at 8x8x8; the basis step TZVP -> TZV2P at the settings of the
    correction (6x6x6 and 0.005 Ha for B2 NiAl, 8x8x8 and 0.0025 Ha for Ni3Al); and the
    cutoff term, the largest change of Ef from 400 Ha to a higher cutoff in the
    compound's own cutoff rows. This is the arithmetic in
    quantum/nial_pyscf_convergence.py, written out again so the check does not call it.
    """
    found = []
    for compound, (sigma, kb, sb) in BEST.items():
        coarse, middle, dense = (ef_zero(cache, compound, DZVP, k, sigma) for k in K_MESHES[compound])
        terms = {
            "k last but one": (coarse, middle),
            "k last": (middle, dense),
            "sigma": (ef_zero(cache, compound, DZVP, 8, sigma), ef_zero(cache, compound, DZVP, 8, sigma / 2)),
            "basis": (ef_zero(cache, compound, TZVP, kb, sb), ef_zero(cache, compound, TZV2P, kb, sb)),
        }
        for basis, k, s, higher in CUTOFF_ROWS[compound]:
            for cut in higher:
                terms["cutoff %s k%d s%g c%g" % (basis, k, s, cut)] = (
                    ef_zero(cache, compound, basis, k, s, 400.0), ef_zero(cache, compound, basis, k, s, cut))
        corr = (ef_zero(cache, compound, DZVP, kb, sb), ef_zero(cache, compound, TZV2P, kb, sb))
        if any(v is None for pair in list(terms.values()) + [corr] for v in pair):
            raise SystemExit("%s: the cache is missing an energy the best estimate needs" % PHASE[compound])
        change = {name: abs(b - a) for name, (a, b) in terms.items()}
        cutoff = max(v for name, v in change.items() if name.startswith("cutoff "))
        ksteps = (change["k last but one"], change["k last"])
        steps = [max(ksteps), change["sigma"], change["basis"], cutoff]
        correction = corr[1] - corr[0]
        found.append({
            "compound": compound,
            "phase": PHASE[compound],
            "best": dense + correction,
            "bar": sum(steps),
            "ksteps": ksteps,
            "cutoff": cutoff,
        })
    return found


def cutoff_rows_text(compound):
    """The cutoff rows of a compound, worded as the table words them."""
    return "; ".join("%s at %d^3, %g Ha, to %s Ha" % (SHORT[basis], k, s, " and ".join("%g" % c for c in higher))
                     for basis, k, s, higher in CUTOFF_ROWS[compound])


def pyscf_gate():
    """0 when PySCF imports, 77 when its packages are missing, 1 when the install is broken."""
    proc = subprocess.run(
        [sys.executable, os.path.join(ROOT, "quantum", "worker.py"), "--check", "pyscf"],
        capture_output=True, text=True)
    if proc.returncode == 0:
        return 0
    if proc.returncode == SKIP:
        print(proc.stdout.strip() or "SKIP: pyscf is not installed")
        return SKIP
    sys.stderr.write(proc.stdout + proc.stderr)
    print("worker.py --check pyscf exited %d" % proc.returncode, file=sys.stderr)
    return 1


def comparable(text):
    """Drop Date and Host lines, and mask the library version strings."""
    out = []
    for line in text.splitlines():
        if line.startswith("# Date: ") or line.startswith("# Host: "):
            continue
        out.append(VERSION.sub(r"\1 VERSION", line))
    return out


def cmd_table():
    proc = subprocess.run(
        [sys.executable, os.path.join(ROOT, "quantum", "nial_pyscf_convergence.py"), "--table"],
        cwd=ROOT, capture_output=True, text=True)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        print("--table exited %d" % proc.returncode, file=sys.stderr)
        return 1
    with open(RECORD) as f:
        recorded = comparable(f.read())
    fresh = comparable(proc.stdout)
    if recorded == fresh:
        print("nial_results_table: reprint matches %s" % os.path.relpath(RECORD, ROOT))
        return 0
    diff = difflib.unified_diff(recorded, fresh, fromfile="results/NiAl_pyscf_convergence.txt",
                                tofile="--table", lineterm="")
    print("nial_results_table: reprint differs from the committed record", file=sys.stderr)
    print("\n".join(diff), file=sys.stderr)
    return 1


def parse_table(text):
    found = {}
    for line in text.splitlines():
        m = HEAD.match(line)
        if m:
            found[m.group(1)] = (float(m.group("best")), float(m.group("bar")), int(m.group("mesh")))
    return found


def parse_lines(text, pattern):
    """Phase -> match: the first line that fits the pattern after each best-estimate line."""
    found = {}
    phase = None
    for line in text.splitlines():
        m = HEAD.match(line)
        if m:
            phase = m.group(1)
            continue
        m = pattern.match(line)
        if m and phase is not None and phase not in found:
            found[phase] = m
    return found


def check_kmesh_line(phase, line, meshes, ksteps):
    """Messages about a table's k-mesh line: its meshes have to be this check's, its steps and its term the recomputed
    ones, each to half of its last printed place."""
    if line is None:
        return ["%s: the results table has no k-mesh line" % phase]
    failures = []
    got = tuple(int(line.group(name)) for name in "abcd")
    want = (meshes[0], meshes[1], meshes[1], meshes[2])
    if got != want:
        failures.append("%s k-mesh line: the table's steps are %d->%d and %d->%d, this check's %d->%d and %d->%d"
                        % ((phase,) + got + want))
    for name, value, tol in (("first", ksteps[0], KSTEP_TOL_MEV), ("second", ksteps[1], KSTEP_TOL_MEV),
                             ("mev", max(ksteps), KTERM_TOL_MEV)):
        if abs(float(line.group(name)) - value * 1e3) > tol + 1e-12:
            failures.append("%s k-mesh %s: table %s, recomputed %.4f meV/atom, |diff| > %g" % (
                phase, "term" if name == "mev" else name + " step", line.group(name), value * 1e3, tol))
    print("%s: k-mesh steps recomputed %.4f and %.4f meV/atom, table %s and %s, the larger %s" % (
        phase, ksteps[0] * 1e3, ksteps[1] * 1e3, line.group("first"), line.group("second"), line.group("mev")))
    return failures


def cmd_best():
    with open(CACHE) as f:
        cache = json.load(f)
    estimates = best_estimates(cache)
    with open(RECORD) as f:
        record = f.read()
    table = parse_table(record)
    kmesh_lines = parse_lines(record, KLINE)
    cutoff_lines = parse_lines(record, CUTLINE)
    failures = []
    rounded = set()
    for est in estimates:
        phase = est["phase"]
        rounded.add((f"{est['best']:.3f}", f"{est['bar']:.3f}"))
        if phase not in table:
            failures.append("%s: the results table has no best-estimate line" % phase)
            continue
        got_best, got_bar, got_mesh = table[phase]
        if got_mesh != K_MESHES[est["compound"]][-1]:
            failures.append("%s: the table's estimate is based on the %d^3 k-mesh, this check's on %d^3"
                            % (phase, got_mesh, K_MESHES[est["compound"]][-1]))
        # TABLE_TOL_EV is half of the %.4f place. Checked separately for Ef and the bar.
        if abs(got_best - est["best"]) > TABLE_TOL_EV:
            failures.append("%s Ef: table %.4f, recomputed %.6f, |diff| %.3e > %.0e eV/atom"
                            % (phase, got_best, est["best"], abs(got_best - est["best"]), TABLE_TOL_EV))
        if abs(got_bar - est["bar"]) > TABLE_TOL_EV:
            failures.append("%s bar: table %.4f, recomputed %.6f, |diff| %.3e > %.0e eV/atom"
                            % (phase, got_bar, est["bar"], abs(got_bar - est["bar"]), TABLE_TOL_EV))
        print("%s: recomputed %.6f ± %.6f, table %.4f ± %.4f, published %s ± %s" % (
            phase, est["best"], est["bar"], got_best, got_bar, f"{est['best']:.3f}", f"{est['bar']:.3f}"))
        failures += check_kmesh_line(phase, kmesh_lines.get(phase), K_MESHES[est["compound"]], est["ksteps"])
        # The bar alone cannot check a term far below its last place, so the cutoff line is checked by itself:
        # the rows it names have to be this check's rows, and its term the one recomputed from them.
        if phase not in cutoff_lines:
            failures.append("%s: the results table has no cutoff line" % phase)
            continue
        got_rows, got_mev = cutoff_lines[phase].group("rows"), float(cutoff_lines[phase].group("mev"))
        want_rows = cutoff_rows_text(est["compound"])
        if got_rows != want_rows:
            failures.append("%s cutoff rows: the table names '%s', this check uses '%s'" % (phase, got_rows, want_rows))
        if abs(got_mev - est["cutoff"] * 1e3) > CUTOFF_TOL_MEV + 1e-12:
            failures.append("%s cutoff term: table %.2f, recomputed %.4f meV/atom, |diff| > %g"
                            % (phase, got_mev, est["cutoff"] * 1e3, CUTOFF_TOL_MEV))
        print("%s: cutoff term recomputed %.4f meV/atom, table %.2f (%s)" % (phase, est["cutoff"] * 1e3, got_mev, got_rows))
    for rel in DOCS:
        path = os.path.join(ROOT, rel)
        with open(path) as f:
            quotes = [("-" + ef, bar) for ef, bar in QUOTE.findall(f.read())]
        if not quotes:
            failures.append("%s: no published -0.ddd ± 0.ddd headline" % rel)
            continue
        for ef, bar in quotes:
            # The quote has three decimal places. It has to be the recomputed value
            # rounded to that place (%.3f), so the next digit in the prose is a failure.
            if (ef, bar) not in rounded:
                failures.append("%s: %s ± %s is not the three-decimal rounding of a recomputed estimate (%s)"
                                % (rel, ef, bar, ", ".join("%s ± %s" % pair for pair in sorted(rounded))))
    for msg in failures:
        print(msg, file=sys.stderr)
    if failures:
        print("%d headline check(s) failed" % len(failures), file=sys.stderr)
        return 1
    return 0


def count_density_calls():
    """A list that gets the number of k-points of every call of PySCF's multigrid density routine. Call this before
    the first SCF: the worker wraps the routine as it finds it, so each of its blocks passes this counter."""
    import numpy as np
    from pyscf.pbc.dft.multigrid import multigrid
    routine = multigrid._eval_rhoG
    calls = []

    def counted(mydf, dm_kpts, hermi=1, kpts=np.zeros((1, 3)), *args, **kwargs):
        calls.append(len(np.reshape(kpts, (-1, 3))))
        return routine(mydf, dm_kpts, hermi, kpts, *args, **kwargs)

    multigrid._eval_rhoG = counted
    return calls


def blocks_used(calls, nk, block, cycles):
    """True if every density of an SCF was built from blocks of at most `block` of the mesh's `nk` k-points.

    Each density is one call of the routine, or ceil(nk / size) calls in blocks of at most size = min(block, nk)
    k-points. PySCF builds the density of the initial guess, then once in each of the `cycles` cycles, and once more
    in the extra diagonalisation after convergence (pyscf.scf.hf.kernel, conv_check), so an SCF makes between
    `cycles` and `cycles` + 2 densities. More calls than ceil(nk / size) * (cycles + 2) mean that the routine was
    called outside those builds, e.g. counted twice."""
    size = min(block, nk)
    if not calls or size < 1:
        return False
    per_density = -(-nk // size)
    return (max(calls) <= size and per_density * cycles <= len(calls) <= per_density * (cycles + 2))


def cmd_scf():
    sys.path.insert(0, os.path.join(ROOT, "quantum"))
    import nial_pyscf_convergence as study
    with open(CACHE) as f:
        cache = json.load(f)
    # The recorded wall times for these three cells add up to about 90 s at 4 threads. A block of 3 splits the 8
    # k-points into 3 + 3 + 2, with two spins for Ni and one for NiAl; the stored energies are those of the whole mesh.
    # The worker wraps PySCF's density routine for the blocks, so the calls of the routine are counted: equal energies
    # alone would not show that the blocks were used.
    threads = 4
    calls = count_density_calls()
    failures = []
    for system, polarised, block in (("Ni", True, 3), ("Al", False, study.K_BLOCK),
                                     ("NiAl", False, study.K_BLOCK), ("NiAl", False, 3)):
        kk = key(system, SZV, 2, 0.005, 400.0)
        stored = cache[kk]
        study.K_BLOCK = block
        calls.clear()
        info = study.run(system, SZV, 2, 0.005, 400.0, polarised, threads)
        print("%s: %d cycles, density routine called %d times with at most %d of %d k-points"
              % (kk, info["cycles"], len(calls), max(calls, default=0), info["nk"]))
        if not blocks_used(calls, info["nk"], block, info["cycles"]):
            failures.append("%s: the densities were not built from blocks of at most %d k-points (calls: %s ...)"
                            % (kk, block, calls[:6]))
        for field in ("e", "f", "e_zero"):
            diff = abs(info[field] - stored[field])
            print("%s %s: rerun %.12f, stored %.12f, |diff| %.3e Ha" % (kk, field, info[field], stored[field], diff))
            if diff > SCF_TOL_HA:
                failures.append("%s %s differs by %.3e Ha (tolerance %.0e, the SCF convergence tolerance)"
                                % (kk, field, diff, SCF_TOL_HA))
    for msg in failures:
        print(msg, file=sys.stderr)
    return 1 if failures else 0


def main(argv):
    if len(argv) != 2 or argv[1] not in ("table", "best", "scf"):
        print("usage: python3 tests/check_nial_results.py table|best|scf", file=sys.stderr)
        return 2
    if argv[1] == "best":
        return cmd_best()
    gate = pyscf_gate()
    if gate != 0:
        return gate
    if argv[1] == "table":
        return cmd_table()
    return cmd_scf()


if __name__ == "__main__":
    sys.exit(main(sys.argv))
