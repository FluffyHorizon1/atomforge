#!/usr/bin/env python3
"""Check the headline Ni-Al formation energies, then reprint the results table onto its record.

The headlines are B2 NiAl and L1_2 Ni3Al, Ef and the convergence bar. They are recomputed from the JSON cache by
nial_pyscf_convergence.best_estimates (nothing here is a typed-in -0.638 or -0.417) and compared with:

  * the best-estimate lines of a `--table` reprint (the generated output)
  * the same lines in results/NiAl_pyscf_convergence.txt
  * every README sentence that quotes those headlines to three decimal places

The record is then rewritten from the reprint. The date, host and library-version lines stay as committed: they name
the machine that filled the cache, and `--table` would otherwise change them on every run. Every other line comes from
the reprint. A later `git diff --exit-code` fails when that body moved.

Each comparison uses the half-unit of the decimal place that quantity is printed to. The comments
next to the three tolerances say which place that is.
"""
import argparse
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nial_pyscf_convergence as nial  # noqa: E402

# summary() prints the anchor, the basis correction, Ef and the bar with %.4f in eV/atom.
# Half of that last place (1e-4) is 5e-5 eV/atom: the next digit in the printed headline
# is a larger change than this, and a smaller one does not change the printed number.
TABLE_EV_TOL = 5e-5

# The four steps that sum to the bar are printed with %.1f in meV/atom.
# Half of 0.1 meV/atom is 0.05 meV/atom, which is the place those four numbers use.
TABLE_STEP_TOL_MEV = 0.05

# The README quotes Ef and the bar to three decimal places in eV/atom ("-0.638 ± 0.008").
# Half of that last place (0.001) is 5e-4 eV/atom. The reprint carries a fourth digit
# (-0.6383), so the quote and the reprint differ by the dropped digit; 5e-4 still rejects
# the next three-decimal number (a 0.001 change). Ef and the bar are checked separately,
# each against this place, because they are different quantities printed to the same place.
README_PLACE_TOL = 5e-4

# Lines `--table` changes on every machine. The committed record keeps the originals.
VOLATILE = ("# Date: ", "# Host: ", "# --table: ")

HEAD = re.compile(
    r"^# (?P<phase>B2 NiAl|L1_2 Ni3Al), sigma (?P<sigma>\S+) Ha: "
    r"(?P<anchor>[-+]?\d+\.\d+) (?P<corr>[-+]\d+\.\d+) "
    r"\(TZV2P - DZVP at (?P<kb>\d+)\^3, (?P<sb>\S+) Ha\) = "
    r"(?P<best>[-+]?\d+\.\d+) \+- (?P<bar>\d+\.\d+)$")
STEP = re.compile(
    r"^#   k 8->10: (?P<k>\d+\.\d+), sigma (?P<s0>\S+)->(?P<s1>\S+): (?P<sigma>\d+\.\d+), "
    r"basis TZVP->TZV2P at 6\^3, 0\.005 Ha: (?P<basis>\d+\.\d+), "
    r"cutoff 400->800 Ha \(B2 NiAl\): (?P<cutoff>\d+\.\d+)$")
ALT = re.compile(r"^#   for comparison, TZV2P - DZVP at 6\^3, 0\.005 Ha: (?P<alt>[-+]\d+\.\d+)$")

# Each pattern captures (Ef, bar) from one README sentence. The phase is part of the sentence,
# so the two headlines cannot be swapped and still pass. Every "−0.ddd ± 0.ddd" in the README
# is one of these; the count check below fails if a new one appears.
README_QUOTES = (
    ("NiAl", r"gives B2 NiAl\s+(−0\.\d{3}) ± (0\.\d{3}) eV/atom"),
    ("Ni3Al", r"and L1₂ Ni₃Al (−0\.\d{3}) ± (0\.\d{3}) eV/atom"),
    ("NiAl", r"B2 NiAl and L1₂ Ni₃Al as\s+(−0\.\d{3}) ± (0\.\d{3}) and"),
    ("Ni3Al", r"B2 NiAl and L1₂ Ni₃Al as\s+−0\.\d{3} ± 0\.\d{3} and (−0\.\d{3}) ± (0\.\d{3}) eV/atom"),
    ("NiAl", r"B2 NiAl, PBE with GTH pseudopotentials: Ef = (−0\.\d{3}) ± (0\.\d{3}) eV/atom"),
    # The sentence says the relaxed B2 value is that same headline.
    ("NiAl", r"relaxed value is the same, (−0\.\d{3}) ± (0\.\d{3}) eV/atom"),
    ("Ni3Al", r"L1₂ Ni₃Al, PBE with GTH pseudopotentials, ferromagnetic: Ef = (−0\.\d{3}) ± (0\.\d{3}) eV/atom"),
)


def parse_block(text):
    """Best-estimate blocks, keyed by the phase name printed on the line."""
    lines = text.splitlines()
    out = {}
    problems = []
    i = 0
    while i < len(lines):
        m = HEAD.match(lines[i])
        if not m:
            i += 1
            continue
        phase = m.group("phase")
        if phase in out:
            problems.append("%s best-estimate line appears twice" % phase)
        rec = {
            "anchor": float(m.group("anchor")),
            "correction": float(m.group("corr")),
            "best": float(m.group("best")),
            "bar": float(m.group("bar")),
            "sigma": float(m.group("sigma")),
            "kb": int(m.group("kb")),
            "sb": float(m.group("sb")),
            "line": i + 1,
        }
        if i + 1 >= len(lines) or not STEP.match(lines[i + 1]):
            problems.append("%s (line %d) is not followed by its step line" % (phase, i + 1))
            i += 1
            continue
        sm = STEP.match(lines[i + 1])
        rec["steps"] = {k: float(sm.group(k)) for k in ("k", "sigma", "basis", "cutoff")}
        rec["s0"] = float(sm.group("s0"))
        rec["s1"] = float(sm.group("s1"))
        i += 2
        alt = ALT.match(lines[i]) if i < len(lines) else None
        if alt:
            rec["alt"] = float(alt.group("alt"))
            i += 1
        else:
            rec["alt"] = None
        out[phase] = rec
    return out, problems


def splice(committed, generated):
    """Committed date/host/version lines, generated body. Both texts keep their trailing newline."""
    c_lines = committed.splitlines(keepends=True)
    g_lines = generated.splitlines(keepends=True)
    kept = [ln for ln in c_lines if ln.startswith(VOLATILE)]
    out = []
    n = 0
    for ln in g_lines:
        if ln.startswith(VOLATILE):
            if n >= len(kept):
                raise SystemExit("generated table has a date/host/version line the record does not")
            repl = kept[n]
            if ln.endswith("\n") and not repl.endswith("\n"):
                repl += ln[-1]
            elif not ln.endswith("\n") and repl.endswith("\n"):
                repl = repl[:-1]
            out.append(repl)
            n += 1
        else:
            out.append(ln)
    if n != len(kept):
        raise SystemExit("record has a date/host/version line the generated table does not (%d left)" % (len(kept) - n))
    return "".join(out)


def within(failures, name, got, expected, tol):
    diff = abs(got - expected)
    if diff > tol:
        failures.append("%s: got %.6f, expected %.6f, |diff| %.3e > %.3e" % (name, got, expected, diff, tol))


def quote_number(text):
    return float(text.replace("−", "-"))


def check(cache, generated_text, readme, record_text):
    failures = []
    estimates = nial.best_estimates(cache)
    by_phase = {}
    for est in estimates:
        if not est["complete"]:
            failures.append("%s: cache is missing an energy the best estimate needs" % est["phase"])
            continue
        by_phase[est["phase"]] = est

    generated, problems = parse_block(generated_text)
    record, record_problems = parse_block(record_text)
    for msg in problems:
        failures.append("generated table: " + msg)
    for msg in record_problems:
        failures.append("results table: " + msg)

    for phase, est in by_phase.items():
        gen = generated.get(phase)
        if gen is None:
            failures.append("generated table has no best-estimate line for %s" % phase)
            continue
        # Settings are printed from the values the estimate uses (%g, %d), so they match exactly.
        if gen["sigma"] != est["sigma"] or gen["kb"] != est["kb"] or gen["sb"] != est["sb"]:
            failures.append("%s: generated line is labelled sigma %g, %d^3, %g Ha; the estimate uses %g, %d^3, %g Ha"
                            % (phase, gen["sigma"], gen["kb"], gen["sb"], est["sigma"], est["kb"], est["sb"]))
        if gen["s0"] != est["sigma"] or gen["s1"] != est["sigma"] / 2:
            failures.append("%s: generated step line smearing %g -> %g, estimate %g -> %g"
                            % (phase, gen["s0"], gen["s1"], est["sigma"], est["sigma"] / 2))
        for field in ("anchor", "correction", "best", "bar"):
            within(failures, "generated %s %s (tol %.0e eV/atom, half of 1e-4)" % (phase, field, TABLE_EV_TOL),
                   gen[field], est[field], TABLE_EV_TOL)
        for name in ("k", "sigma", "basis", "cutoff"):
            within(failures, "generated %s step %s (%.2f meV/atom, half of 0.1)" % (phase, name, TABLE_STEP_TOL_MEV),
                   gen["steps"][name], est["steps"][name] * 1e3, TABLE_STEP_TOL_MEV)
        if (est["alt"] is None) != (gen["alt"] is None):
            failures.append("%s: generated comparison line and the estimate disagree on whether it is printed" % phase)
        elif est["alt"] is not None:
            within(failures, "generated %s basis comparison (tol %.0e eV/atom, half of 1e-4)" % (phase, TABLE_EV_TOL),
                   gen["alt"], est["alt"], TABLE_EV_TOL)

        rec = record.get(phase)
        if rec is None:
            failures.append("results table has no best-estimate line for %s" % phase)
            continue
        for field in ("anchor", "correction", "best", "bar"):
            within(failures, "results table %s %s against generated (tol %.0e eV/atom, half of 1e-4)" % (phase, field, TABLE_EV_TOL),
                   rec[field], gen[field], TABLE_EV_TOL)
        for name in ("k", "sigma", "basis", "cutoff"):
            within(failures, "results table %s step %s against generated (%.2f meV/atom, half of 0.1)" % (phase, name, TABLE_STEP_TOL_MEV),
                   rec["steps"][name], gen["steps"][name], TABLE_STEP_TOL_MEV)

    n_quotes = len(re.findall(r"−0\.\d{3} ± 0\.\d{3}", readme))
    if n_quotes != len(README_QUOTES):
        failures.append("README has %d headline quotes (−0.ddd ± 0.ddd); this check names %d" % (n_quotes, len(README_QUOTES)))
    for compound, rx in README_QUOTES:
        matches = list(re.finditer(rx, readme))
        phase = nial.PHASE[compound]
        if len(matches) != 1:
            failures.append("README sentence for %s matched %d times (%s)" % (phase, len(matches), rx))
            continue
        m = matches[0]
        line = readme.count("\n", 0, m.start()) + 1
        if phase not in generated:
            failures.append("README line %d quotes %s but the generated table has no such line" % (line, phase))
            continue
        gen = generated[phase]
        within(failures, "README line %d %s Ef against generated (%.4f eV/atom, half of 0.001)" % (line, phase, README_PLACE_TOL),
               quote_number(m.group(1)), gen["best"], README_PLACE_TOL)
        within(failures, "README line %d %s bar against generated (%.4f eV/atom, half of 0.001)" % (line, phase, README_PLACE_TOL),
               quote_number(m.group(2)), gen["bar"], README_PLACE_TOL)
    return failures


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache", default="results/NiAl_pyscf_convergence.json")
    ap.add_argument("--generated", required=True, help="stdout of nial_pyscf_convergence.py --table")
    ap.add_argument("--readme", default="README.md")
    ap.add_argument("--record", default="results/NiAl_pyscf_convergence.txt")
    ap.add_argument("--no-write", action="store_true", help="check only; do not rewrite --record")
    o = ap.parse_args()
    with open(o.cache) as f:
        cache = json.load(f)
    with open(o.generated) as f:
        generated = f.read()
    with open(o.readme) as f:
        readme = f.read()
    with open(o.record) as f:
        record = f.read()
    failures = check(cache, generated, readme, record)
    for msg in failures:
        print(msg, file=sys.stderr)
    if not o.no_write:
        spliced = splice(record, generated)
        if spliced != record:
            with open(o.record, "w") as f:
                f.write(spliced)
    if failures:
        print("%d headline check(s) failed" % len(failures), file=sys.stderr)
        return 1
    print("headline Ni-Al numbers match the generated table")
    return 0


if __name__ == "__main__":
    sys.exit(main())
