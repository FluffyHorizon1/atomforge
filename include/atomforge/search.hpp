// atomforge — binary alloy structure search pipeline
//
//   1. elemental references (lowest of fcc/bcc/hcp for this potential)
//   2. known ordered prototypes in both A/B role assignments (L1_2, L1_0, L1_1, B2, D0_3, C15, B1)
//   3. random solid solutions on fcc/bcc/hcp (averaged over seeds)
//   4. simulated-annealing Monte Carlo of chemical ordering on fcc/bcc/hcp supercells
//      (finds orderings that are not in the prototype list)
//   5. formation energies -> convex hull -> energy above hull
//   6. stability screen of on/near-hull candidates: Born elastic + MD heat/quench (+ finite-displacement phonons, optional)
//
// Any Potential can drive the search (binary_search(A, B, pot, opt)); the overload without one uses the Zhou04 EAM.
// Every energy, force and virial evaluation is made sequentially, one at a time, on the one Potential object: there is no
// threading over candidates, so an ExternalPotential (one worker process) is safe here.
#pragma once
#include "analysis.hpp"
#include "lattice.hpp"
#include "phonons.hpp"
#include <algorithm>
#include <cstdio>
#include <functional>
#include <limits>
#include <numeric>
#include <iostream>
#include <set>
#include <sstream>

namespace atomforge {

struct Candidate {
    int id{0};
    std::string source;         // "prototype" | "solid-solution" | "mc-ordering" | "element"
    std::string label;          // e.g. "L1_2 Cu3Au"
    std::string parent;
    Structure relaxed;
    double x{0};                // fraction of element B
    double e_per_atom{0};       // eV/atom
    double ef{0};               // formation energy eV/atom
    double e_hull{0};           // eV/atom above hull
    double vol_per_atom{0};
    bool converged{false};
    // stability screen (only for screened candidates)
    bool screened{false};
    ElasticResult elastic;
    ThermalCheck thermal;
    PhononCheck phonons;        // computed only with SearchOptions::phonons
    std::string verdict;
};

struct SearchOptions {
    std::vector<double> mc_fractions{0.125, 0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0, 0.75, 0.875};
    std::vector<std::string> mc_parents{"fcc", "bcc", "hcp"};
    int mc_sweeps = 400;           // swap attempts per atom
    int ss_seeds = 3;
    double screen_window = 0.030;  // eV/atom above hull eligible for stability screening
    double md_T = 600;             // K
    int md_steps = 3000;
    bool verbose = true;
    unsigned seed = 2026;
    std::vector<std::string> prototypes;   // ordered prototypes to try, by name prefix ("L1_2", "B2", ...); empty = all
    std::vector<std::string> ss_parents{"fcc", "bcc", "hcp"};
    std::vector<double> ss_fractions{0.25, 0.5, 0.75};
    // Starting volumes per atom of pure A and pure B (A^3), mixed by Vegard's law. Empty: from the Zhou04 table
    // (0.74 r_e^3), which only knows its 17 elements; set this for other elements or potentials.
    std::vector<double> volume_per_atom;
    bool phonons = false;          // add a finite-displacement phonon check to the stability screen
    PhononOptions phonon_opt;
};

struct SearchResult {
    std::string A, B, potential;
    double muA{0}, muB{0};
    std::string refA, refB;
    std::vector<Candidate> candidates;
    std::vector<HullPoint> hull;
    // True when this result is Ni-Al on the built-in Zhou04 EAM, a known failure
    // (docs/EAM_LIMITATIONS.md). Additive: other systems leave it false, and
    // write_report_json emits "eam_known_failure" only when it is true.
    bool eam_known_failure{false};
};

// Ni-Al with the Zhou04 EAM is the known failure in docs/EAM_LIMITATIONS.md.
// Order does not matter. Any other potential, including an external DFT or MACE
// worker, is not this failure.
inline bool eam_known_failure_system(const std::string& A, const std::string& B, const std::string& potential) {
    const bool nial = (A == "Ni" && B == "Al") || (A == "Al" && B == "Ni");
    return nial && potential == "Zhou04-EAM";
}

namespace detail {
inline double vegard_volume(const std::string& A, const std::string& B, double xb) {
    const auto* pa = ZhouEAM::lookup(A); const auto* pb = ZhouEAM::lookup(B);
    const double va = 0.74 * std::pow(pa->re, 3), vb = 0.74 * std::pow(pb->re, 3);
    return (1 - xb) * va + xb * vb;
}
inline std::string formula(const std::string& A, const std::string& B, const Structure& s, int ia, int ib) {
    auto c = s.composition();
    int na = c.count(ia) ? c[ia] : 0, nb = c.count(ib) ? c[ib] : 0;
    int g = std::gcd(na, nb); if (g == 0) g = 1;
    std::ostringstream o;
    if (na) { o << A; if (na / g > 1) o << na / g; }
    if (nb) { o << B; if (nb / g > 1) o << nb / g; }
    return o.str();
}
// 48-site supercells on every parent lattice, so x = 1/8, 1/4, 1/3, 1/2, 2/3, 3/4, 7/8 are all exact.
inline Structure mc_supercell(const std::string& parent, int sp) {
    if (parent == "fcc") return parent_supercell("fcc", 1, sp).supercell(2, 2, 3);   // 4 x 12
    if (parent == "bcc") return parent_supercell("bcc", 1, sp).supercell(2, 3, 4);   // 2 x 24
    return parent_supercell("hcp", 1, sp).supercell(4, 3, 2);                        // 2 x 24
}
} // namespace detail

// Simulated annealing over site occupancies on a fixed (Vegard-scaled, isotropically relaxed) lattice. An occupancy
// without a finite energy is never taken, and every other one is better than a start without one: a NaN would refuse
// every later step, and minus infinity too.
inline Structure mc_ordering(Structure s, const Potential& pot, int ia, int ib, double xb, int sweeps, std::mt19937& rng) {
    randomize_occupancy(s, ia, ib, xb, rng);
    // isotropic volume relaxation at random occupancy gives a sensible lattice for the alloy
    const auto r = relax(s, pot, RelaxOptions{CellMode::Hydrostatic, 5e-3, 500});
    if (r.finite) {   // keep ideal sites; only adopt the relaxed volume, if there is one
        const double v1 = r.s.volume();
        const double f = std::cbrt(v1 / s.volume());
        s.deform(Mat3::diag(f, f, f));
    }
    const int N = int(s.size());
    NeighborList nl;
    double E = pot.evaluate(s, nl).energy;
    if (!std::isfinite(E)) E = std::numeric_limits<double>::infinity();
    std::vector<int> As, Bs;
    for (int i = 0; i < N; ++i) (s.species[i] == ib ? Bs : As).push_back(i);
    if (As.empty() || Bs.empty()) return s;
    std::uniform_int_distribution<int> pa(0, int(As.size()) - 1), pb(0, int(Bs.size()) - 1);
    std::uniform_real_distribution<double> U(0, 1);
    const long total = long(sweeps) * N;
    const double T0 = 0.15, T1 = 0.002;   // eV per atom-swap scale (annealing schedule)
    Structure best = s; double Ebest = E;
    for (long step = 0; step < total; ++step) {
        const double kT = T0 * std::pow(T1 / T0, double(step) / total);
        const int a = pa(rng), b = pb(rng);
        std::swap(s.species[As[a]], s.species[Bs[b]]);
        const double En = pot.evaluate(s, nl).energy;
        if (std::isfinite(En) && (En <= E || U(rng) < std::exp(-(En - E) / kT))) {
            E = En; std::swap(As[a], Bs[b]);
            if (E < Ebest) { Ebest = E; best = s; }
        } else {
            std::swap(s.species[As[a]], s.species[Bs[b]]);
        }
    }
    return best;
}

// The order of a listing: by composition, then by formation energy, with a candidate that has no finite energy after the
// others of its composition.
inline bool listed_before(const Candidate& a, const Candidate& b) {
    if (a.x != b.x) return a.x < b.x;
    if (std::isfinite(a.ef) && std::isfinite(b.ef)) return a.ef < b.ef;
    return std::isfinite(a.ef) && !std::isfinite(b.ef);
}

// Verdict of the stability screen for a screened candidate. With phonons: imaginary modes make it "UNSTABLE (imaginary
// phonons)"; a check that was not assessed (too small a supercell) neither passes nor fails, and the verdict says so.
// The same holds for elastic constants or a heat-and-quench run that are not finite: the candidate is "NOT ASSESSED (...)"
// then, unless another check failed.
inline std::string screen_verdict(const Candidate& c, bool phonons) {
    if (!std::isfinite(c.ef) || !std::isfinite(c.e_hull)) return "NOT ASSESSED (the formation energy is not finite)";
    const bool on_hull = c.e_hull < 1e-4;
    const bool bound = c.ef < -1e-3;
    const bool dyn_bad = phonons && c.phonons.n_imag > 0;
    if (on_hull && bound && c.elastic.mechanically_stable && c.thermal.retained && !dyn_bad)
        return phonons && c.phonons.stable ? "STABLE (on hull, mechanically + thermally + dynamically stable)"
                                           : "STABLE (on hull, mechanically + thermally stable" + std::string(phonons ? "; phonons not assessed" : "") + ")";
    if (bound && c.elastic.mechanically_stable && c.thermal.retained && !dyn_bad)
        return "METASTABLE (near hull" + std::string(!phonons ? "" : (c.phonons.stable ? "; dynamically stable" : "; phonons not assessed")) + ")";
    if (c.elastic.finite && !c.elastic.mechanically_stable) return "UNSTABLE (fails Born criteria)";
    if (c.thermal.finite && !c.thermal.retained) return "UNSTABLE (transforms under MD)";
    if (dyn_bad) return "UNSTABLE (imaginary phonons)";
    if (!bound) return "NOT BOUND (Ef >= 0, phase-separates)";
    return c.elastic.finite ? "NOT ASSESSED (the heat-and-quench run is not finite)" : "NOT ASSESSED (the elastic constants are not finite)";
}

inline SearchResult binary_search(const std::string& A, const std::string& B, const Potential& pot, const SearchOptions& opt = {}) {
    const auto& els = pot.elements();
    if (els.size() != 2 || els[0] != A || els[1] != B)
        throw std::runtime_error("binary_search: the potential's elements must be {" + A + ", " + B + "}");
    if (!opt.volume_per_atom.empty() && (opt.volume_per_atom.size() != 2 || !(opt.volume_per_atom[0] > 0) || !(opt.volume_per_atom[1] > 0)))
        throw std::runtime_error("binary_search: volume_per_atom needs two positive volumes (A, B)");
    if (opt.phonons && !std::isfinite(opt.phonon_opt.imag_tol_THz))   // phonon_check refuses it too, but only after the whole search
        throw std::runtime_error("binary_search: phonon_opt.imag_tol_THz must be finite");
    if (opt.volume_per_atom.empty() && (!ZhouEAM::lookup(A) || !ZhouEAM::lookup(B)))
        throw std::runtime_error("binary_search: no Zhou04 reference volume for " + std::string(ZhouEAM::lookup(A) ? B : A) + "; set volume_per_atom");
    auto vegard = [&](double xb) {
        if (opt.volume_per_atom.empty()) return detail::vegard_volume(A, B, xb);
        return (1 - xb) * opt.volume_per_atom[0] + xb * opt.volume_per_atom[1];
    };
    const int ia = 0, ib = 1;
    SearchResult R; R.A = A; R.B = B; R.potential = pot.name();
    R.eam_known_failure = eam_known_failure_system(A, B, R.potential);
    std::mt19937 rng(opt.seed);
    int next_id = 0;
    auto log = [&](const std::string& m) { if (opt.verbose) std::cerr << m << std::flush; };

    auto add = [&](const std::string& source, const std::string& label, const std::string& parent, Structure s) {
        auto r = relax(std::move(s), pot);
        Candidate c;
        c.id = next_id++; c.source = source; c.parent = parent;
        c.relaxed = r.s; c.converged = r.converged;
        c.x = r.s.fraction(ib);
        c.e_per_atom = r.energy / double(r.s.size());
        c.vol_per_atom = r.s.volume() / double(r.s.size());
        c.label = label + " " + detail::formula(A, B, r.s, ia, ib);
        c.relaxed.label = c.label;
        R.candidates.push_back(std::move(c));
        return R.candidates.size() - 1;
    };

    // 1. elements
    log("[1/6] elemental references\n");
    for (int which : {ia, ib}) {
        const std::string& el = (which == ia) ? A : B;
        double best = 1e9; std::string bestname;
        for (const auto& p : prototypes()) {
            if (p.nB) continue;
            Structure s = p.build(which, which);
            detail::scale_to_volume(s, vegard(which == ib ? 1.0 : 0.0));
            auto k = add("element", p.name, p.parent, s);
            const double e = R.candidates[k].e_per_atom;
            // The one that is missing may be the ground state, and every formation energy below is measured from it.
            if (!std::isfinite(e)) throw std::runtime_error("binary_search: the energy of " + p.name + " " + el + " is not finite, so the reference of " + el + " is not known");
            if (e < best) { best = e; bestname = p.name; }
        }
        (which == ia ? R.muA : R.muB) = best;
        (which == ia ? R.refA : R.refB) = el + " " + bestname;
    }

    // 2. prototypes
    log("[2/6] ordered prototypes\n");
    for (const auto& p : prototypes()) {
        if (p.nB == 0) continue;
        if (!opt.prototypes.empty() && std::none_of(opt.prototypes.begin(), opt.prototypes.end(),
                                                    [&](const std::string& w) { return p.name.rfind(w, 0) == 0; })) continue;
        for (int swapped = 0; swapped < 2; ++swapped) {
            const int a = swapped ? ib : ia, b = swapped ? ia : ib;
            if (p.nA == p.nB && swapped) continue;   // AB-symmetric prototype
            Structure s = p.build(a, b);
            detail::scale_to_volume(s, vegard(s.fraction(ib)));
            add("prototype", p.name.substr(0, p.name.find(' ')), p.parent, s);
        }
    }

    // 3. random solid solutions
    log("[3/6] random solid solutions\n");
    for (const std::string& parent : opt.ss_parents)
        for (double x : opt.ss_fractions) {
            if (opt.ss_seeds < 1) continue;   // nothing to average
            double sumE = 0; std::size_t best_k = R.candidates.size(); double bestE = 1e9;   // the first seed, unless one is lower
            for (int sd = 0; sd < opt.ss_seeds; ++sd) {
                Structure s = detail::mc_supercell(parent, ia);
                randomize_occupancy(s, ia, ib, x, rng);
                detail::scale_to_volume(s, vegard(x));
                auto k = add("solid-solution", "SS-" + parent, parent, s);
                sumE += R.candidates[k].e_per_atom;
                if (R.candidates[k].e_per_atom < bestE) { bestE = R.candidates[k].e_per_atom; best_k = k; }
            }
            // keep a single averaged entry (the representative is the lowest seed; energy = mean)
            Candidate avg = R.candidates[best_k];
            avg.e_per_atom = sumE / opt.ss_seeds;
            avg.converged = avg.converged && std::isfinite(avg.e_per_atom);   // one seed without an energy, and the mean has none
            avg.label = "SS-" + parent + " (avg of " + std::to_string(opt.ss_seeds) + ") " + detail::formula(A, B, avg.relaxed, ia, ib);
            R.candidates.resize(R.candidates.size() - opt.ss_seeds);
            avg.id = next_id++ ;
            R.candidates.push_back(avg);
        }

    // 4. MC ordering
    log("[4/6] Monte Carlo chemical-ordering search");
    for (const auto& parent : opt.mc_parents)
        for (double x : opt.mc_fractions) {
            Structure s = detail::mc_supercell(parent, ia);
            const double nb = x * s.size();
            if (std::abs(nb - std::round(nb)) > 1e-6) continue;
            detail::scale_to_volume(s, vegard(x));
            Structure best = mc_ordering(s, pot, ia, ib, x, opt.mc_sweeps, rng);
            add("mc-ordering", "MC-" + parent, parent, best);
            log(".");
        }
    log("\n");

    // 5. formation energies + hull. A candidate whose energy is not finite stays in the list, but lower_hull leaves it out
    // and it is not screened: its e_hull is NaN.
    log("[5/6] convex hull\n");
    std::vector<HullPoint> pts;
    for (auto& c : R.candidates) {
        c.ef = c.e_per_atom - ((1 - c.x) * R.muA + c.x * R.muB);
        pts.push_back({c.x, c.ef, c.id});
    }
    R.hull = lower_hull(pts);
    for (auto& c : R.candidates) c.e_hull = c.ef - hull_energy_at(R.hull, c.x);

    // 6. stability screen: lowest structure per composition within window, skipping elements
    char kelvin[32];   // not int(opt.md_T): that is undefined for a temperature beyond the range of int
    std::snprintf(kelvin, sizeof kelvin, "%g", opt.md_T);
    log("[6/6] stability screen (elastic + MD at " + std::string(kelvin) + " K" + (opt.phonons ? " + phonons" : "") + ")\n");
    std::map<long, int> best_at_x;
    for (std::size_t k = 0; k < R.candidates.size(); ++k) {
        const auto& c = R.candidates[k];
        if (c.source == "element" || !(c.e_hull <= opt.screen_window)) continue;   // also skips a NaN
        const long key = std::lround(c.x * 1e6);
        if (!best_at_x.count(key) || c.e_hull < R.candidates[best_at_x[key]].e_hull) best_at_x[key] = int(k);
    }
    for (auto& [key, k] : best_at_x) {
        auto& c = R.candidates[k];
        log("   screening " + c.label + "\n");
        c.screened = true;
        c.elastic = elastic_tensor(c.relaxed, pot);
        c.thermal = thermal_check(c.relaxed, pot, opt.md_T, opt.md_steps);
        if (opt.phonons) c.phonons = phonon_check(c.relaxed, pot, opt.phonon_opt);
        c.verdict = screen_verdict(c, opt.phonons);
        // The screen is relative to this potential's own hull. On the known-failure
        // EAM a STABLE line is not evidence the compound exists (issue #28).
        if (R.eam_known_failure)
            c.verdict += " (EAM known failure; not evidence)";
    }
    return R;
}

// The original entry point: the Zhou04 EAM for A and B.
inline SearchResult binary_search(const std::string& A, const std::string& B, const SearchOptions& opt = {}) {
    ZhouEAM pot({A, B});
    return atomforge::binary_search(A, B, static_cast<const Potential&>(pot), opt);
}

} // namespace atomforge
