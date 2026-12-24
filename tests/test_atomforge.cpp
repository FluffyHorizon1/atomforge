// atomforge test suite — analytic derivatives against finite differences, symmetry invariances, relaxation, hull, Born
// stability and the validate path. Same custom CHECK style as qpuforge.
//
//   test_atomforge            run every group
//   test_atomforge <group>    run one group: forces virial invariance relax hull born validate_unit unwrapped md_invariance
//                             nonfinite structure_misc io cli
//   (`io` = writer error paths (a02) + writer round trips; `cli` = argument validation (a01) + the executable end to end)
//   test_atomforge cli <path-to-atomforge-cli>   the `cli` group drives the real executable; it is skipped
//                             when run without a path, and CTest passes $<TARGET_FILE:atomforge_cli>.
//   The CLI `atomforge validate` path is the CTest test named `validate` from ci/actions-ctest, not a group here.
#include "atomforge/atomforge.hpp"
#include "atomforge/lj.hpp"
#include "json_mini.hpp"
#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cctype>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>
namespace fs = std::filesystem;

using namespace atomforge;
static int g_fail = 0, g_pass = 0;
#define CHECK(cond, ...) do { if (cond) { ++g_pass; } else { ++g_fail; std::printf("  FAIL %s:%d  ", __FILE__, __LINE__); std::printf(__VA_ARGS__); std::printf("\n"); } } while (0)

// ---------------------------------------------------------------- helpers
static Structure proto(const std::string& name, int a, int b) {
    for (const auto& p : prototypes()) if (p.name.rfind(name, 0) == 0) return p.build(a, b);
    throw std::runtime_error("no prototype " + name);
}
// Cu/Au structure at a sensible lattice parameter, with seeded random displacements (breaks all symmetry).
static Structure rattled(const std::string& name, int n1, int n2, int n3, double a0, double amp, unsigned seed) {
    Structure s = proto(name, 0, 1).supercell(n1, n2, n3);
    s.deform(Mat3::diag(a0, a0, a0));
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> U(-amp, amp);
    for (auto& r : s.pos) r += Vec3{U(rng), U(rng), U(rng)};
    return s;
}
static double energy(const Structure& s, const Potential& pot) { return evaluate(s, pot).energy; }
static double max_force(const std::vector<Vec3>& f) { double m = 0; for (const auto& v : f) m = std::max(m, norm(v)); return m; }
static Mat3 rotation(const Vec3& axis, double th) {
    const Vec3 u = axis * (1.0 / norm(axis));
    const double c = std::cos(th), s = std::sin(th), t = 1 - c;
    Mat3 R;
    R(0, 0) = t * u.x * u.x + c;       R(0, 1) = t * u.x * u.y - s * u.z; R(0, 2) = t * u.x * u.z + s * u.y;
    R(1, 0) = t * u.x * u.y + s * u.z; R(1, 1) = t * u.y * u.y + c;       R(1, 2) = t * u.y * u.z - s * u.x;
    R(2, 0) = t * u.x * u.z - s * u.y; R(2, 1) = t * u.y * u.z + s * u.x; R(2, 2) = t * u.z * u.z + c;
    return R;
}

// ---------------------------------------------------------------- tests
static void test_forces() {
    std::puts("[forces] analytic forces vs central finite differences of the energy");
    ZhouEAM pot({"Cu", "Au"});
    struct Case { const char* name; Structure s; };
    const Case cases[] = {{"fcc Cu 2x2x1 (16 atoms, rattled)", rattled("A1", 2, 2, 1, 3.61, 0.08, 1)},
                          {"L1_2 Cu3Au 2x1x1 (8 atoms, rattled)", rattled("L1_2", 2, 1, 1, 3.75, 0.08, 2)},
                          {"L1_1 CuAu triclinic 2x2x2 (16 atoms, rattled)", rattled("L1_1", 2, 2, 2, 3.75, 0.06, 3)}};
    const double h = 1e-4;
    for (const auto& c : cases) {
        const auto ev = evaluate(c.s, pot);
        Vec3 fsum{}; for (const auto& f : ev.forces) fsum += f;
        double worst = 0, fscale = max_force(ev.forces);
        const int N = int(c.s.size());
        for (int i = 0; i < N; i += (N > 8 ? 3 : 1)) for (int k = 0; k < 3; ++k) {
            Structure p = c.s, m = c.s;
            p.pos[i][k] += h; m.pos[i][k] -= h;
            const double fd = -(energy(p, pot) - energy(m, pot)) / (2 * h);
            worst = std::max(worst, std::abs(fd - ev.forces[i][k]));
        }
        std::printf("  %-48s max|F|=%.3f eV/A  worst |F_analytic - F_FD| = %.2e  |sum F| = %.2e\n", c.name, fscale, worst, norm(fsum));
        CHECK(fscale > 0.05, "%s: structure is not displaced enough to test forces (max|F| %.3e)", c.name, fscale);
        CHECK(worst < 1e-6, "%s: force vs FD error %.3e", c.name, worst);
        CHECK(norm(fsum) < 1e-10, "%s: net force %.3e (Newton's third law)", c.name, norm(fsum));
    }
}

static void test_virial() {
    std::puts("[virial] analytic virial W = dE/d(eps) vs central finite strain");
    ZhouEAM pot({"Cu", "Au"});
    struct Case { const char* name; Structure s; };
    const Case cases[] = {{"fcc Cu 2x1x1 (8 atoms, rattled)", rattled("A1", 2, 1, 1, 3.55, 0.06, 4)},
                          {"L1_1 CuAu triclinic 2x2x2 (16 atoms, rattled)", rattled("L1_1", 2, 2, 2, 3.70, 0.05, 5)}};
    const double h = 1e-5;
    for (const auto& c : cases) {
        const auto ev = evaluate(c.s, pot);
        double worst = 0, wmax = 0, asym = 0;
        for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) {
            auto strained = [&](double e) {
                Mat3 eps; eps(a, b) += e; if (a != b) eps(b, a) += e;
                Structure s = c.s; s.deform(Mat3::identity() + eps); return s;
            };
            // symmetric strain eps_ab = eps_ba = e changes E by (W_ab + W_ba) e = 2 W_ab e (off-diagonal)
            const double fd = (energy(strained(h), pot) - energy(strained(-h), pot)) / (2 * h) / (a == b ? 1.0 : 2.0);
            worst = std::max(worst, std::abs(fd - ev.virial(a, b)));
            wmax = std::max(wmax, std::abs(ev.virial(a, b)));
            asym = std::max(asym, std::abs(ev.virial(a, b) - ev.virial(b, a)));
        }
        std::printf("  %-48s max|W|=%.3f eV  worst |W_analytic - W_FD| = %.2e  asymmetry %.1e\n", c.name, wmax, worst, asym);
        CHECK(wmax > 0.5, "%s: virial is trivially small (%.3e)", c.name, wmax);
        CHECK(worst < 1e-5 * std::max(1.0, wmax), "%s: virial vs finite strain error %.3e", c.name, worst);
        CHECK(asym < 1e-10, "%s: virial not symmetric (%.3e)", c.name, asym);
    }
    // Stress sign convention: compressed fcc Cu is under compression, i.e. negative-pressure tensor (stress = W/V < 0 means
    // the lattice wants to expand) -> trace of W must be negative when compressed, positive when stretched.
    ZhouEAM cu({"Cu"});
    Structure s = proto("A1", 0, 0);
    s.deform(Mat3::diag(3.45, 3.45, 3.45));
    const double w_comp = evaluate(s, cu).virial(0, 0);
    s.deform(Mat3::diag(3.80 / 3.45, 3.80 / 3.45, 3.80 / 3.45));
    const double w_tens = evaluate(s, cu).virial(0, 0);
    std::printf("  fcc Cu W_xx: %.3f eV at a=3.45 (compressed), %.3f eV at a=3.80 (stretched)\n", w_comp, w_tens);
    CHECK(w_comp < 0 && w_tens > 0, "virial sign convention (tensile positive)");
}

static void test_invariance() {
    std::puts("[invariance] energy under translation, rotation and periodic-image shifts");
    ZhouEAM pot({"Cu", "Au"});
    const Structure s = rattled("L1_1", 2, 2, 2, 3.75, 0.07, 6);
    const auto ref = evaluate(s, pot);
    const double tol = 1e-9 * s.size();

    Structure t = s;
    for (auto& r : t.pos) r += Vec3{0.37, -1.21, 2.05};
    const auto et = evaluate(t, pot);
    double df = 0; for (std::size_t i = 0; i < s.size(); ++i) df = std::max(df, norm(et.forces[i] - ref.forces[i]));
    std::printf("  translation: dE = %.2e eV, max dF = %.2e\n", et.energy - ref.energy, df);
    CHECK(std::abs(et.energy - ref.energy) < tol, "translation dE %.3e", et.energy - ref.energy);
    CHECK(df < 1e-9, "translation changes forces by %.3e", df);

    // rigid rotation of cell + atoms: E invariant, F rotates, virial transforms as R W R^T
    const Mat3 R = rotation({1, 2, -0.5}, 0.83);
    Structure q = s; q.deform(R);
    const auto eq = evaluate(q, pot);
    double dfr = 0; for (std::size_t i = 0; i < s.size(); ++i) dfr = std::max(dfr, norm(eq.forces[i] - R * ref.forces[i]));
    const Mat3 Wr = R * ref.virial * transpose(R);
    double dW = 0; for (int k = 0; k < 9; ++k) dW = std::max(dW, std::abs(eq.virial.m[k] - Wr.m[k]));
    std::printf("  rotation:    dE = %.2e eV, max |F - R F0| = %.2e, max |W - R W0 R^T| = %.2e\n", eq.energy - ref.energy, dfr, dW);
    CHECK(std::abs(eq.energy - ref.energy) < tol, "rotation dE %.3e", eq.energy - ref.energy);
    CHECK(dfr < 1e-9, "forces do not rotate covariantly: %.3e", dfr);
    CHECK(dW < 1e-9, "virial does not rotate covariantly: %.3e", dW);

    // move atoms by whole lattice vectors (PBC images of the same crystal), then wrap back into the cell.
    // (Evaluating the shifted, unwrapped structure directly is covered by test_unwrapped.)
    Structure im = s;
    for (std::size_t i = 0; i < im.size(); ++i) {
        const int a = int(i % 5) - 2, b = int((i / 5) % 3) - 1, c = int(i % 2) ? 3 : -2;
        im.pos[i] += s.cell.row(0) * a + s.cell.row(1) * b + s.cell.row(2) * c;
    }
    im.wrap();
    const auto ei = evaluate(im, pot);
    double dfi = 0; for (std::size_t i = 0; i < s.size(); ++i) dfi = std::max(dfi, norm(ei.forces[i] - ref.forces[i]));
    std::printf("  image shift + wrap(): dE = %.2e eV, max dF = %.2e\n", ei.energy - ref.energy, dfi);
    CHECK(std::abs(ei.energy - ref.energy) < tol, "image-shift dE %.3e", ei.energy - ref.energy);
    CHECK(dfi < 1e-9, "image shift changes forces by %.3e", dfi);

    // supercell consistency: E(2x1x1 of a primitive-ish cell) = 2 E(cell), and the same cell expressed with a different lattice basis
    Structure p = proto("A1", 0, 0); p.deform(Mat3::diag(3.60, 3.60, 3.60));
    ZhouEAM cu({"Cu"});
    const double e1 = energy(p, cu) / p.size(), e2 = energy(p.supercell(2, 1, 1), cu) / (2 * p.size()), e3 = energy(p.supercell(2, 2, 2), cu) / (8 * p.size());
    std::printf("  supercells: E/atom = %.8f (1x1x1)  %.8f (2x1x1)  %.8f (2x2x2)\n", e1, e2, e3);
    CHECK(std::abs(e1 - e2) < 1e-9 && std::abs(e1 - e3) < 1e-9, "energy per atom depends on supercell size");
}

// Regression test for a fixed bug: NeighborList::build used to scan only images up to ceil((rc+skin)/width) around the home
// cell, so it silently dropped pairs when atoms were not in (or very near) the home cell: offsets of 2+ cells in a 7 A cell,
// or of just 0/1 cells between atoms in a small triclinic cell. The energy then depended on how far an atom had drifted.
// The image range now grows with the spread of the atoms' fractional coordinates.
static void test_unwrapped() {
    std::puts("[unwrapped] energy and forces of atoms displaced by whole lattice vectors (no wrap)");
    ZhouEAM cu({"Cu"});
    Structure s = proto("A1", 0, 0).supercell(2, 2, 2);
    s.deform(Mat3::diag(3.6148, 3.6148, 3.6148));
    const auto ref = evaluate(s, cu);
    const double e0 = ref.energy;
    for (int k : {-3, -2, 2, 3, 7}) {
        Structure t = s; t.pos[0] += s.cell.row(0) * k;
        const auto ev = evaluate(t, cu);
        const double d = ev.energy - e0;
        double df = 0; for (std::size_t i = 0; i < s.size(); ++i) df = std::max(df, norm(ev.forces[i] - ref.forces[i]));
        std::printf("  atom 0 shifted by %2d lattice vectors: dE = %.3e eV, max dF = %.2e eV/A\n", k, d, df);
        CHECK(std::abs(d) < 1e-9, "energy changed by %.3e eV after shifting one atom by %d lattice vectors", d, k);
        CHECK(df < 1e-9, "forces changed by %.3e eV/A after shifting one atom by %d lattice vectors", df, k);
    }
    // also in a small triclinic cell, where even a single-cell offset between atoms is not enough to be safe
    const Structure q = rattled("L1_1", 2, 2, 2, 3.75, 0.07, 6);
    ZhouEAM pot({"Cu", "Au"});
    Structure im = q;
    for (std::size_t i = 0; i < im.size(); ++i) im.pos[i] += q.cell.row(0) * int(i % 2) - q.cell.row(1) * int((i / 2) % 2) + q.cell.row(2) * int((i / 4) % 2);
    const double d = energy(im, pot) - energy(q, pot);
    std::printf("  triclinic CuAu, atoms offset by 0/1 lattice vectors: dE = %.3e eV\n", d);
    CHECK(std::abs(d) < 1e-9, "energy changed by %.3e eV after offsetting atoms by 0/1 lattice vectors", d);
    // every atom shifted by a different, larger offset, in both a cubic and the triclinic cell
    Structure big = q;
    for (std::size_t i = 0; i < big.size(); ++i) big.pos[i] += q.cell.row(0) * (int(i % 5) - 2) + q.cell.row(1) * (int(i % 3) - 1) + q.cell.row(2) * ((i % 2) ? 4 : -3);
    const double db = energy(big, pot) - energy(q, pot);
    std::printf("  triclinic CuAu, atoms offset by up to 4 lattice vectors: dE = %.3e eV\n", db);
    CHECK(std::abs(db) < 1e-9, "energy changed by %.3e eV after offsetting atoms by up to 4 lattice vectors", db);
    // wrapped configurations must be unaffected: wrap() of the shifted structures gives the same energy
    Structure bw = big; bw.wrap();
    CHECK(std::abs(energy(bw, pot) - energy(q, pot)) < 1e-9, "wrapped copy of the shifted structure has a different energy");
}

// MD energy must not depend on which periodic image each atom started in. Shifts of +-1 cell stay in place; shifts of 3-6 cells
// make run_md wrap atoms back (it wraps atoms that are more than one cell outside the home cell).
static void test_md_invariance() {
    std::puts("[md_invariance] run_md results are invariant under per-atom lattice-vector shifts of the start structure");
    ZhouEAM cu({"Cu"});
    Structure s = proto("A1", 0, 0).supercell(2, 2, 2);
    s.deform(Mat3::diag(3.6148, 3.6148, 3.6148));
    std::mt19937 rng(5);
    std::uniform_real_distribution<double> U(-0.05, 0.05);
    for (auto& r : s.pos) r += Vec3{U(rng), U(rng), U(rng)};
    MDOptions o; o.T = 600; o.steps = 300; o.seed = 3;
    const auto ref = run_md(s, cu, o);
    struct Case { const char* name; int lo, span; };
    for (const Case& c : {Case{"shifts -1..1 cells (kept unwrapped)", -1, 3}, Case{"shifts 3..6 cells (wrapped by run_md)", 3, 4}}) {
        Structure t = s;
        for (std::size_t i = 0; i < t.size(); ++i)
            t.pos[i] += s.cell.row(0) * (c.lo + int(i % c.span)) + s.cell.row(1) * (c.lo + int((i / 2) % c.span)) - s.cell.row(2) * (c.lo + int((i / 3) % c.span));
        const auto md = run_md(t, cu, o);
        // final positions agree modulo a lattice vector
        const Mat3 inv_t = transpose(inverse(ref.final.cell));
        double dpos = 0;
        for (std::size_t i = 0; i < s.size(); ++i) {
            Vec3 f = inv_t * (md.final.pos[i] - ref.final.pos[i]);
            for (int k = 0; k < 3; ++k) f[k] -= std::round(f[k]);
            dpos = std::max(dpos, norm(transpose(ref.final.cell) * f));
        }
        std::printf("  %-40s <Epot> %.8f vs %.8f eV/atom, <T> %.3f vs %.3f K, <P> %.4f vs %.4f GPa, rms_disp %.6f vs %.6f, max dpos %.1e A\n",
                    c.name, md.mean_epot_per_atom, ref.mean_epot_per_atom, md.mean_T, ref.mean_T, md.mean_P_GPa, ref.mean_P_GPa, md.rms_disp, ref.rms_disp, dpos);
        CHECK(std::abs(md.mean_epot_per_atom - ref.mean_epot_per_atom) < 1e-8, "%s: mean Epot differs by %.3e eV/atom", c.name, md.mean_epot_per_atom - ref.mean_epot_per_atom);
        CHECK(std::abs(md.mean_T - ref.mean_T) < 1e-6, "%s: mean T differs by %.3e K", c.name, md.mean_T - ref.mean_T);
        CHECK(std::abs(md.mean_P_GPa - ref.mean_P_GPa) < 1e-6, "%s: mean P differs by %.3e GPa", c.name, md.mean_P_GPa - ref.mean_P_GPa);
        CHECK(std::abs(md.rms_disp - ref.rms_disp) < 1e-6, "%s: rms displacement differs by %.3e A", c.name, md.rms_disp - ref.rms_disp);
        CHECK(dpos < 1e-6, "%s: final positions differ by %.3e A (mod lattice)", c.name, dpos);
    }
    // sanity: the control must actually move atoms, otherwise the comparison proves nothing
    CHECK(ref.rms_disp > 0.01, "MD barely moved the atoms (rms displacement %.3e A)", ref.rms_disp);
}

static void test_relax() {
    std::puts("[relax] FIRE convergence on small cells");
    ZhouEAM cu({"Cu"});
    // 1. perfect fcc Cu, started 3% off in lattice constant: full cell relaxation must find the equilibrium a0
    {
        Structure s = proto("A1", 0, 0);
        s.deform(Mat3::diag(3.72, 3.72, 3.72));
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = relax(s, cu);
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        const double a = std::cbrt(r.s.volume());
        double smax = 0; for (int k = 0; k < 9; ++k) smax = std::max(smax, std::abs(r.stress_GPa.m[k]));
        std::printf("  fcc Cu from a=3.72: converged=%d in %d steps (%.2f s), a=%.5f A, E=%.5f eV/atom, max|stress|=%.2e GPa\n", r.converged,
                    r.steps, secs, a, r.energy / s.size(), smax);
        CHECK(r.converged, "fcc relax did not converge in %d steps", r.steps);
        CHECK(std::abs(a - 3.6148) < 2e-3, "a0 = %.5f, expected 3.6148 (Zhou04 Cu)", a);
        CHECK(smax < 0.05, "residual stress %.3e GPa", smax);
        CHECK(std::abs(r.energy / s.size() + 3.54) < 0.01, "Ec = %.5f eV/atom, expected -3.54", r.energy / s.size());
        // 2. lower energy than the starting point, and independent re-evaluation confirms the force criterion
        CHECK(r.energy < energy(s, cu) - 1e-3, "relaxation did not lower the energy");
    }
    // 2. rattled L1_2 Cu3Au: atoms-only (fixed cell) then full relax; check the final forces independently
    {
        ZhouEAM pot({"Cu", "Au"});
        Structure s = proto("L1_2", 0, 1);
        s.deform(Mat3::diag(3.78, 3.78, 3.78));
        std::mt19937 rng(11);
        std::uniform_real_distribution<double> U(-0.1, 0.1);
        for (auto& r : s.pos) r += Vec3{U(rng), U(rng), U(rng)};
        const double e0 = energy(s, pot);
        RelaxOptions fixed; fixed.cell = CellMode::Fixed; fixed.fmax = 1e-4;
        const auto rf = relax(s, pot, fixed);
        const double fres = max_force(evaluate(rf.s, pot).forces);
        std::printf("  L1_2 Cu3Au rattled, fixed cell: E %.5f -> %.5f eV, %d steps, residual max|F| = %.2e eV/A\n", e0, rf.energy, rf.steps, fres);
        CHECK(rf.converged, "fixed-cell relax did not converge");
        CHECK(rf.energy < e0 - 1e-3, "no energy decrease");
        CHECK(fres < 1.5e-4, "independent force check: max|F| = %.3e after relax to 1e-4", fres);
        // atoms must be back on the perfect L1_2 sites: nearest-neighbour distance a/sqrt(2) for all pairs of the fcc sublattice
        const double a = std::cbrt(rf.s.volume());
        double dmin = 1e9;
        for (std::size_t i = 0; i < rf.s.size(); ++i) for (std::size_t j = i + 1; j < rf.s.size(); ++j) {
            Vec3 d = rf.s.to_frac(rf.s.pos[j] - rf.s.pos[i]);
            for (int k = 0; k < 3; ++k) d[k] -= std::round(d[k]);
            dmin = std::min(dmin, norm(rf.s.to_cart(d)));
        }
        CHECK(std::abs(dmin - a / std::sqrt(2.0)) < 1e-3, "nearest-neighbour distance %.5f, expected %.5f", dmin, a / std::sqrt(2.0));
        const auto rc = relax(rf.s, pot);
        std::printf("  L1_2 Cu3Au full cell:  a=%.5f A (expt/paper-quoted 3.750), E=%.5f eV/atom, %d steps, converged=%d\n", std::cbrt(rc.s.volume()),
                    rc.energy / rc.s.size(), rc.steps, rc.converged);
        CHECK(rc.converged, "full relax did not converge");
        CHECK(std::abs(std::cbrt(rc.s.volume()) - 3.750) < 0.02, "Cu3Au-type a = %.4f", std::cbrt(rc.s.volume()));
    }
    // 3. external pressure: at +5 GPa the cell must shrink, enthalpy must be reported with the pV term
    {
        Structure s = proto("A1", 0, 0); s.deform(Mat3::diag(3.62, 3.62, 3.62));
        const auto r0 = relax(s, cu);
        RelaxOptions po; po.pressure_GPa = 5.0;
        const auto rp = relax(s, cu, po);
        const double pV = 5.0 / units::eV_per_A3_to_GPa * rp.s.volume();
        std::printf("  fcc Cu at 5 GPa: V %.4f -> %.4f A^3, H-E = %.4f eV (pV = %.4f)\n", r0.s.volume(), rp.s.volume(), rp.enthalpy - rp.energy, pV);
        CHECK(r0.converged && rp.converged, "pressure relax did not converge");
        CHECK(rp.s.volume() < r0.s.volume(), "cell did not shrink under pressure");
        CHECK(std::abs(rp.enthalpy - rp.energy - pV) < 1e-6, "enthalpy != E + pV");
    }
}

static void test_hull() {
    std::puts("[hull] lower convex hull and a reduced Cu-Au search");
    // synthetic points with a known answer
    std::vector<HullPoint> pts = {{0, 0, 0}, {1, 0, 1}, {0.25, -0.10, 2}, {0.5, -0.05, 3} /* above hull */, {0.75, -0.08, 4}, {0.5, -0.12, 5}, {0.25, -0.02, 6}};
    const auto h = lower_hull(pts);
    std::printf("  synthetic hull ids:");
    for (const auto& p : h) std::printf(" %d", p.id);
    std::printf("\n");
    // (0.75, -0.08) lies below the chord (0.5,-0.12)-(1,0) (= -0.06), so it is a vertex; ids 3 and 6 are above the hull
    CHECK(h.size() == 5 && h[0].id == 0 && h[1].id == 2 && h[2].id == 5 && h[3].id == 4 && h[4].id == 1, "synthetic hull vertices wrong (size %zu)", h.size());
    bool convex = true;
    for (std::size_t k = 1; k + 1 < h.size(); ++k)
        convex &= (h[k].x - h[k - 1].x) * (h[k + 1].ef - h[k - 1].ef) - (h[k].ef - h[k - 1].ef) * (h[k + 1].x - h[k - 1].x) > 0;
    CHECK(convex, "hull is not strictly convex");
    CHECK(std::abs(hull_energy_at(h, 0.25) + 0.10) < 1e-12 && std::abs(hull_energy_at(h, 0.0)) < 1e-12 && std::abs(hull_energy_at(h, 1.0)) < 1e-12,
          "hull energy at vertices");
    CHECK(std::abs(hull_energy_at(h, 0.375) + 0.11) < 1e-12, "hull energy interpolation: %.6f", hull_energy_at(h, 0.375));
    for (const auto& p : pts) CHECK(p.ef - hull_energy_at(h, p.x) > -1e-12, "point %d below the hull", p.id);

    // reduced real search (fcc only, one composition, short MC/MD) — pipeline sanity, not a physics benchmark
    SearchOptions o;
    o.verbose = false; o.mc_parents = {"fcc"}; o.mc_fractions = {0.25, 0.5}; o.mc_sweeps = 20; o.ss_seeds = 1; o.md_steps = 200;
    const auto t0 = std::chrono::steady_clock::now();
    const auto R = binary_search("Cu", "Au", o);
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    double min_ehull = 1e9, min_ef = 1e9, el_min[2] = {1e9, 1e9}, el_lowest = 1e9; int nscreened = 0; bool l12 = false;
    for (const auto& c : R.candidates) {
        min_ehull = std::min(min_ehull, c.e_hull); min_ef = std::min(min_ef, c.ef);
        if (c.source == "element") { el_min[c.x > 0.5] = std::min(el_min[c.x > 0.5], c.ef); el_lowest = std::min(el_lowest, c.ef); }
        nscreened += c.screened;
        if (c.source == "prototype" && c.label.rfind("L1_2 Cu3Au", 0) == 0) { l12 = true; CHECK(c.ef < -0.03, "Cu3Au L1_2 Ef = %.4f eV/atom, expected clearly negative", c.ef); }
    }
    std::printf("  Cu-Au search: %zu candidates, %zu hull vertices, %d screened, min Ehull %.2e, min Ef %.4f eV/atom (%.1f s)\n", R.candidates.size(),
                R.hull.size(), nscreened, min_ehull, min_ef, secs);
    CHECK(l12, "L1_2 Cu3Au not among candidates");
    CHECK(min_ehull > -1e-9, "a candidate lies below the hull (%.3e)", min_ehull);
    CHECK(R.hull.size() >= 3, "hull has no intermediate compound");
    CHECK(R.hull.front().x == 0 && R.hull.back().x == 1 && std::abs(R.hull.front().ef) < 1e-12 && std::abs(R.hull.back().ef) < 1e-12, "hull end points");
    // each element has three trial lattices; the lowest defines the reference (Ef = 0), the others are >= 0
    CHECK(std::abs(el_min[0]) < 1e-9 && std::abs(el_min[1]) < 1e-9 && el_lowest > -1e-9, "elemental references: lowest Ef = %.3e / %.3e", el_min[0], el_min[1]);
    CHECK(nscreened > 0, "no candidate was stability-screened");
}

static void test_born() {
    std::puts("[born] elastic tensor and Born stability");
    ZhouEAM cu({"Cu"});
    Structure s = proto("A1", 0, 0);
    s.deform(Mat3::diag(3.62, 3.62, 3.62));
    const auto r = relax(s, cu, RelaxOptions{CellMode::Full, 1e-5, 6000});
    CHECK(r.converged, "tight fcc relax did not converge");
    const auto el = elastic_tensor(r.s, cu);
    const auto& C = el.C;
    std::printf("  fcc Cu: C11=%.1f C12=%.1f C44=%.1f GPa  B=%.1f G=%.1f  min eig %.1f  stable=%d  (expt 168 / 121 / 75)\n", C[0][0], C[0][1], C[3][3],
                el.bulk_voigt, el.shear_voigt, el.eigen[0], el.mechanically_stable);
    CHECK(el.mechanically_stable, "fcc Cu must be Born-stable");
    CHECK(C[0][0] - C[0][1] > 0 && C[0][0] + 2 * C[0][1] > 0 && C[3][3] > 0, "cubic Born criteria C11>|C12|, C11+2C12>0, C44>0");
    CHECK(C[0][0] > 150 && C[0][0] < 210, "C11 = %.1f GPa", C[0][0]);
    CHECK(C[0][1] > 90 && C[0][1] < 150, "C12 = %.1f GPa", C[0][1]);
    CHECK(C[3][3] > 60 && C[3][3] < 100, "C44 = %.1f GPa", C[3][3]);
    // cubic symmetry of the tensor
    CHECK(std::abs(C[0][0] - C[1][1]) < 0.5 && std::abs(C[1][1] - C[2][2]) < 0.5 && std::abs(C[0][1] - C[1][2]) < 0.5 && std::abs(C[3][3] - C[4][4]) < 0.5 &&
          std::abs(C[4][4] - C[5][5]) < 0.5, "tensor lacks cubic symmetry");
    CHECK(std::abs(C[0][3]) < 0.5 && std::abs(C[0][4]) < 0.5 && std::abs(C[3][4]) < 0.5, "spurious cubic off-block terms");
    const double Bk = (C[0][0] + 2 * C[0][1]) / 3;
    CHECK(std::abs(el.bulk_voigt - Bk) < 0.5, "Voigt bulk modulus %.2f vs (C11+2C12)/3 = %.2f", el.bulk_voigt, Bk);
    // bulk modulus independently from the energy-volume curve E(V): B = V d2E/dV2
    {
        const double V0 = r.s.volume(), dv = 0.01 * V0;
        auto Ev = [&](double V) { Structure t = r.s; const double f = std::cbrt(V / V0); t.deform(Mat3::diag(f, f, f)); return energy(t, cu); };
        const double B_ev = V0 * (Ev(V0 + dv) - 2 * Ev(V0) + Ev(V0 - dv)) / (dv * dv) * units::eV_per_A3_to_GPa;
        std::printf("  bulk modulus: %.2f GPa (elastic tensor) vs %.2f GPa (E-V curve)\n", Bk, B_ev);
        CHECK(std::abs(B_ev - Bk) / Bk < 0.02, "B from E(V) %.2f vs from C_ij %.2f", B_ev, Bk);
    }
    // negative control: bcc Cu (a known mechanically unstable phase for fcc metals) must fail the Born test
    Structure b = proto("A2", 0, 0);
    b.deform(Mat3::diag(2.87, 2.87, 2.87));
    const auto rb = relax(b, cu, RelaxOptions{CellMode::Full, 1e-5, 6000});
    const auto eb = elastic_tensor(rb.s, cu);
    std::printf("  bcc Cu: C11=%.1f C12=%.1f C44=%.1f GPa  C'=(C11-C12)/2=%.1f  min eig %.1f  stable=%d\n", eb.C[0][0], eb.C[0][1], eb.C[3][3],
                (eb.C[0][0] - eb.C[0][1]) / 2, eb.eigen[0], eb.mechanically_stable);
    CHECK(!eb.mechanically_stable && eb.C[0][0] < eb.C[0][1], "bcc Cu should be Born-unstable (C11 < C12)");
}

static void test_validate_unit() {
    std::puts("[validate_unit] element validation logic, pass and fail paths");
    // pass path on a subset (the full 17-element table is exercised by the CLI test, 'atomforge validate')
    std::vector<ElementRef> good;
    for (const char* e : {"Cu", "Fe", "Mg"}) for (const auto& r : reference_elements()) if (!std::strcmp(r.el, e)) good.push_back(r);
    const auto S = validate_elements(good, nullptr);
    std::printf("  subset Cu Fe Mg: gs %d/%d, lattice %d/%d, max |err| %.2f%%, passed=%d\n", S.gs_ok, S.n, S.lattice_ok, S.n, S.max_abs_err_pct, S.passed());
    CHECK(S.n == 3 && S.passed(), "good references must pass");
    CHECK(S.max_abs_err_pct < 0.75, "lattice error %.3f%% larger than the 0.75%% claimed in the README", S.max_abs_err_pct);
    // wrong ground state -> fails
    auto bad_gs = good; bad_gs[0].gs = "bcc";
    const auto G = validate_elements(bad_gs, nullptr);
    CHECK(!G.passed() && G.gs_ok == 2, "wrong ground state must fail (gs_ok=%d)", G.gs_ok);
    // wrong lattice constant (+3%) -> fails, ground state still fine
    auto bad_a = good; bad_a[1].a *= 1.03;
    const auto L = validate_elements(bad_a, nullptr);
    CHECK(!L.passed() && L.gs_ok == 3 && L.lattice_ok == 2, "wrong lattice constant must fail (gs_ok=%d lattice_ok=%d)", L.gs_ok, L.lattice_ok);
    CHECK(L.max_abs_err_pct > 2.5, "reported lattice error %.2f%%", L.max_abs_err_pct);
    // just inside the tolerance still passes
    auto edge = good; edge[0].a /= 1 + 0.5 * validate_lattice_tol_pct / 100;
    CHECK(validate_elements(edge, nullptr).passed(), "error inside tolerance must pass");
    // reference table sanity
    CHECK(reference_elements().size() == 17, "reference table has %zu elements, expected 17", reference_elements().size());
    for (const auto& r : reference_elements()) CHECK(ZhouEAM::lookup(r.el) != nullptr, "%s has no Zhou04 parameters", r.el);
}

// ---------------------------------------------------------------- cli: unknown / invalid search arguments must fail fast (a01)
static std::string atomforge_exe() {
    char buf[4096];
    const ssize_t n = ::readlink("/proc/self/exe", buf, sizeof(buf) - 1);
    if (n > 0) {
        buf[n] = 0;
        const fs::path p = fs::path(buf).parent_path() / "atomforge";
        if (fs::exists(p)) return p.string();
    }
    if (fs::exists("./atomforge")) return "./atomforge";
    return "atomforge";
}
static int run_cli(const std::string& args, std::string& out, int timeout_s = 3) {
    const std::string cmd = "/usr/bin/timeout " + std::to_string(timeout_s) + "s '" + atomforge_exe() + "' " + args + " 2>&1";
    out.clear();
    FILE* fp = popen(cmd.c_str(), "r");
    if (!fp) return 127;
    char buf[512];
    while (fgets(buf, sizeof(buf), fp)) out += buf;
    const int st = pclose(fp);
    if (st == -1) return 127;
    if (WIFEXITED(st)) return WEXITSTATUS(st);
    return 128;
}
static void test_cli_args() {
    std::puts("[cli] unknown, missing, non-numeric and out-of-range search arguments exit non-zero without starting a search");
    std::string out;
    int st = run_cli("", out);
    CHECK(st == 1 && out.find("search") != std::string::npos, "no args: status %d", st);
    st = run_cli("search Cu Au --quik", out);
    CHECK(st == 1 && out.find("unknown option") != std::string::npos, "--quik typo: status %d out='%s'", st, out.c_str());
    CHECK(out.find("[1/") == std::string::npos, "--quik must not start a search");
    st = run_cli("search Cu Au --T abc", out);
    CHECK(st == 1 && out.find("error:") != std::string::npos, "--T abc: status %d out='%s'", st, out.c_str());
    st = run_cli("search Cu Au --md-steps", out);
    CHECK(st == 1 && out.find("requires a value") != std::string::npos, "--md-steps missing: status %d out='%s'", st, out.c_str());
    st = run_cli("search Cu Au --T", out);
    CHECK(st == 1 && out.find("requires a value") != std::string::npos, "--T missing: status %d", st);
    st = run_cli("search Cu Au --out", out);
    CHECK(st == 1 && out.find("requires a value") != std::string::npos, "--out missing: status %d", st);
    st = run_cli("search Cu Au --md-steps -5", out);
    CHECK(st == 1 && out.find("error:") != std::string::npos, "--md-steps -5: status %d out='%s'", st, out.c_str());
    st = run_cli("search Cu Au --mc-sweeps 0", out);
    CHECK(st == 1 && out.find("error:") != std::string::npos, "--mc-sweeps 0: status %d out='%s'", st, out.c_str());
    st = run_cli("search Cu Au --T 0", out);
    CHECK(st == 1, "--T 0 (not > 0): status %d", st);
    const fs::path dir = fs::temp_directory_path() / ("atomforge_test_args_" + std::to_string(::getpid()));
    fs::create_directories(dir);
    // A number that is not finite is refused where it has no meaning. 1e999 is one too: it does not fit a double. A list
    // of numbers has exactly as many as it asks for, each of them a whole number text: "1e" is not 1.
    for (const char* bad : {"search Cu Au --T inf", "search Cu Au --T -inf", "search Cu Au --T nan", "search Cu Au --T 1e999", "search Cu Au --T 600K", "search Cu Au --volume inf,17",
                            "search Cu Au --volume 12,1e999", "search Cu Au --volume nan,17", "search Cu Au --volume 1e,17", "search Cu Au --volume 12", "search Cu Au --volume 12,",
                            "search Cu Au --volume ,17", "search Cu Au --volume 12,17,3", "search Cu Au --volume 12,17x", "search Cu Au --volume -12,17", "relax A1 Cu --volume inf",
                            "relax A1 Cu --volume nan", "relax A1 Cu --fmax inf", "relax A1 Cu --fmax 1e-3x", "relax A1 Ar --volume 40 --potential lj:", "relax A1 Ar --volume 40 --potential lj:inf,3.4,8.5", "relax A1 Ar --volume 40 --potential lj:0.0104,3.4,inf",
                            "relax A1 Ar --volume 40 --potential lj:1e200,3.4,8.5", "relax A1 Ar --volume 40 --potential lj:-1,3.4,8.5", "relax A1 Ar --volume 40 --potential lj:1e,3.4,8.5",
                            "relax A1 Ar --volume 40 --potential lj:0.0104,3.4", "relax A1 Ar --volume 40 --potential lj:0.0104,,8.5", "relax A1 Ar --volume 40 --potential lj:0.0104,3.4,8.5,1",
                            "relax A1 Ar --volume 40 --potential lj:0.0104,3.4,3", "search Ar Kr --volume 38,38 --potential lj:0.0104,3.4,inf"}) {
        // a program that takes the argument writes its results into `dir`, and not over those of the current directory
        st = run_cli(std::string(bad) + (bad[0] == 's' ? " --out '" + dir.string() + "'" : ""), out);
        CHECK(st == 1 && out.find("error:") != std::string::npos && out.find("finite") != std::string::npos && out.find("[1/") == std::string::npos && out.find("E = ") == std::string::npos,
              "%s: status %d out='%s'", bad, st, out.c_str());
    }
    // for the two worker deadlines infinity means "no deadline" and stays accepted
    st = run_cli("relax A1 Cu --no-elastic --worker-timeout inf --worker-hello-timeout inf", out);
    CHECK(st == 0 && out.find(" Cu: E = ") != std::string::npos, "relax with --worker-timeout inf: status %d out='%s'", st, out.c_str());
    st = run_cli("search Cu Au --worker-timeout inf --T", out);   // parsed, then stopped by the next argument
    CHECK(st == 1 && out.find("--T requires a value") != std::string::npos, "search --worker-timeout inf: status %d out='%s'", st, out.c_str());
    st = run_cli("search Cu Au --volume 1.2e1,17 --T", out);
    CHECK(st == 1 && out.find("--T requires a value") != std::string::npos, "search --volume 1.2e1,17: status %d out='%s'", st, out.c_str());
    st = run_cli("relax A1 Ar --volume 40 --no-elastic --potential lj:1.04e-2,3.4,8.5", out);
    CHECK(st == 0 && out.find(" Ar: E = -0.07762 eV/atom") != std::string::npos, "relax with lj:1.04e-2,3.4,8.5: status %d out='%s'", st, out.c_str());
    // Numbers that are finite and still give none: the run stops with an error and prints no result. A volume of 1e308
    // times four atoms overflows, and so do the squares of the forces when a well 1e153 eV deep is compressed.
    for (const char* v : {"1e308", "1e240"}) {
        st = run_cli(std::string("relax A1 Cu --no-elastic --volume ") + v, out);
        CHECK(st == 2 && out.find("error: no cell can be set to a volume of 1e+") != std::string::npos && out.find("E = ") == std::string::npos, "relax --volume %s: status %d out='%s'", v, st, out.c_str());
    }
    st = run_cli("relax A1 Ar --volume 10 --potential lj:1e153,3.4,8.5", out);
    CHECK(st == 2 && out.find("error: the relaxation stopped after ") != std::string::npos && out.find("is not finite") != std::string::npos && out.find("E = ") == std::string::npos && out.find("C11") == std::string::npos,
          "relax with a well depth of 1e153 eV: status %d out='%s'", st, out.c_str());
    // a relaxation that is finite and only not converged is printed as such, and elastic constants without a result too
    st = run_cli("relax A1 Cu --no-elastic --fmax 1e-15", out);
    CHECK(st == 0 && out.find("Cu: E = -3.5") != std::string::npos && out.find("(NOT converged)") != std::string::npos, "relax --fmax 1e-15: status %d out='%s'", st, out.c_str());
    // This worker gives no forces, and a virial of 1e307 eV or minus that, the other sign for every second pair of requests:
    // elastic_tensor makes two for each strained cell, and the difference of two such stresses overflows.
    std::ofstream(dir / "worker.sh") << "read hello; echo '{\"protocol\":1}'; n=0; f='[0,0,0]'\n"
                                        "while read request; do\n"
                                        "  n=$((n+1)); case $((n/2%2)) in 0) v=1e307;; *) v=-1e307;; esac\n"
                                        "  echo \"{\\\"id\\\":$n,\\\"energy\\\":-1,\\\"forces\\\":[$f,$f,$f,$f],\\\"virial\\\":[[$v,0,0],[0,$v,0],[0,0,$v]]}\"\n"
                                        "done\n";
    st = run_cli("relax A1 Ar --volume 40 --cell fixed --elastic --worker-log '" + (dir / "worker.log").string() + "' --potential \"external:sh '" + (dir / "worker.sh").string() + "'\"", out);
    CHECK(st == 0 && out.find("C11=-inf") != std::string::npos && out.find("-> not assessed (not finite)") != std::string::npos && out.find("Born-") == std::string::npos, "relax with elastic constants that overflow: status %d out='%s'", st, out.c_str());
    // The two volumes belong to A and B in this order: at 500 A^3/atom argon has no neighbours and no energy, and krypton at
    // 38 has some. The progress line says 3e+09 K, which the int it was printed as cannot hold.
    st = run_cli("search Ar Kr --potential lj --volume 500,38 --prototypes L1_2 --no-ss --no-mc --md-steps 1 --T 3e9 --out '" + dir.string() + "'", out, 30);
    fs::remove_all(dir);
    CHECK(st == 0 && out.find("refs: Ar A1 (fcc) (0.0000 eV), Kr A3 (hcp) (-0.0777 eV)") != std::string::npos && out.find("(elastic + MD at 3e+09 K)") != std::string::npos, "search --volume 500,38 --T 3e9: status %d out='%s'", st, out.c_str());
}

// ---------------------------------------------------------------- io: writers must report stream errors (a02)
static void test_io_errors() {
    std::puts("[io] write_poscar / write_extxyz / write_report_json throw when the path cannot be written");
    const Structure s = proto("A1", 0, 0);
    const std::vector<std::string> els{"Cu"};
    const char* bad = "/nonexistent-dir-atomforge-a02/x";
    auto expect_throw = [&](auto&& fn, const char* what) {
        bool threw = false; std::string msg;
        try { fn(); } catch (const std::runtime_error& e) { threw = true; msg = e.what(); }
        CHECK(threw && msg.find("cannot write") != std::string::npos, "%s: threw=%d msg='%s'", what, threw, msg.c_str());
    };
    expect_throw([&]{ write_poscar(std::string(bad) + ".POSCAR", s, els); }, "write_poscar");
    expect_throw([&]{ write_extxyz(std::string(bad) + ".xyz", s, els); }, "write_extxyz");
    SearchResult R; R.A = "Cu"; R.B = "Au";
    expect_throw([&]{ write_report_json(std::string(bad) + ".json", R); }, "write_report_json");
    // a writable path still succeeds and leaves a file
    const fs::path ok = fs::temp_directory_path() / ("atomforge-a02-ok-" + std::to_string(::getpid()) + ".POSCAR");   // this process's own
    write_poscar(ok.string(), s, els);
    CHECK(fs::file_size(ok) > 0, "successful POSCAR write");
    fs::remove(ok);
}

// ---------------------------------------------------------------- test-side helpers for io / cli
static fs::path scratch_dir(const char* tag) {
    const fs::path d = fs::temp_directory_path() / ("atomforge_test_" + std::string(tag) + "_" + std::to_string(::getpid()));
    fs::remove_all(d);
    fs::create_directories(d);
    return d;
}
static std::vector<std::string> read_lines(const fs::path& p) {
    std::ifstream f(p);
    std::vector<std::string> L; std::string l;
    while (std::getline(f, l)) L.push_back(l);
    return L;
}
static std::vector<double> numbers(const std::string& line) {
    std::istringstream in(line); std::vector<double> v; double x;
    while (in >> x) v.push_back(x);
    return v;
}

// Minimal strict JSON parser (RFC 8259 subset: no surrogate pairs) so the writers' output is checked as JSON, not as text.
struct Json {
    enum Type { Null, Bool, Num, Str, Arr, Obj } t{Null};
    double num{0}; std::string str; std::vector<Json> arr; std::vector<std::pair<std::string, Json>> obj;
    const Json* get(const std::string& k) const { for (const auto& kv : obj) if (kv.first == k) return &kv.second; return nullptr; }
};
struct JsonParser {
    const std::string& s; std::size_t i{0}; bool ok{true};
    explicit JsonParser(const std::string& text) : s(text) {}
    void ws() { while (i < s.size() && (s[i] == ' ' || s[i] == '\n' || s[i] == '\t' || s[i] == '\r')) ++i; }
    bool lit(const char* w) { const std::size_t n = std::strlen(w); if (s.compare(i, n, w) == 0) { i += n; return true; } return false; }
    Json value() {
        Json j; ws();
        if (i >= s.size()) { ok = false; return j; }
        const char c = s[i];
        if (c == '{') {
            ++i; j.t = Json::Obj; ws();
            if (i < s.size() && s[i] == '}') { ++i; return j; }
            while (ok) {
                ws(); Json k = value(); if (!ok || k.t != Json::Str) { ok = false; break; }
                ws(); if (i >= s.size() || s[i] != ':') { ok = false; break; } ++i;
                j.obj.emplace_back(k.str, value()); ws();
                if (i < s.size() && s[i] == ',') { ++i; continue; }
                if (i < s.size() && s[i] == '}') { ++i; break; }
                ok = false;
            }
        } else if (c == '[') {
            ++i; j.t = Json::Arr; ws();
            if (i < s.size() && s[i] == ']') { ++i; return j; }
            while (ok) {
                j.arr.push_back(value()); ws();
                if (i < s.size() && s[i] == ',') { ++i; continue; }
                if (i < s.size() && s[i] == ']') { ++i; break; }
                ok = false;
            }
        } else if (c == '"') {
            ++i; j.t = Json::Str;
            while (i < s.size() && s[i] != '"') {
                if (s[i] == '\\') {
                    if (++i >= s.size()) break;
                    const char e = s[i];
                    if (e == 'n') j.str += '\n'; else if (e == 't') j.str += '\t'; else if (e == '"' || e == '\\' || e == '/') j.str += e;
                    else if (e == 'u') {   // four hex digits, a code point of the basic plane, stored as UTF-8
                        unsigned cp = 0;
                        for (int d = 0; d < 4; ++d) {
                            const int h = ++i < s.size() ? std::tolower(static_cast<unsigned char>(s[i])) : 0;
                            if (!std::isxdigit(h)) { ok = false; return j; }
                            cp = cp * 16 + unsigned(h <= '9' ? h - '0' : h - 'a' + 10);
                        }
                        if (cp < 0x80) j.str += char(cp);
                        else if (cp < 0x800) { j.str += char(0xC0 | (cp >> 6)); j.str += char(0x80 | (cp & 0x3F)); }
                        else { j.str += char(0xE0 | (cp >> 12)); j.str += char(0x80 | ((cp >> 6) & 0x3F)); j.str += char(0x80 | (cp & 0x3F)); }
                    } else { ok = false; return j; }
                } else if (static_cast<unsigned char>(s[i]) < 0x20) { ok = false; return j; }   // raw control character
                else j.str += s[i];
                ++i;
            }
            if (i >= s.size()) ok = false; else ++i;
        } else if (lit("true")) { j.t = Json::Bool; j.num = 1; }
        else if (lit("false")) { j.t = Json::Bool; }
        else if (lit("null")) { j.t = Json::Null; }
        else {
            const std::size_t st = i;
            if (i < s.size() && s[i] == '-') ++i;
            while (i < s.size() && (std::isdigit(static_cast<unsigned char>(s[i])) || s[i] == '.' || s[i] == 'e' || s[i] == 'E' || s[i] == '+' || s[i] == '-')) ++i;
            if (st == i || !std::isdigit(static_cast<unsigned char>(s[s[st] == '-' ? st + 1 : st]))) { ok = false; return j; }
            j.t = Json::Num; j.num = std::strtod(s.substr(st, i - st).c_str(), nullptr);
        }
        return j;
    }
    // whole-document parse: value followed by nothing
    static bool parse(const std::string& text, Json& out) { JsonParser p(text); out = p.value(); p.ws(); return p.ok && p.i == text.size(); }
};
static std::string slurp(const fs::path& p) { std::ifstream f(p); std::stringstream b; b << f.rdbuf(); return b.str(); }

static void test_json_helper_selfcheck() {
    // the validator must reject what it claims to reject, otherwise the io checks below prove nothing
    Json j;
    CHECK(JsonParser::parse("{\"a\": [1, 2.5e-3, true, null, \"x\\\"y\"]}", j) && j.get("a") && j.get("a")->arr.size() == 5, "valid JSON rejected");
    CHECK(!JsonParser::parse("{\"a\": nan}", j), "nan accepted as JSON");
    CHECK(!JsonParser::parse("{\"a\": inf}", j), "inf accepted as JSON");
    CHECK(!JsonParser::parse("{\"a\": 1,}", j), "trailing comma accepted");
    CHECK(!JsonParser::parse("{\"a\": \"un\"escaped\"}", j), "unescaped quote accepted");
    CHECK(!JsonParser::parse("{\"a\": 1} x", j), "trailing garbage accepted");
    CHECK(JsonParser::parse("\"\\u0041\\u00FC\\u20ac\\ufffd\"", j) && j.str == "A\xc3\xbc\xe2\x82\xac\xef\xbf\xbd", "\\u escapes must decode to UTF-8, got '%s'", j.str.c_str());
    CHECK(!JsonParser::parse("\"\\u12\"", j) && !JsonParser::parse("\"\\uzzzz\"", j) && !JsonParser::parse("\"\\u00g1\"", j) && !JsonParser::parse("\"\\u00", j),
          "malformed \\u escape accepted");
    CHECK(!JsonParser::parse("\"a\tb\"", j) && !JsonParser::parse("\"a\\qb\"", j) && !JsonParser::parse("\"\\U0041\"", j), "raw control character or unknown escape accepted");
    CHECK(!JsonParser::parse("\"abc", j) && !JsonParser::parse("\"abc\\", j), "a string that the end of the input cuts off was accepted");
}

// What json_escape must give for bytes that need no ASCII escape, written a second time and differently: the lead
// byte alone gives the length, and mini_json::is_utf8, which decodes the code point, says whether those bytes are one
// well-formed sequence. json_escape instead tests each byte against the ranges of RFC 3629.
static std::string escape_by_decoding(const std::string& s) {
    std::string o;
    for (std::size_t i = 0; i < s.size();) {
        const unsigned char c = static_cast<unsigned char>(s[i]);
        const std::size_t len = c < 0x80 ? 1 : c < 0xC0 ? 0 : c < 0xE0 ? 2 : c < 0xF0 ? 3 : 4;
        if (len && i + len <= s.size() && mini_json::is_utf8(s.substr(i, len))) { o.append(s, i, len); i += len; }
        else { o += "\\ufffd"; ++i; }
    }
    return o;
}

// ---------------------------------------------------------------- numbers that are not finite in the stability screen
// An energy model that goes wrong after its first `good` evaluations, as one can outside the range it was made for: NaN
// for the energy, for one force component, for every force or for one virial component, or infinity for one of them. With
// `until` it is right again after that evaluation.
struct GoesWrong final : Potential {
    enum What { EnergyNaN, ForceNaN, AllForcesNaN, VirialNaN, EnergyInf, ForceInf, EnergyMinusInf, VirialInf, VirialMinusInf };
    const Potential& base; long good; What what; long last; mutable long calls{0};
    GoesWrong(const Potential& b, long n, What w, long until = std::numeric_limits<long>::max()) : base(b), good(n), what(w), last(until) {}
    EvalResult evaluate(const Structure& s, NeighborList& nl) const override {
        EvalResult r = base.evaluate(s, nl);
        if (++calls <= good || calls > last) return r;
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const double inf = std::numeric_limits<double>::infinity();
        if (what == EnergyNaN) r.energy = nan;
        else if (what == ForceNaN) r.forces[0].y = nan;
        else if (what == AllForcesNaN) for (auto& f : r.forces) f = Vec3{nan, nan, nan};
        else if (what == VirialNaN) r.virial(1, 1) = nan;
        else if (what == EnergyInf) r.energy = inf;
        else if (what == EnergyMinusInf) r.energy = -inf;
        else if (what == VirialInf) r.virial(1, 1) = inf;
        else if (what == VirialMinusInf) r.virial(1, 1) = -inf;
        else r.forces[0].y = inf;
        return r;
    }
    double cutoff() const override { return base.cutoff(); }
    const std::vector<std::string>& elements() const override { return base.elements(); }
    double mass(int species) const override { return base.mass(species); }
    std::string name() const override { return base.name(); }
};
static const GoesWrong::What kWrongKinds[] = {GoesWrong::EnergyNaN, GoesWrong::ForceNaN, GoesWrong::AllForcesNaN, GoesWrong::VirialNaN, GoesWrong::EnergyInf,
                                              GoesWrong::ForceInf, GoesWrong::EnergyMinusInf, GoesWrong::VirialInf, GoesWrong::VirialMinusInf};
static bool only_virial(GoesWrong::What what) { return what == GoesWrong::VirialNaN || what == GoesWrong::VirialInf || what == GoesWrong::VirialMinusInf; }

// A model whose answers `change` alters, for chosen structures or evaluations, and which can report another cutoff or mass.
struct Altered final : Potential {
    const Potential& base; std::function<void(const Structure&, EvalResult&)> change; double rc; const double* m;
    Altered(const Potential& b, std::function<void(const Structure&, EvalResult&)> f, double cutoff = 0, const double* mass = nullptr) : base(b), change(std::move(f)), rc(cutoff), m(mass) {}
    EvalResult evaluate(const Structure& s, NeighborList& nl) const override { EvalResult r = base.evaluate(s, nl); change(s, r); return r; }
    double cutoff() const override { return rc > 0 ? rc : base.cutoff(); }
    const std::vector<std::string>& elements() const override { return base.elements(); }
    double mass(int species) const override { return m ? *m : base.mass(species); }
    std::string name() const override { return base.name(); }
};

template <class F> static std::string thrown_by(F&& fn) {
    try { fn(); } catch (const std::runtime_error& e) { return e.what(); }
    return "(nothing thrown)";
}
static bool starts_with(const std::string& s, const char* head) { return s.rfind(head, 0) == 0; }

// With a cell that is not finite the loops of the list find no pair, and the energy is 0; with one such position they
// leave out that atom, and the energy is that of the others: finite and wrong. The list refuses such a structure, and it
// refuses to serve one with the pairs of another. The structure it was built for it still serves.
static void nonfinite_geometry(const ZhouEAM& cu, const Structure& s) {
    const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    NeighborList good;
    const double e = cu.evaluate(s, good).energy;
    CHECK(s.finite() && !good.pairs.empty() && e < -10 && !good.needs_rebuild(s), "the control structure: E = %g eV, %zu pairs", e, good.pairs.size());
    int cases = 0, refused = 0, stale = 0, serves = 0;
    for (double bad : {nan, inf, -inf})
        for (int k = 0; k < 9 + 3 * int(s.size()); ++k) {
            Structure b = s;
            (k < 9 ? b.cell.m[k] : b.pos[std::size_t(k - 9) / 3][(k - 9) % 3]) = bad;
            ++cases;
            refused += !b.finite() && thrown_by([&] { (void)evaluate(b, cu); }) == "neighbour list: the cell or a position is not finite";
            NeighborList nl = good;
            stale += nl.needs_rebuild(b) && thrown_by([&] { (void)cu.evaluate(b, nl); }) == "neighbour list: the cell or a position is not finite";
            serves += cu.evaluate(s, nl).energy == e;
        }
    CHECK(cases == 63 && refused == cases, "%d of %d structures with one number that is not finite are refused", refused, cases);
    CHECK(stale == cases && serves == cases, "%d of %d such structures are refused by a list that was built for a good one, which gives that one's energy again after %d", stale, cases, serves);
    NeighborList nl;
    for (double bad : {nan, inf, -inf})
        CHECK(thrown_by([&] { nl.build(s, bad); }) == "neighbour list: the cutoff is not finite" && thrown_by([&] { nl.build(s, 5.0, bad); }) == "neighbour list: the cutoff is not finite",
              "a cutoff or a skin of %g must be refused", bad);
    // 1e9 images or more, which an int may not hold: a huge cutoff of either sign, a thin cell, an atom that is 1e15 cells away
    Structure thin = s, far = s;
    thin.deform(Mat3::diag(1, 1, 1e-10));
    far.pos[1].z = 1e15 * s.cell(2, 2);
    const std::string many = "neighbour list: the cutoff reaches more periodic images of the cell than can be counted";
    CHECK(thrown_by([&] { nl.build(s, 1e10); }) == many && thrown_by([&] { nl.build(s, 1e300); }) == many && thrown_by([&] { nl.build(s, -1e300); }) == many && thrown_by([&] { nl.build(thin, 5.0); }) == many && thrown_by([&] { nl.build(far, 5.0); }) == many,
          "too many periodic images must be refused");
    // A cell whose volume or faces overflow has face widths of 0 or NaN, which would ask for endless images. One that is
    // merely huge has no neighbours, and the energy of that is 0.
    Structure vast = s, wide = s, rod = proto("A1", 0, 0);
    vast.deform(Mat3::diag(1e80, 1e80, 1e80));
    wide.deform(Mat3::diag(1e30, 1e30, 1e30));
    rod.deform(Mat3::diag(1e200, 3.6, 3.6));   // an exact cuboid: the two faces along the long vector overflow, the third does not
    const std::string too_large = "neighbour list: the cell is too large to compute with";
    CHECK(vast.finite() && thrown_by([&] { nl.build(vast, 5.0); }) == too_large && face_widths(rod.cell).x > 0 && thrown_by([&] { nl.build(rod, 5.0); }) == too_large && evaluate(wide, cu).energy == 0,
          "a cell 1e80 times larger must be refused, one 1e30 times larger is a gas of atoms");
    // A list that refuses a structure for its cell or for the number of images still serves the one it was built for.
    Structure endless = s, flat = s;
    endless.deform(Mat3::diag(1e110, 1e110, 1e110));   // its volume overflows as well, and the widths are NaN
    flat.cell = Mat3{};
    const std::pair<const Structure*, std::string> others[] = {{&vast, too_large}, {&rod, too_large}, {&endless, too_large}, {&thin, many}, {&far, many}, {&flat, "singular matrix"}};
    for (const auto& o : others) {
        NeighborList kept = good;
        const std::string why = thrown_by([&] { (void)cu.evaluate(*o.first, kept); });
        const double after = cu.evaluate(s, kept).energy;
        CHECK(why == o.second && after == e, "a list built for a good structure says '%s' to another, and gives the good one %g eV then (%g)", why.c_str(), after, e);
    }
    NeighborList kept = good;
    CHECK(thrown_by([&] { kept.build(s, 1e300); }) == many && kept.cutoff == good.cutoff && kept.pairs.size() == good.pairs.size() && !kept.needs_rebuild(s), "a list that refuses a cutoff of 1e300 A has %zu pairs and the cutoff %g then", kept.pairs.size(), kept.cutoff);

    // a volume that gives no cell: the product with the number of atoms overflows, the square of a face area does, or
    // next to nothing is left
    int volumes = 0;
    for (double v : {1e308, 1e307, 1e231, inf, nan, 0.0, -12.0, 1e-15, 1e-320}) {
        Structure t = proto("A1", 0, 0);
        volumes += starts_with(thrown_by([&] { detail::scale_to_volume(t, v); }), "no cell can be set to a volume of ");
    }
    Structure t = proto("A1", 0, 0);
    detail::scale_to_volume(t, 11.8);
    CHECK(volumes == 9 && std::abs(t.volume() / 4 - 11.8) < 1e-12, "%d of 9 impossible volumes are refused; 11.8 A^3/atom gives %.15g", volumes, t.volume() / 4);
}

// Relaxation: a model that goes wrong has not converged, and the loop stops at its first evaluation that is not finite.
// The result carries no energy and no stress, so that nothing later can take the last ones for an answer.
static void nonfinite_relax(const ZhouEAM& cu, const Structure& s) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    auto no_result = [](const RelaxResult& q) {
        bool stress = true;
        for (double x : q.stress_GPa.m) stress = stress && std::isnan(x);
        return !q.converged && !q.finite && std::isnan(q.energy) && std::isnan(q.enthalpy) && stress;
    };
    Structure moved = s;
    moved.pos[0] += Vec3{0.05, 0.02, 0};
    const RelaxOptions ro{CellMode::Full, 1e-3, 300};
    const auto fine = relax(moved, cu, ro);
    CHECK(fine.converged && fine.finite && fine.steps > 5 && std::isfinite(fine.energy) && std::isfinite(fine.stress_GPa(0, 0)),
          "the control relaxation: converged %d in %d steps, E = %g", int(fine.converged), fine.steps, fine.energy);
    for (long n : {0L, 3L})
        for (auto what : kWrongKinds)
            for (int steps : {300, 3}) {   // with 3 steps allowed, the first bad evaluation of the second case is the last one made
                const GoesWrong bad(cu, n, what);
                const auto q = relax(moved, bad, RelaxOptions{CellMode::Full, 1e-3, steps});
                CHECK(no_result(q) && bad.calls == n + 1 && q.steps == int(n), "relaxation with a model that goes wrong (kind %d) after %ld evaluations, %d steps allowed: converged %d, E = %g after %d steps and %ld evaluations",
                      int(what), n, steps, int(q.converged), q.energy, q.steps, bad.calls);
            }
    // The structure comes back as it was, not wrapped. And a relaxation that is only not converged keeps its result: with
    // forces that are wrong by 3 meV/A, in turn up and down, no force ever gets below 1 meV/A.
    Structure outside = s;
    outside.pos[0].x = -0.1;
    const GoesWrong at_once(cu, 0, GoesWrong::EnergyNaN);
    CHECK(relax(outside, at_once, ro).s.pos[0].x == -0.1, "a relaxation without a result must return the structure it was given");
    long turn = 0;
    const Altered noisy(cu, [&turn](const Structure&, EvalResult& r) { r.forces[0].x += ++turn % 2 ? 3e-3 : -3e-3; });
    const auto rough = relax(moved, noisy, ro);
    CHECK(!rough.converged && rough.finite && std::abs(rough.energy - fine.energy) < 1e-3 && std::isfinite(rough.stress_GPa(0, 0)), "a relaxation with noisy forces: converged %d, finite %d, E = %g (%g)", int(rough.converged), int(rough.finite), rough.energy, fine.energy);
    // a fixed cell needs no virial, and a virial that is not finite does not stop the relaxation of its atoms
    const GoesWrong no_virial(cu, 0, GoesWrong::VirialNaN);
    const auto atoms = relax(moved, no_virial, RelaxOptions{CellMode::Fixed, 1e-3, 300});
    CHECK(atoms.converged && atoms.finite && std::isfinite(atoms.energy), "atoms relaxed in a fixed cell by a model without a virial: converged %d, E = %g", int(atoms.converged), atoms.energy);
    // a start that is not finite is not evaluated, and neither is a step that leaves the numbers: forces of 1e200 are
    // finite, but their squares are not, and the second step moves the atoms by NaN
    Structure start = moved;
    start.pos[2].x = nan;
    const GoesWrong counted(cu, 1000000, GoesWrong::EnergyNaN);
    const auto q0 = relax(start, counted, ro);
    CHECK(no_result(q0) && counted.calls == 0 && q0.steps == 0, "a start with a NaN position: E = %g after %ld evaluations", q0.energy, counted.calls);
    long calls = 0;
    const Altered huge(cu, [&calls](const Structure&, EvalResult& r) { ++calls; r.forces[0].y += 1e200; r.forces[1].y -= 1e200; });
    const auto q1 = relax(moved, huge, ro);
    CHECK(no_result(q1) && calls == 2 && q1.steps == 2, "forces of 1e200 eV/A: E = %g after %d steps and %ld evaluations", q1.energy, q1.steps, calls);
}

// Elastic constants: with a force that is not finite the atoms of a strained cell do not relax, and its stress is that
// of a structure nobody asked for. hcp has an atom that moves under strain, so the numbers would be finite and wrong.
static void nonfinite_elastic(const ZhouEAM& cu) {
    const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    Structure h = proto("A3", 0, 0);
    detail::scale_to_volume(h, 11.8);
    h = relax(h, cu, RelaxOptions{CellMode::Full, 1e-4, 3000}).s;
    const auto fine = elastic_tensor(h, cu);
    CHECK(fine.finite && fine.mechanically_stable && fine.eigen[0] > 20, "the control tensor of hcp Cu: lowest eigenvalue %g GPa", fine.eigen[0]);
    for (long n : {0L, 50L})
        for (auto what : kWrongKinds) {
            const GoesWrong bad(cu, n, what);
            const auto E = elastic_tensor(h, bad);
            CHECK(bad.calls > n && !E.finite && !E.mechanically_stable && !std::isfinite(E.C[1][1]), "elastic constants from a model that goes wrong (kind %d) after %ld evaluations: stable %d, C11 %g, C22 %g",
                  int(what), n, int(E.mechanically_stable), E.C[0][0], E.C[1][1]);
        }
    // A stress that is not finite under one shear only, in a crystal whose shears are coupled to nothing: five good
    // eigenvalues are left then. Beside a C44 of NaN the first of them, the lowest, alone would pass the Born criteria; one
    // of -infinity comes before them all, and the last is good.
    Structure c = proto("A1", 0, 0);
    detail::scale_to_volume(c, 11.8);
    for (double bad : {nan, inf}) {
        const Altered no_shear(cu, [bad](const Structure& t, EvalResult& r) {
            const double yz = t.cell(1, 2);
            const bool sheared = std::abs(yz) > 1e-6;
            if (sheared) r.virial = Mat3{};
            r.virial(1, 2) = r.virial(2, 1) = !sheared ? 0.0 : yz > 0 ? -bad : bad;
        });
        const auto E = elastic_tensor(c, no_shear);
        int good = 0, eigen = 0;
        for (const auto& row : E.C) for (double x : row) good += std::isfinite(x);
        for (double x : E.eigen) eigen += std::isfinite(x);
        CHECK(good == 35 && !std::isfinite(E.C[3][3]) && eigen == 5 && (std::isnan(bad) ? E.eigen[0] > 0.5 : E.eigen[0] == -inf) && !E.finite && !E.mechanically_stable && elastic_status(E) == "not assessed (not finite)",
              "a tensor with a C44 of %g: %d of 36 entries and %d of 6 eigenvalues are finite, the first is %g, stable %d, %s", E.C[3][3], good, eigen, E.eigen[0], int(E.mechanically_stable), elastic_status(E).c_str());
    }
    // relaxations that are only not converged still give a tensor
    long turn = 0;
    const Altered noisy(cu, [&turn](const Structure&, EvalResult& r) { r.forces[0].x += ++turn % 2 ? 3e-3 : -3e-3; });
    const auto rough = elastic_tensor(h, noisy);
    CHECK(turn > 12 * 3000 && rough.finite && rough.mechanically_stable && std::abs(rough.C[0][0] / fine.C[0][0] - 1) < 0.05, "elastic constants with noisy forces: finite %d, C11 %g (%g)", int(rough.finite), rough.C[0][0], fine.C[0][0]);
    ElasticResult soft = fine;
    soft.mechanically_stable = false;
    CHECK(elastic_status(fine) == "Born-stable" && elastic_status(soft) == "Born-UNSTABLE", "%s, %s", elastic_status(fine).c_str(), elastic_status(soft).c_str());
}

// Heat and quench: a run that does not stay finite is never `retained`, whatever stopped it.
static void nonfinite_thermal(const ZhouEAM& cu, const Structure& s) {
    const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    const auto warm = thermal_check(s, cu, 600, 60);
    CHECK(warm.finite && warm.retained && warm.rms_disp > 0.01 && warm.rms_disp < 0.5 && std::abs(warm.dE_quench_per_atom) < 1e-3 && warm.max_site_shift < 0.05,
          "fcc Cu at 600 K: retained %d, rms %.3f A, dE %.2e eV/atom, shift %.3f A", int(warm.retained), warm.rms_disp, warm.dE_quench_per_atom, warm.max_site_shift);
    // far above the melting point the atoms leave their sites, and the quench does not bring them back
    const auto hot = thermal_check(s, cu, 1e5, 60);
    CHECK(hot.finite && !hot.retained && std::isfinite(hot.dE_quench_per_atom) && hot.max_site_shift > 0.5,
          "fcc Cu at 1e5 K: retained %d, dE %.3f eV/atom, shift %.3f A", int(hot.retained), hot.dE_quench_per_atom, hot.max_site_shift);
    // a temperature at which the run cannot stay finite: nothing is quenched, the numbers are NaN, and it is not retained.
    // 1e300 is a finite number, so a check of the argument alone would not catch it.
    for (double T : {inf, nan, 1e300, 1e40, -5.0}) {
        const auto C = thermal_check(s, cu, T, 20);
        CHECK(!C.finite && !C.retained && std::isnan(C.rms_disp) && std::isnan(C.dE_quench_per_atom) && std::isnan(C.max_site_shift),
              "T = %g: retained %d, rms %g, dE %g, shift %g", T, int(C.retained), C.rms_disp, C.dE_quench_per_atom, C.max_site_shift);
    }
    // without a step nothing was heated, and the quench finds the start again
    for (int steps : {0, -5}) {
        const auto C = thermal_check(s, cu, 600, steps);
        CHECK(!C.finite && !C.retained && std::isnan(C.rms_disp), "%d steps: retained %d, rms %g", steps, int(C.retained), C.rms_disp);
    }
    // An energy model that goes wrong during the molecular dynamics or the quench. One evaluation is for the start, one for
    // the state before the first step and one for each of the 20 steps; the averages are over the last ten. So it goes
    // wrong before the run (after 1), before and while the averages are taken (10, 15), in the last step (21), and in the
    // quench (40). It is not asked again, except where only the virial of the state before the first step is wrong: that
    // one is not used.
    for (long n : {1L, 10L, 15L, 21L, 40L})
        for (auto what : kWrongKinds) {
            const GoesWrong bad(cu, n, what);
            const auto C = thermal_check(s, bad, 600, 20);
            const long last = n + (n == 1 && only_virial(what) ? 2 : 1);
            CHECK(bad.calls == last && !C.finite && !C.retained && std::isfinite(C.rms_disp) == (n == 40) && std::isnan(C.dE_quench_per_atom) && std::isnan(C.max_site_shift),
                  "an energy model that goes wrong (kind %d) after %ld evaluations: retained %d, rms %g, dE %g, shift %g (%ld evaluations)",
                  int(what), n, int(C.retained), C.rms_disp, C.dE_quench_per_atom, C.max_site_shift, bad.calls);
        }
    // One wrong evaluation is enough, whichever it is, and right numbers afterwards do not mend the run. An infinite
    // virial is the hard case: the barostat clamps it to a finite step, and the first half of the run is not averaged.
    MDOptions once; once.T = 600; once.steps = 20;
    const Structure cell = s.supercell(2, 2, 2);
    int noticed = 0, tried = 0;
    for (auto what : kWrongKinds)
        for (long n = 1; n <= 21; ++n) {   // the first evaluation is that of the state before the first step
            if (n == 1 && only_virial(what)) continue;   // its virial is not used
            const GoesWrong bad(cu, n - 1, what, n);
            const auto M = run_md(cell, bad, once);
            ++tried;
            noticed += !M.finite && std::isnan(M.mean_T) && std::isnan(M.mean_P_GPa) && std::isnan(M.mean_epot_per_atom) && std::isnan(M.rms_disp);
        }
    CHECK(tried == 9 * 21 - 3 && noticed == tried && run_md(cell, cu, once).finite, "%d of %d runs with one wrong evaluation are not finite", noticed, tried);
    // Without a barostat nothing but the mean pressure needs the virial. The run is not finite all the same, and says so
    // by giving no average at all. Its control run, with the same start and seed, has all four.
    MDOptions mo; mo.T = 600; mo.steps = 20; mo.barostat = false;
    const auto whole = run_md(s.supercell(2, 2, 2), cu, mo);
    const GoesWrong no_virial(cu, 0, GoesWrong::VirialNaN);
    const auto part = run_md(s.supercell(2, 2, 2), no_virial, mo);
    CHECK(whole.finite && whole.mean_T > 100 && whole.mean_T < 2000 && std::isfinite(whole.mean_P_GPa) && whole.mean_epot_per_atom < -3 && whole.rms_disp > 0.01, "the control run: %.0f K, %.3f eV/atom", whole.mean_T, whole.mean_epot_per_atom);
    CHECK(no_virial.calls == 2 && !part.finite && std::isnan(part.mean_T) && std::isnan(part.mean_P_GPa) && std::isnan(part.mean_epot_per_atom) && std::isnan(part.rms_disp),
          "a run without a virial or a barostat: %g K, %g GPa, %g eV/atom, %g A", part.mean_T, part.mean_P_GPa, part.mean_epot_per_atom, part.rms_disp);
    // An average can overflow while every number of the run is finite: through the sum of the temperatures, that of the
    // pressures, or the square of a displacement. No force acts on the atoms here.
    const struct { const char* what; double mass, T, virial; int steps; } sums[] = {{"temperatures", 4e303, 5e307, 0, 200}, {"pressures", 63.5, 300, 1e307, 200}, {"displacements", 1e-6, 1.2e304, 0, 1000}};
    for (const auto& c : sums) {
        long calls = 0;
        const Altered gas(cu, [&](const Structure&, EvalResult& r) { ++calls; r.energy = 0; std::fill(r.forces.begin(), r.forces.end(), Vec3{}); r.virial = Mat3::identity() * c.virial; }, 0, &c.mass);
        MDOptions fly; fly.T = c.T; fly.steps = c.steps; fly.barostat = false;
        const auto M = run_md(s, gas, fly);
        CHECK(calls == c.steps + 1 && !M.finite && std::isnan(M.mean_T) && std::isnan(M.mean_P_GPa) && std::isnan(M.mean_epot_per_atom) && std::isnan(M.rms_disp), "a run whose %s overflow in the average: finite %d after %ld evaluations, %g K, %g GPa, %g A",
              c.what, int(M.finite), calls, M.mean_T, M.mean_P_GPa, M.rms_disp);
    }
    // only the energy of the start is wrong: every later number would be good, but there is nothing to compare them with
    for (double e0 : {-inf, inf, nan}) {
        long calls = 0;
        const Altered bad(cu, [&](const Structure&, EvalResult& r) { if (++calls == 1) r.energy = e0; });
        const auto C = thermal_check(s, bad, 600, 20);
        CHECK(calls == 1 && !C.finite && !C.retained && std::isnan(C.rms_disp) && std::isnan(C.dE_quench_per_atom) && std::isnan(C.max_site_shift), "a start energy of %g: retained %d, dE %g, shift %g after %ld evaluations",
              e0, int(C.retained), C.dE_quench_per_atom, C.max_site_shift, calls);
    }
    // two energies that are finite, and whose difference is not
    long calls = 0;
    const Altered far_apart(cu, [&](const Structure&, EvalResult& r) { r.energy = ++calls == 1 ? -1.5e308 : 1.5e308; });
    const auto apart = thermal_check(s, far_apart, 600, 20);
    CHECK(!apart.finite && !apart.retained && apart.dE_quench_per_atom == inf, "a quench that ends 3e308 eV higher: retained %d, dE %g", int(apart.retained), apart.dE_quench_per_atom);
    // a run without a result returns the atoms where it stopped; a quench that is only not converged keeps its result
    MDOptions melt; melt.T = 1e300; melt.steps = 20;
    CHECK(run_md(cell, cu, melt).final.size() == cell.size(), "a run at 1e300 K must return its %zu atoms", cell.size());
    // (argon with nearest neighbours only: the quench makes all the steps it may, and copper would take ten times as long)
    LJParams near; near.rc = 4.5;
    const LennardJones ar({"Ar"}, near);
    Structure solid = proto("A1", 0, 0);
    detail::scale_to_volume(solid, 39);
    solid = relax(solid, ar).s;
    long turn = 0;
    const Altered noisy(ar, [&turn](const Structure&, EvalResult& r) { r.forces[0].x += ++turn % 2 ? 5e-3 : -5e-3; });
    const auto rough = thermal_check(solid, noisy, 10, 20);
    CHECK(turn > 4000 && rough.finite && rough.retained, "a quench with noisy forces: finite %d, retained %d after %ld evaluations", int(rough.finite), int(rough.retained), turn);
}

// Phonons: forces that are not finite give frequencies that are not finite. That is not "no imaginary mode".
static void nonfinite_phonons(const ZhouEAM& cu, const Structure& s) {
    const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    PhononOptions po;
    po.n[0] = po.n[1] = po.n[2] = 2;
    const auto fc = force_constants(s, cu, po);
    const auto fine = phonon_check(fc, po.imag_tol_THz);
    CHECK(fine.finite && fine.assessed && fine.stable && fine.max_THz > 5 && fine.max_THz < 10 && phonon_status(fine) == "dynamically stable",
          "the control phonon check of fcc Cu: %s, max %.2f THz", phonon_status(fine).c_str(), fine.max_THz);
    const auto no_result = [](const PhononCheck& P) {
        return !P.finite && !P.stable && !P.assessed && P.nq == 0 && P.n_imag == 0 && std::isnan(P.min_THz) && std::isnan(P.max_THz) && std::isnan(P.gamma_acoustic_THz) && std::isnan(P.asr_violation) &&
               phonon_status(P) == "not assessed (not finite)";
    };
    for (long n : {0L, 1L, 23L})   // the first evaluation, the second and the last of 24
        for (auto what : kWrongKinds) {
            if (only_virial(what)) continue;   // phonons need no virial
            const GoesWrong bad(cu, n, what);
            const auto F = force_constants(s, bad, po);
            const auto P = phonon_check(F, po.imag_tol_THz);
            bool nan_phi = true;
            for (double x : F.phi) nan_phi = nan_phi && std::isnan(x);
            CHECK(bad.calls == n + 1 && P.evaluations == n + 1 && !F.finite && nan_phi && std::isnan(F.asr_violation) && no_result(P), "phonons from a model that goes wrong (kind %d) after %ld evaluations: stable %d, assessed %d, min %g, max %g after %ld evaluations: %s",
                  int(what), n, int(P.stable), int(P.assessed), P.min_THz, P.max_THz, bad.calls, phonon_status(P).c_str());
        }
    // the wrong force may be on any atom of the supercell, here on the last
    const Altered last(cu, [nan](const Structure&, EvalResult& r) { r.forces.back().z = nan; });
    const auto L = force_constants(s, last, po);
    CHECK(!L.finite && L.evaluations == 1, "force constants with a NaN force on the last atom: finite %d after %ld evaluations", int(L.finite), L.evaluations);
    // an infinite mass gives the modes of its atoms the frequency 0, which is not below any tolerance
    for (double mass : {inf, -inf, nan, 0.0, -63.5}) {
        const Altered heavy(cu, [](const Structure&, EvalResult&) {}, 0, &mass);
        const auto P = phonon_check(s, heavy, po);
        CHECK(no_result(P) && P.evaluations == 0, "phonons with a mass of %g: stable %d, min %g, max %g after %ld evaluations", mass, int(P.stable), P.min_THz, P.max_THz, P.evaluations);
    }
    // Force constants that are finite can still give frequencies that are not, here through a mass of 1e-308.
    const double light = 1e-308;
    const Altered feather(cu, [](const Structure&, EvalResult&) {}, 0, &light);
    const auto F = force_constants(s, feather, po);
    const auto over = phonon_check(F, po.imag_tol_THz);
    CHECK(F.finite && F.evaluations == 24 && !over.finite && !over.assessed && !over.stable && over.n_imag == 0 && std::isnan(over.min_THz) && std::isfinite(F.asr_violation) && std::isnan(over.asr_violation), "phonons with a mass of 1e-308: finite %d, stable %d, %d imaginary, min %g", int(over.finite), int(over.stable), over.n_imag, over.min_THz);
    // Some frequencies can be good while others are not. Here a mode along x overflows wherever two force constants add up,
    // and one along y is imaginary at every q. A check without a result counts no imaginary mode.
    Structure one;
    one.cell = Mat3::diag(4, 4, 4); one.pos = {{0, 0, 0}}; one.species = {0};
    auto H = force_constants(one, cu, po);
    std::fill(H.phi.begin(), H.phi.end(), 0.0);
    H.mass = {1.0};
    H.phi[0] = H.phi[3] = 1.2e308;   // xx, of the atom with itself and with the next atom of the supercell
    H.phi[3 * H.ns() + 1] = -1;      // yy
    const auto gamma = frequencies_THz(H, Vec3{});
    const auto partly = phonon_check(H, po.imag_tol_THz);
    CHECK(gamma.size() == 3 && gamma[0] < -15 && gamma[2] == inf && partly.nq == 8 && !partly.finite && !partly.assessed && !partly.stable && partly.n_imag == 0 && std::isnan(partly.min_THz) && phonon_status(partly) == "not assessed (not finite)",
          "phonons with a mode of %g THz beside one of %g: finite %d, %d imaginary, %s", gamma[0], gamma[2], int(partly.finite), partly.n_imag, phonon_status(partly).c_str());
    // The solver compares sums of squares. Where these overflow it must go on, and not take the diagonal for the result.
    for (double k : {1.0, 1e150, 1e154, 1e200}) {
        const auto ev = detail::sym_eig({1 * k, 2 * k, 2 * k, 1 * k}, 2);
        CHECK(std::abs(ev[0] / k + 1) < 1e-12 && std::abs(ev[1] / k - 3) < 1e-12, "the eigenvalues of [[1, 2], [2, 1]] times %g come out as %g and %g", k, ev[0], ev[1]);
        const auto un = detail::sym_eig({2 * k, 1 * k, 1 * k, -1 * k}, 2);   // times 1e154 only the squares on the diagonal overflow
        CHECK(std::abs(un[0] / k - (1 - std::sqrt(13.0)) / 2) < 1e-12 && std::abs(un[1] / k - (1 + std::sqrt(13.0)) / 2) < 1e-12, "the eigenvalues of [[2, 1], [1, -1]] times %g come out as %g and %g", k, un[0], un[1]);
    }
    // no frequency is below a tolerance of NaN or infinity, so every structure would pass
    for (double tol : {nan, inf, -inf}) CHECK(thrown_by([&] { (void)phonon_check(fc, tol); }) == "phonon_check: imag_tol_THz must be finite", "a tolerance of %g THz must be refused", tol);
    Structure bad = s;
    bad.cell(1, 1) = nan;
    Structure vast = s;
    vast.deform(Mat3::diag(1e80, 1e80, 1e80));
    CHECK(starts_with(thrown_by([&] { (void)force_constants(bad, cu); }), "force_constants: the cell is not finite") && starts_with(thrown_by([&] { (void)force_constants(vast, cu); }), "force_constants: the cell is not finite"),
          "force constants of a cell with a NaN, or 1e80 times too large, must be refused");
    // a cutoff that asks for more cells than an int can count gets the largest supercell that is allowed
    const Altered wide(cu, [](const Structure&, EvalResult&) {}, 1e300);
    PhononOptions few;
    few.max_repeat = 2;
    const auto W = force_constants(s, wide, few);
    CHECK(W.n[0] == 2 && W.n[1] == 2 && W.n[2] == 2, "a cutoff of 1e300 A gives a %dx%dx%d supercell", W.n[0], W.n[1], W.n[2]);
    // the automatic size: the smallest whose faces are at least twice the cutoff apart
    const auto Auto = force_constants(s, cu);
    const double a = s.cell(0, 0);
    CHECK(Auto.n[0] == 4 && Auto.n[1] == 4 && Auto.n[2] == 4 && 4 * a >= 2 * cu.cutoff() && 3 * a < 2 * cu.cutoff(), "fcc Cu gets a %dx%dx%d supercell of %.3f A cells for a cutoff of %.3f A", Auto.n[0], Auto.n[1], Auto.n[2], a, cu.cutoff());
}

// The hull has no place for a point without an energy, and the verdict none for a check without a result.
static void nonfinite_hull_and_verdict() {
    const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<HullPoint> pts = {{0, 0, 0}, {0.25, -0.093, 1}, {0.5, -0.12, 2}, {0.75, -0.09, 3}, {1, 0, 4}, {0.5, -0.02, 5},
                                  {0.5, nan, 90}, {0.25, inf, 91}, {0.5, -inf, 92}, {nan, -1, 93}, {inf, -1, 94}, {-inf, -1, 95}};
    std::mt19937 rng(3);
    int same = 0;
    for (int k = 0; k < 500; ++k) {
        std::shuffle(pts.begin(), pts.end(), rng);
        const auto h = lower_hull(pts);
        bool ok = h.size() == 5;
        for (std::size_t i = 0; i < h.size() && ok; ++i) ok = h[i].id == int(i);
        same += ok;
    }
    CHECK(same == 500, "the hull is the same five points in %d of 500 orders of the input", same);

    // The same for the lists that are sorted: the candidates that `search` prints, and the eigenvalues.
    std::vector<Candidate> list(40);
    for (int k = 0; k < 40; ++k) { list[std::size_t(k)].x = 0.25 * (k % 4); list[std::size_t(k)].ef = k % 5 == 0 ? nan : k % 7 == 0 ? inf : -0.01 * (k * 7 % 40); }
    int sorted = 0;
    for (int k = 0; k < 500; ++k) {
        std::shuffle(list.begin(), list.end(), rng);
        std::sort(list.begin(), list.end(), listed_before);
        bool ok = true;
        for (std::size_t i = 1; i < list.size(); ++i) {
            const Candidate& a = list[i - 1]; const Candidate& b = list[i];
            ok = ok && a.x <= b.x && (a.x < b.x || !std::isfinite(b.ef) || (std::isfinite(a.ef) && a.ef <= b.ef));
        }
        sorted += ok;
    }
    CHECK(sorted == 500, "candidates without a finite energy come last at their composition in %d of 500 orders of the input", sorted);
    int reflexive = 0;   // std::sort may read out of range when an element, or an equal one, comes before itself
    for (const Candidate& a : list) { const Candidate twin = a; reflexive += listed_before(a, a) || listed_before(a, twin); }
    CHECK(reflexive == 0, "%d of 40 candidates are listed before themselves", reflexive);
    const auto ev = sym_eigenvalues<4>({{{3, 0, 0, 0}, {0, nan, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 2}}});
    CHECK(ev[0] == 1 && ev[1] == 2 && ev[2] == 3 && std::isnan(ev[3]), "the eigenvalues of diag(3, NaN, 1, 2) come out as %g %g %g %g", ev[0], ev[1], ev[2], ev[3]);
    std::vector<double> numbers = {3, 1, nan, 2, nan, -inf, 0, inf};
    std::sort(numbers.begin(), numbers.end(), less_nan_last);
    CHECK(numbers[0] == -inf && numbers[1] == 0 && numbers[4] == 3 && numbers[5] == inf && std::isnan(numbers[6]) && std::isnan(numbers[7]), "numbers sorted with NaN last: %g %g ... %g %g", numbers[0], numbers[1], numbers[6], numbers[7]);

    // With finite numbers the verdict is what it was: the first check that fails, in this order, or else (META)STABLE.
    Candidate c;
    int cases = 0, right = 0;
    for (int bits = 0; bits < 128; ++bits) {
        const bool on_hull = bits & 1, bound = bits & 2, born = bits & 4, kept = bits & 8, phonons = bits & 16, imaginary = bits & 32, assessed = bits & 64;
        c = Candidate{};
        c.e_hull = on_hull ? 0 : 0.01; c.ef = bound ? -0.1 : 0.01; c.elastic.mechanically_stable = born; c.thermal.retained = kept;
        c.phonons.n_imag = imaginary ? 3 : 0; c.phonons.stable = assessed && !imaginary;
        const std::string tail = !phonons ? "" : c.phonons.stable ? "dynamically stable" : "phonons not assessed";
        const std::string want = !born ? "UNSTABLE (fails Born criteria)" : !kept ? "UNSTABLE (transforms under MD)" : phonons && imaginary ? "UNSTABLE (imaginary phonons)"
                               : !bound ? "NOT BOUND (Ef >= 0, phase-separates)" : on_hull && c.phonons.stable && phonons ? "STABLE (on hull, mechanically + thermally + dynamically stable)"
                               : (on_hull ? "STABLE (on hull, mechanically + thermally stable" : "METASTABLE (near hull") + (tail.empty() ? "" : "; " + tail) + ")";
        ++cases;
        right += screen_verdict(c, phonons) == want;
    }
    CHECK(right == cases, "%d of %d verdicts on finite numbers are as before", right, cases);

    const auto verdict = [&](double ef, double e_hull, bool elastic_finite, bool born, bool thermal_finite, bool kept, int n_imag) {
        c = Candidate{};
        c.ef = ef; c.e_hull = e_hull; c.elastic.finite = elastic_finite; c.elastic.mechanically_stable = born; c.thermal.finite = thermal_finite; c.thermal.retained = kept; c.phonons.n_imag = n_imag;
        return screen_verdict(c, true);
    };
    const std::string no_elastic = "NOT ASSESSED (the elastic constants are not finite)", no_md = "NOT ASSESSED (the heat-and-quench run is not finite)";
    CHECK(verdict(-0.1, 0, false, false, true, true, 0) == no_elastic && verdict(-0.1, 0.01, false, false, true, true, 0) == no_elastic && verdict(-0.1, 0, false, false, false, false, 0) == no_elastic,
          "elastic constants that are not finite: %s", verdict(-0.1, 0, false, false, true, true, 0).c_str());
    CHECK(verdict(-0.1, 0, true, true, false, false, 0) == no_md && verdict(-0.1, 0.01, true, true, false, false, 0) == no_md, "a heat-and-quench run that is not finite: %s", verdict(-0.1, 0, true, true, false, false, 0).c_str());
    // a check that did fail still decides
    CHECK(verdict(-0.1, 0, true, false, false, false, 0) == "UNSTABLE (fails Born criteria)" && verdict(-0.1, 0, false, false, true, false, 0) == "UNSTABLE (transforms under MD)" &&
          verdict(-0.1, 0, true, true, false, false, 2) == "UNSTABLE (imaginary phonons)" && verdict(-0.1, 0, false, false, true, true, 2) == "UNSTABLE (imaginary phonons)" &&
          verdict(0.01, 0.01, true, true, false, false, 0) == "NOT BOUND (Ef >= 0, phase-separates)" && verdict(0.01, 0.01, false, false, true, true, 0) == "NOT BOUND (Ef >= 0, phase-separates)",
          "a check that failed must decide, whatever another one could not say");
    int no_energy = 0;
    for (double bad : {nan, inf, -inf}) no_energy += verdict(bad, 0, true, true, true, true, 0) == "NOT ASSESSED (the formation energy is not finite)" && verdict(-0.1, bad, true, true, true, true, 0) == "NOT ASSESSED (the formation energy is not finite)";
    CHECK(no_energy == 3, "%d of 3 kinds of formation energy that is not finite give no verdict", no_energy);
}

// The Monte Carlo annealing. An energy that is not finite used to end it without a word: NaN or minus infinity for the
// start, or minus infinity for one trial, refuses every later step, and the occupancy it stopped at was the result.
static void nonfinite_annealing(const ZhouEAM& cuau) {
    const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    const auto start = [] { Structure t = detail::mc_supercell("fcc", 0); detail::scale_to_volume(t, 13.2); return t; };
    // energy per atom, by the model as it should be, of what the annealing returns with the model `pot`
    const auto anneal = [&](const Potential& pot, int sweeps) {
        std::mt19937 rng(11);
        const Structure t = mc_ordering(start(), pot, 0, 1, 0.25, sweeps, rng);
        return relax(t, cuau).energy / double(t.size());
    };
    const int sweeps = 8;
    const double random = anneal(cuau, 0), ordered = anneal(cuau, sweeps);
    CHECK(ordered < random - 0.010, "the control annealing of Cu3Au: %.4f eV/atom from a random %.4f", ordered, random);
    {   // the lattice takes the volume of the relaxed random alloy, whatever volume it starts with
        std::mt19937 rng(11);
        Structure small = start();
        detail::scale_to_volume(small, 12.0);
        const double v = mc_ordering(small, cuau, 0, 1, 0.25, 0, rng).volume() / 48;
        CHECK(v > 13.0 && v < 13.6, "the annealing of a cell that starts at 12.0 A^3/atom runs at %.3f", v);
        // also when that relaxation is only not converged
        long turn = 0;
        const Altered noisy(cuau, [&turn](const Structure&, EvalResult& r) { r.forces[0].x += ++turn % 2 ? 2e-2 : -2e-2; });
        rng.seed(11);
        const double w = mc_ordering(small, noisy, 0, 1, 0.25, 0, rng).volume() / 48;
        CHECK(turn > 500 && std::abs(w - v) < 0.1, "with noisy forces it runs at %.3f, after %ld evaluations", w, turn);
    }
    // the relaxation of the volume comes first, so count from its last evaluation
    long relaxing = 0;
    const Altered counted(cuau, [&](const Structure&, EvalResult&) { ++relaxing; });
    { std::mt19937 rng(11); (void)mc_ordering(start(), counted, 0, 1, 0.25, 0, rng); }
    const std::pair<double, long> wrong[] = {{nan, 0}, {-inf, 0}, {-inf, 1}};   // the energy, and which trial has it (0: the start)
    for (const auto& w : wrong)
        for (double shift : {0.0, 10.0}) {   // eV/atom; with the second every energy is above 0
            long calls = 0;
            const Altered bad(cuau, [&](const Structure& t, EvalResult& r) { r.energy += shift * double(t.size()); if (++calls == relaxing + w.second) r.energy = w.first; });
            const double got = anneal(bad, sweeps);
            CHECK(calls == relaxing + sweeps * 48 && got < random - 0.010, "an energy of %g for %s, the others moved by %g eV/atom: %.4f eV/atom, where a random occupancy has %.4f and the control %.4f", w.first, w.second ? "the first trial" : "the start", shift, got, random, ordered);
        }
    // a relaxation of the volume without a result: the annealing keeps the volume it was given
    for (int kind = 0; kind < 2; ++kind) {
        long calls = 0;
        const Altered bad(cuau, [&](const Structure&, EvalResult& r) {
            if (++calls > 2) return;
            if (kind == 0) r.energy = nan;
            else { r.forces[0].y += 1e200; r.forces[1].y -= 1e200; }
        });
        std::mt19937 rng(11);
        const Structure t = mc_ordering(start(), bad, 0, 1, 0.25, sweeps, rng);
        CHECK(t.finite() && std::abs(t.volume() / double(t.size()) - 13.2) < 1e-9 && relax(t, cuau).energy / double(t.size()) < random - 0.010, "a volume relaxation without a result (%s): %.6f A^3/atom",
              kind ? "forces of 1e200 eV/A" : "NaN energy", t.volume() / double(t.size()));
    }
}

// The whole search, and what its report says.
static void nonfinite_search() {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    ZhouEAM cuau({"Cu", "Au"});
    SearchOptions o;
    o.verbose = false; o.prototypes = {"L1_2"}; o.ss_parents.clear(); o.mc_parents.clear(); o.md_steps = 20; o.md_T = 1e300;
    const std::string no_md = "NOT ASSESSED (the heat-and-quench run is not finite)";
    const auto R = binary_search("Cu", "Au", cuau, o);
    int screened = 0, not_assessed = 0;
    for (const auto& c : R.candidates) if (c.screened) { ++screened; not_assessed += c.elastic.mechanically_stable && !c.thermal.retained && c.verdict == no_md; }
    CHECK(screened == 2 && not_assessed == screened, "a search at 1e300 K: %d of %d screened candidates are not assessed", not_assessed, screened);
    const fs::path dir = scratch_dir("nonfinite");
    write_report_json((dir / "report.json").string(), R);
    Json J;
    const bool valid = JsonParser::parse(slurp(dir / "report.json"), J);
    CHECK(valid, "the report of that search is not valid JSON");
    if (valid) {
        int nulls = 0, blocks = 0;
        for (const auto& cj : J.get("candidates")->arr)
            if (const Json* sc = cj.get("screen")) {
                ++blocks;
                nulls += sc->get("md_rms_disp")->t == Json::Null && sc->get("dE_quench")->t == Json::Null && sc->get("max_site_shift")->t == Json::Null &&
                         sc->get("md_T")->t == Json::Num && sc->get("bulk_GPa")->t == Json::Num && sc->get("verdict")->str == no_md;
            }
        CHECK(blocks == screened && nulls == blocks, "%d of %d screen blocks say null for the three numbers of the run, and that it was not assessed", nulls, blocks);
    }

    // a search in which one candidate has no finite energy (B2: two atoms, one of each; a point of the hull, and
    // screened, in the search as it should be): that candidate is still listed, but not converged, no point of the hull
    // and not screened, and every other candidate comes out as before
    o.md_T = 600; o.prototypes = {"L1_2", "B2"};
    const auto clean = binary_search("Cu", "Au", cuau, o);
    const Altered no_b2(cuau, [nan](const Structure& t, EvalResult& r) { if (t.size() == 2 && t.species[0] != t.species[1]) r.energy = nan; });
    const auto holed = binary_search("Cu", "Au", no_b2, o);
    CHECK(holed.candidates.size() == clean.candidates.size() && holed.hull.size() + 1 == clean.hull.size(), "one candidate without a finite energy: %zu candidates (%zu), %zu hull points (%zu with it)",
          holed.candidates.size(), clean.candidates.size(), holed.hull.size(), clean.hull.size());
    int bad_b2 = 0, same = 0, clean_stable = 0;
    for (std::size_t k = 0; k < holed.candidates.size() && k < clean.candidates.size(); ++k) {
        const auto& h = holed.candidates[k]; const auto& c = clean.candidates[k];
        clean_stable += starts_with(c.verdict, "STABLE");
        if (starts_with(c.label, "B2")) {
            bool on_hull = false;
            for (const auto& p : holed.hull) on_hull = on_hull || p.id == h.id;
            bad_b2 += c.screened && c.e_hull < 1e-9 && !h.converged && std::isnan(h.e_per_atom) && std::isnan(h.ef) && std::isnan(h.e_hull) && !h.screened && h.verdict.empty() && !on_hull;
        } else same += h.e_per_atom == c.e_per_atom && h.ef == c.ef && h.screened == c.screened && h.verdict == c.verdict;
    }
    CHECK(bad_b2 == 1 && same + 1 == int(clean.candidates.size()) && clean_stable == 2, "B2 without a finite energy: %d B2 candidate left out as it should be, %d of the other %zu unchanged (%d stable in the clean search)",
          bad_b2, same, clean.candidates.size() - 1, clean_stable);
    write_report_json((dir / "holed.json").string(), holed);
    CHECK(JsonParser::parse(slurp(dir / "holed.json"), J), "the report of the search with a candidate without a finite energy is not valid JSON");

    // solid solutions of which no seed has a finite energy: the entry is still theirs. It used to be a copy of the first
    // candidate, fcc Cu, under the name "SS-fcc (avg of 2) Cu". Without a seed there is no entry.
    o.prototypes = {"L1_2"}; o.ss_parents = {"fcc"}; o.ss_fractions = {0.5}; o.ss_seeds = 2;
    const Altered no_ss(cuau, [nan](const Structure& t, EvalResult& r) { if (t.size() == 48) r.energy = nan; });
    const auto S = binary_search("Cu", "Au", no_ss, o);
    const Candidate& ss = S.candidates.back();
    CHECK(S.candidates.size() == R.candidates.size() + 1 && ss.source == "solid-solution" && ss.label == "SS-fcc (avg of 2) CuAu" && ss.relaxed.size() == 48 && ss.x == 0.5 &&
          std::isnan(ss.e_per_atom) && !ss.converged && !ss.screened, "a solid solution without a finite energy: '%s' (%s), x = %g, E = %g", ss.label.c_str(), ss.source.c_str(), ss.x, ss.e_per_atom);
    // one of the seeds is enough: the mean has no energy then, and nothing that has none is converged
    std::vector<int> first;
    const Altered one_seed(cuau, [&](const Structure& t, EvalResult& r) {
        if (t.size() != 48) return;
        if (first.empty()) first = t.species;
        if (t.species == first) r.energy = nan;
    });
    const Candidate mean = binary_search("Cu", "Au", one_seed, o).candidates.back();
    CHECK(mean.source == "solid-solution" && std::isnan(mean.e_per_atom) && !mean.converged && !mean.screened, "the mean of two seeds, one without an energy: E = %g, converged %d", mean.e_per_atom, int(mean.converged));
    // Seeds whose relaxations are only not converged have a mean energy, and the mean says that they are not. (Argon and
    // krypton with nearest neighbours only: these relaxations make all the steps they may.)
    LJParams near; near.rc = 4.5;
    const LennardJones arkr({"Ar", "Kr"}, near);
    long moves = 0;
    const Altered rough_ss(arkr, [&moves](const Structure& t, EvalResult& r) { if (t.size() == 48) r.forces[0].x += ++moves % 2 ? 3e-3 : -3e-3; });
    SearchOptions noble = o;
    noble.volume_per_atom = {38, 38};
    const Candidate blurred = binary_search("Ar", "Kr", rough_ss, noble).candidates.back();
    CHECK(blurred.source == "solid-solution" && std::isfinite(blurred.e_per_atom) && !blurred.converged, "the mean of two seeds with noisy forces: E = %g, converged %d after %ld evaluations", blurred.e_per_atom, int(blurred.converged), moves);
    o.ss_seeds = 0;
    CHECK(binary_search("Cu", "Au", cuau, o).candidates.size() == R.candidates.size(), "no seed, no solid solution");
    o.ss_parents.clear();

    // The Monte Carlo stage with forces of 1e200 eV/A on its cells: the relaxation of the volume has no result, and neither
    // has the candidate. The search goes on; if it ended there, the results of every stage before would be lost.
    o.mc_parents = {"fcc"}; o.mc_fractions = {0.25}; o.mc_sweeps = 1; o.ss_seeds = 2;
    const Altered no_mc(cuau, [](const Structure& t, EvalResult& r) { if (t.size() == 48) { r.forces[0].y += 1e200; r.forces[1].y -= 1e200; } });
    const auto M = binary_search("Cu", "Au", no_mc, o);
    const Candidate& mc = M.candidates.back();
    CHECK(M.candidates.size() == R.candidates.size() + 1 && mc.source == "mc-ordering" && mc.label == "MC-fcc Cu3Au" && std::isnan(mc.e_per_atom) && !mc.converged && !mc.screened, "a Monte Carlo cell without a result: '%s', E = %g", mc.label.c_str(), mc.e_per_atom);
    o.mc_parents.clear();
    // Elements whose relaxations are only not converged do give references, and both phases stay stable. With a screening
    // window of 0 the points of the hull are still screened.
    long turn = 0;
    const Altered noisy(cuau, [&turn](const Structure& t, EvalResult& r) { if (t.fraction(0) == 1 || t.fraction(1) == 1) r.forces[0].x += ++turn % 2 ? 3e-3 : -3e-3; });
    o.screen_window = 0;
    const auto N = binary_search("Cu", "Au", noisy, o);
    int elements = 0, rough = 0, stable = 0;
    for (const auto& c : N.candidates) { elements += c.source == "element"; rough += c.source == "element" && !c.converged; stable += starts_with(c.verdict, "STABLE"); }
    CHECK(elements == 6 && rough == 6 && stable == 2, "a search with noisy forces on the elements: %d of %d of their structures are not converged, %d phases are stable", rough, elements, stable);
    o.screen_window = 0.030;

    // An element with a structure whose energy is not finite has no reference: the missing one may be its ground state,
    // and with the next lowest as reference every compound would look more stable than it is.
    const Altered no_fcc_cu(cuau, [nan](const Structure& t, EvalResult& r) { if (t.size() == 4 && t.fraction(0) == 1) r.energy = nan; });
    const Altered no_au(cuau, [nan](const Structure& t, EvalResult& r) { if (t.fraction(1) == 1) r.energy = nan; });
    CHECK(thrown_by([&] { (void)binary_search("Cu", "Au", no_fcc_cu, o); }) == "binary_search: the energy of A1 (fcc) Cu is not finite, so the reference of Cu is not known" &&
          thrown_by([&] { (void)binary_search("Cu", "Au", no_au, o); }) == "binary_search: the energy of A1 (fcc) Au is not finite, so the reference of Au is not known",
          "a search with an incomplete reference must stop: %s", thrown_by([&] { (void)binary_search("Cu", "Au", no_fcc_cu, o); }).c_str());
    long asked = 0;
    const Altered counted(cuau, [&asked](const Structure&, EvalResult&) { ++asked; });
    o.phonons = true;
    for (double tol : {nan, HUGE_VAL, -HUGE_VAL}) {
        o.phonon_opt.imag_tol_THz = tol;
        CHECK(thrown_by([&] { (void)binary_search("Cu", "Au", counted, o); }) == "binary_search: phonon_opt.imag_tol_THz must be finite" && asked == 0, "a tolerance of %g THz must be refused before the search, not after %ld evaluations", tol, asked);
    }
    fs::remove_all(dir);
}

static void test_nonfinite() {
    std::puts("[nonfinite] no part of the stability screen gives a result on numbers that are not finite (geometry, relaxation, elastic constants, heat-and-quench, phonons, hull, search)");
    ZhouEAM cu({"Cu"});
    Structure s = proto("A1", 0, 0);
    s.deform(Mat3::diag(3.6148, 3.6148, 3.6148));
    s = relax(s, cu, RelaxOptions{CellMode::Full, 1e-3, 3000}).s;
    nonfinite_geometry(cu, s);
    nonfinite_relax(cu, s);
    nonfinite_elastic(cu);
    nonfinite_thermal(cu, s);
    nonfinite_phonons(cu, s);
    nonfinite_hull_and_verdict();
    ZhouEAM cuau({"Cu", "Au"});
    nonfinite_annealing(cuau);
    nonfinite_search();
}

static void test_structure_misc() {
    std::puts("[structure_misc] composition/fraction/supercell bookkeeping; error paths for unknown elements, prototypes and parents");
    const Structure l12 = proto("L1_2", 0, 1);   // 3 A + 1 B per cell
    const auto comp = l12.composition();
    CHECK(l12.size() == 4 && comp.at(0) == 3 && comp.at(1) == 1, "L1_2 composition %d/%d", comp.count(0) ? comp.at(0) : -1, comp.count(1) ? comp.at(1) : -1);
    CHECK(std::abs(l12.fraction(1) - 0.25) < 1e-15 && std::abs(l12.fraction(0) - 0.75) < 1e-15 && l12.fraction(7) == 0.0, "L1_2 fractions");
    Structure empty;
    CHECK(empty.size() == 0 && empty.fraction(0) == 0.0 && empty.composition().empty(), "empty structure: fraction must be 0, not NaN");
    const Structure sc = l12.supercell(2, 3, 4);
    const auto cc = sc.composition();
    CHECK(sc.size() == 24 * l12.size() && cc.at(0) == 72 && cc.at(1) == 24, "supercell atom counts (%zu)", sc.size());
    CHECK(std::abs(sc.volume() - 24 * l12.volume()) < 1e-9 * sc.volume(), "supercell volume %.6f vs %.6f", sc.volume(), 24 * l12.volume());
    CHECK(std::abs(sc.fraction(1) - l12.fraction(1)) < 1e-15, "supercell keeps composition");
    // every supercell position equals a cell position plus a lattice translation of the small cell
    int bad = 0;
    for (std::size_t k = 0; k < sc.size(); ++k) {
        const Vec3 f = l12.to_frac(sc.pos[k]);
        const std::size_t base = k % l12.size();
        const Vec3 d = f - l12.to_frac(l12.pos[base]);
        if (std::abs(d.x - std::round(d.x)) > 1e-9 || std::abs(d.y - std::round(d.y)) > 1e-9 || std::abs(d.z - std::round(d.z)) > 1e-9 || sc.species[k] != l12.species[base]) ++bad;
    }
    CHECK(bad == 0, "%d supercell sites are not lattice translates of the unit cell", bad);

    bool threw = false; std::string msg;
    try { ZhouEAM bad_el({"Cu", "Xx"}); } catch (const std::runtime_error& e) { threw = true; msg = e.what(); }
    CHECK(threw && msg.find("Xx") != std::string::npos && msg.find("supported") != std::string::npos && msg.find("Cu") != std::string::npos, "unknown element message: '%s'", msg.c_str());
    CHECK(ZhouEAM::lookup("Xx") == nullptr && ZhouEAM::lookup("Cu") != nullptr && ZhouEAM::lookup("cu") == nullptr, "lookup is exact and null-safe");
    CHECK(ZhouEAM::supported().find("Au") != std::string::npos, "supported() lists Au");
    ZhouEAM cuau({"Cu", "Au"});
    CHECK(cuau.index_of("Cu") == 0 && cuau.index_of("Au") == 1, "index_of");
    threw = false; msg.clear();
    try { cuau.index_of("Fe"); } catch (const std::runtime_error& e) { threw = true; msg = e.what(); }
    CHECK(threw && msg.find("Fe") != std::string::npos, "index_of unknown element must throw");
    CHECK(cuau.cutoff() > 4 && cuau.cutoff() < 12 && cuau.mass(0) > 60 && cuau.mass(0) < 66 && cuau.mass(1) > 195 && cuau.mass(1) < 200 && cuau.name() == "Zhou04-EAM",
          "potential metadata (rc %.3f, mass Cu %.2f, Au %.2f)", cuau.cutoff(), cuau.mass(0), cuau.mass(1));
    threw = false;
    try { parent_supercell("sc", 2, 0); } catch (const std::runtime_error&) { threw = true; }
    CHECK(threw, "unknown parent lattice must throw");
    for (const char* par : {"fcc", "bcc", "hcp"}) {
        const Structure p = parent_supercell(par, 2, 1);
        bool all1 = true; for (int sp : p.species) all1 &= sp == 1;
        CHECK(p.size() > 0 && all1, "%s parent supercell is single-species", par);
    }
}

static void test_io_roundtrip() {
    std::puts("[io] POSCAR / extxyz / report.json writers: round trip against the in-memory structure, valid JSON, escaping");
    test_json_helper_selfcheck();
    const fs::path dir = scratch_dir("io");
    const std::vector<std::string> els{"Cu", "Au"};

    // --- POSCAR, mixed species, rattled triclinic cell
    const Structure s = rattled("L1_1", 2, 1, 2, 3.75, 0.05, 11);
    write_poscar((dir / "mixed.POSCAR").string(), s, els);
    auto L = read_lines(dir / "mixed.POSCAR");
    CHECK(L.size() == 8 + s.size(), "POSCAR has %zu lines, expected %zu", L.size(), 8 + s.size());
    if (L.size() == 8 + s.size()) {
        CHECK(L[0] == s.label && L[1] == "1.0", "POSCAR title/scale '%s' '%s'", L[0].c_str(), L[1].c_str());
        double cell_err = 0;
        for (int i = 0; i < 3; ++i) { const auto v = numbers(L[2 + i]); if (v.size() != 3) { cell_err = 1e9; break; } for (int k = 0; k < 3; ++k) cell_err = std::max(cell_err, std::abs(v[k] - s.cell(i, k))); }
        CHECK(cell_err < 1e-9, "POSCAR cell differs from structure by %.2e", cell_err);
        CHECK(L[5] == " Cu Au" && numbers(L[6]).size() == 2 && int(numbers(L[6])[0]) == int(s.size()) / 2 && int(numbers(L[6])[1]) == int(s.size()) / 2, "POSCAR species/count lines '%s' / '%s'", L[5].c_str(), L[6].c_str());
        CHECK(L[7] == "Direct", "POSCAR coordinate mode '%s'", L[7].c_str());
        // coordinates are grouped by species in header order; compare with the structure
        std::size_t row = 8; double pos_err = 0;
        for (int e = 0; e < 2; ++e) for (std::size_t i = 0; i < s.size(); ++i) if (s.species[i] == e) {
            const auto v = numbers(L[row++]); const Vec3 f = s.to_frac(s.pos[i]);
            if (v.size() != 3) { pos_err = 1e9; continue; }
            pos_err = std::max({pos_err, std::abs(v[0] - f.x), std::abs(v[1] - f.y), std::abs(v[2] - f.z)});
        }
        CHECK(pos_err < 1e-9, "POSCAR fractional coordinates differ by %.2e", pos_err);
    }
    // single-species structures list only the species that is present, even if it is the second element
    Structure au = proto("A1", 1, 1).supercell(2, 2, 2);
    write_poscar((dir / "au.POSCAR").string(), au, els);
    L = read_lines(dir / "au.POSCAR");
    CHECK(L.size() == 8 + au.size() && L[5] == " Au" && int(numbers(L[6])[0]) == int(au.size()), "pure-Au POSCAR header '%s' '%s'", L.size() > 6 ? L[5].c_str() : "", L.size() > 6 ? L[6].c_str() : "");

    // --- extxyz
    write_extxyz((dir / "mixed.xyz").string(), s, els, -3.5);
    L = read_lines(dir / "mixed.xyz");
    CHECK(L.size() == 2 + s.size() && int(numbers(L[0])[0]) == int(s.size()), "extxyz has %zu lines", L.size());
    if (L.size() == 2 + s.size()) {
        const std::string& h = L[1];
        const auto q0 = h.find("Lattice=\""), q1 = q0 == std::string::npos ? q0 : h.find('"', q0 + 9);
        CHECK(q0 != std::string::npos && q1 != std::string::npos, "extxyz header has no Lattice=\"...\"");
        if (q0 != std::string::npos && q1 != std::string::npos) {
            const auto lv = numbers(h.substr(q0 + 9, q1 - q0 - 9));
            double e = lv.size() == 9 ? 0 : 1e9;
            for (std::size_t k = 0; k < lv.size() && k < 9; ++k) e = std::max(e, std::abs(lv[k] - s.cell.m[k]));
            CHECK(e < 1e-7, "extxyz lattice differs by %.2e (%zu numbers)", e, lv.size());
        }
        CHECK(h.find("Properties=species:S:1:pos:R:3") != std::string::npos && h.find("energy=-3.5") != std::string::npos && h.find("pbc=\"T T T\"") != std::string::npos,
              "extxyz header fields: %s", h.c_str());
        double pe = 0; bool names = true;
        for (std::size_t i = 0; i < s.size(); ++i) {
            std::istringstream in(L[2 + i]); std::string sp; double x, y, z; in >> sp >> x >> y >> z;
            names &= sp == els[s.species[i]];
            pe = std::max({pe, std::abs(x - s.pos[i].x), std::abs(y - s.pos[i].y), std::abs(z - s.pos[i].z)});
        }
        CHECK(names && pe < 1e-7, "extxyz atoms: species ok=%d, max position error %.2e", names, pe);
    }

    // --- json_escape
    CHECK(json_escape("plain") == "plain" && json_escape("a\"b") == "a\\\"b" && json_escape("c\\d") == "c\\\\d" && json_escape("") == "", "json_escape basic cases");
    CHECK(json_escape("a\nb\tc") == "a\\nb\\tc" && json_escape(std::string("x\x01y\x1f\0z", 6)) == "x\\u0001y\\u001f\\u0000z" &&
          json_escape("\xc3\x85 \x7f") == "\xc3\x85 \x7f", "json_escape: control characters, NUL included, as \\n, \\t or \\u00XX; UTF-8 and DEL unchanged");
    // every ASCII byte: the 32 control characters as \n, \t or \u00XX, the quote and the backslash behind a backslash,
    // and the other 94 as they are, the slash and DEL among them
    {
        int wrong = 0;
        for (int ch = 0; ch < 0x80; ++ch) {
            char u[8];
            std::snprintf(u, sizeof u, "\\u%04x", unsigned(ch));
            const std::string want = ch == '\n' ? "\\n" : ch == '\t' ? "\\t" : ch < 0x20 ? u : ch == '"' ? "\\\"" : ch == '\\' ? "\\\\" : std::string(1, char(ch));
            wrong += json_escape(std::string(1, char(ch))) != want;
        }
        CHECK(wrong == 0, "json_escape is wrong for %d of the 128 ASCII bytes", wrong);
    }
    // well-formed UTF-8 is unchanged: the first and the last sequence of each of the eight multi-byte forms of RFC 3629's grammar
    // (U+0080 and U+07FF; U+0800 and U+0FFF; U+1000 and U+CFFF; U+D000 and U+D7FF; U+E000 and U+FFFF; U+10000 and
    // U+3FFFF; U+40000 and U+FFFFF; U+100000 and U+10FFFF), then some ordinary characters
    for (const char* ok : {"\xc2\x80", "\xdf\xbf", "\xe0\xa0\x80", "\xe0\xbf\xbf", "\xe1\x80\x80", "\xec\xbf\xbf", "\xed\x80\x80", "\xed\x9f\xbf",
                           "\xee\x80\x80", "\xef\xbf\xbf", "\xf0\x90\x80\x80", "\xf0\xbf\xbf\xbf", "\xf1\x80\x80\x80", "\xf3\xbf\xbf\xbf", "\xf4\x80\x80\x80", "\xf4\x8f\xbf\xbf",
                           "\xc3\x85", "\xe2\x82\xac", "\xf0\x9f\x98\x80", "a\xc3\x85" "b\xe2\x82\xac" "c"})
        CHECK(json_escape(ok) == ok && mini_json::is_utf8(ok), "json_escape changed well-formed UTF-8 (%zu bytes starting 0x%02x)", std::strlen(ok), static_cast<unsigned char>(ok[0]));
    // every byte that is not part of a well-formed sequence becomes \ufffd: a byte that is no lead byte, a stray
    // continuation, a sequence cut short (at the end of the input or by another character), an overlong form, a
    // surrogate, and anything above U+10FFFF. The list has the nearest neighbour of each well-formed edge above that
    // has one: the last overlong form of each length, the first and the last surrogate, and U+110000.
    const std::pair<const char*, const char*> bad[] = {
        {"\xff", "\\ufffd"}, {"\x80", "\\ufffd"}, {"\xc3", "\\ufffd"}, {"\xc3(", "\\ufffd("}, {"\xe2\x82", "\\ufffd\\ufffd"}, {"\xe1\x80" "A", "\\ufffd\\ufffdA"},
        {"\xf0\x90\x80", "\\ufffd\\ufffd\\ufffd"}, {"\xf1\x80" "AB", "\\ufffd\\ufffdAB"}, {"\xf4\x80\x80" "A", "\\ufffd\\ufffd\\ufffdA"},
        {"\xc0\xaf", "\\ufffd\\ufffd"}, {"\xc1\xbf", "\\ufffd\\ufffd"}, {"\xe0\x80\x80", "\\ufffd\\ufffd\\ufffd"}, {"\xe0\x9f\xbf", "\\ufffd\\ufffd\\ufffd"},
        {"\xf0\x80\x80\x80", "\\ufffd\\ufffd\\ufffd\\ufffd"}, {"\xf0\x8f\xbf\xbf", "\\ufffd\\ufffd\\ufffd\\ufffd"},
        {"\xed\xa0\x80", "\\ufffd\\ufffd\\ufffd"}, {"\xed\xbf\xbf", "\\ufffd\\ufffd\\ufffd"}, {"\xf4\x90\x80\x80", "\\ufffd\\ufffd\\ufffd\\ufffd"},
        {"\xf5\x80\x80\x80", "\\ufffd\\ufffd\\ufffd\\ufffd"}, {"a\xff" "b", "a\\ufffdb"}, {"M\xfcller", "M\\ufffdller"}, {"\xc3\x85\xff\xc3\x85", "\xc3\x85\\ufffd\xc3\x85"}};
    for (const auto& b : bad)
        CHECK(!mini_json::is_utf8(b.first) && json_escape(b.first) == b.second && mini_json::is_utf8(json_escape(b.first)),
              "json_escape of bytes that are not UTF-8 (0x%02x...) gave '%s', expected '%s'", static_cast<unsigned char>(b.first[0]), json_escape(b.first).c_str(), b.second);
    // a character that cuts a sequence short still gets its own escape: a quote, a backslash, a newline, a tab and 0x01
    // after one byte of two, one or two of three, and one, two or three of four
    {
        const std::pair<const char*, const char*> after[] = {{"\"", "\\\""}, {"\\", "\\\\"}, {"\n", "\\n"}, {"\t", "\\t"}, {"\x01", "\\u0001"}};
        int tried = 0, wrong = 0;
        for (const char* cut : {"\xc3", "\xe2", "\xe2\x82", "\xf0", "\xf0\x90", "\xf0\x90\x80"})
            for (const auto& a : after) {
                std::string want;
                for (std::size_t k = 0; k < std::strlen(cut); ++k) want += "\\ufffd";
                ++tried;
                wrong += json_escape(std::string(cut) + a.first) != want + a.second;
            }
        CHECK(tried == 30 && wrong == 0, "json_escape: an escape after a sequence cut short is wrong in %d of %d cases", wrong, tried);
    }
    // The same rule against a second implementation: every byte from 0x80 up in first place, alone and followed by
    // one, two or three more. The second byte comes from both sides of every edge of the second-byte ranges
    // (0x7f|0x80, 0x8f|0x90, 0x9f|0xa0, 0xbf|0xc0), or is a letter, a lead byte or 0xff. The third and the fourth come
    // from both sides of the continuation range, or are a letter.
    {
        const unsigned char second[] = {0x41, 0x7f, 0x80, 0x8f, 0x90, 0x9f, 0xa0, 0xbf, 0xc0, 0xc3, 0xe1, 0xff}, later[] = {0x41, 0x7f, 0x80, 0xbf, 0xc0};
        long swept = 0, wrong = 0;
        std::string first_wrong;
        auto sweep = [&](const std::string& s) {
            const std::string got = json_escape(s);
            ++swept;
            if (got == escape_by_decoding(s) && mini_json::is_utf8(got)) return;
            if (!wrong++) for (unsigned char ch : s) { char h[4]; std::snprintf(h, sizeof h, "%02x ", ch); first_wrong += h; }
        };
        for (int b0 = 0x80; b0 <= 0xff; ++b0) {
            std::string s(1, char(b0));
            sweep(s);
            for (unsigned char b1 : second) {
                s.resize(1); s += char(b1); sweep(s);
                for (unsigned char b2 : later) {
                    s.resize(2); s += char(b2); sweep(s);
                    for (unsigned char b3 : later) { s.resize(3); s += char(b3); sweep(s); }
                }
            }
        }
        CHECK(swept == 128 * (1 + 12 + 12 * 5 + 12 * 5 * 5) && wrong == 0, "json_escape differs from the decoding rule on %ld of %ld byte strings, the first is %s", wrong, swept, first_wrong.c_str());
    }

    // --- report.json from a synthetic result with awkward labels
    SearchResult R;
    R.A = "Cu"; R.B = "Au"; R.potential = "Zhou04-EAM"; R.muA = -3.54; R.muB = -3.79; R.refA = "fcc \"A1\""; R.refB = "fcc\\A1";
    R.hull = {{0, 0, 0}, {0.25, -0.09, 1}, {1, 0, 2}};
    Candidate c0; c0.id = 0; c0.source = "prototype"; c0.label = "L1_2 \"Cu3Au\""; c0.parent = "fcc"; c0.relaxed = proto("L1_2", 0, 1); c0.x = 0.25; c0.e_per_atom = -3.6; c0.ef = -0.09;
    c0.vol_per_atom = 12.5; c0.converged = true; c0.screened = true; c0.verdict = "STABLE (on \"hull\")"; c0.elastic.bulk_voigt = 140; c0.elastic.shear_voigt = 40; c0.elastic.eigen[0] = 25;
    c0.elastic.C[0][0] = 190; c0.elastic.C[0][1] = 120; c0.elastic.C[3][3] = 70; c0.thermal.T = 600; c0.thermal.rms_disp = 0.2; c0.thermal.retained = true;
    Candidate c1 = c0; c1.id = 1; c1.label = "plain"; c1.screened = false; c1.converged = false;
    R.candidates = {c0, c1};
    write_report_json((dir / "synthetic.json").string(), R);
    Json J;
    const bool valid = JsonParser::parse(slurp(dir / "synthetic.json"), J);
    CHECK(valid, "synthetic report.json is not valid JSON");
    if (valid) {
        CHECK(J.get("system") && J.get("system")->arr.size() == 2 && J.get("system")->arr[1].str == "Au" && J.get("potential") && J.get("potential")->str == "Zhou04-EAM", "report system/potential");
        const Json* ref = J.get("reference");
        CHECK(ref && ref->get("Cu") && ref->get("Cu")->get("phase") && ref->get("Cu")->get("phase")->str == "fcc \"A1\"" && ref->get("Au")->get("phase")->str == "fcc\\A1" &&
              std::abs(ref->get("Cu")->get("mu")->num + 3.54) < 1e-9, "report reference block / escaping round trip");
        CHECK(J.get("hull") && J.get("hull")->arr.size() == 3 && std::abs(J.get("hull")->arr[1].get("ef")->num + 0.09) < 1e-9, "report hull");
        const Json* cand = J.get("candidates");
        CHECK(cand && cand->arr.size() == 2, "report candidate count");
        if (cand && cand->arr.size() == 2) {
            const Json& a = cand->arr[0]; const Json& b = cand->arr[1];
            CHECK(a.get("label")->str == "L1_2 \"Cu3Au\"" && a.get("natoms")->num == 4 && a.get("converged")->num == 1 && b.get("converged")->t == Json::Bool && b.get("converged")->num == 0, "candidate fields / label escaping round trip");
            const Json* sc = a.get("screen");
            CHECK(sc && sc->get("verdict")->str == "STABLE (on \"hull\")" && sc->get("bulk_GPa")->num == 140 && sc->get("C44")->num == 70 && sc->get("md_T")->num == 600, "screen block");
            CHECK(b.get("screen") == nullptr, "unscreened candidates must not have a screen block");
        }
    }
    // every string is escaped, the element and potential names included (an external worker chooses its own name)
    SearchResult W = R;
    W.A = "C\"u"; W.B = "A\\u"; W.potential = "external:say \"hi\"\n\tbye"; W.candidates[0].parent = "f\"cc"; W.candidates[0].source = "pro\\to";
    write_report_json((dir / "awkward.json").string(), W);
    const bool wvalid = JsonParser::parse(slurp(dir / "awkward.json"), J);
    CHECK(wvalid, "report.json with quotes, backslashes and control characters in the names is not valid JSON");
    if (wvalid) {
        const Json* sys = J.get("system");
        const Json* ref = J.get("reference");
        const Json* cand = J.get("candidates");
        CHECK(sys && sys->arr.size() == 2 && sys->arr[0].str == W.A && sys->arr[1].str == W.B && J.get("potential") && J.get("potential")->str == W.potential,
              "system / potential escaping round trip");
        CHECK(ref && ref->get(W.A) && ref->get(W.B), "reference keys escaping round trip");
        CHECK(cand && !cand->arr.empty() && cand->arr[0].get("parent")->str == "f\"cc" && cand->arr[0].get("source")->str == "pro\\to",
              "candidate parent / source escaping round trip");
    }
    // names that are not UTF-8 (a Latin-1 worker name, a truncated sequence, a surrogate): the file is still UTF-8 and JSON
    SearchResult U = R;
    U.A = "C\xff"; U.B = "A\xc3"; U.potential = "external:M\xfcller \xed\xa0\x80"; U.refA = "f\x80"; U.candidates[0].label = "L\xc0\xaf";
    U.candidates[0].parent = "p\xf5"; U.candidates[0].source = "s\xe2\x82"; U.candidates[0].verdict = "V\xff";
    write_report_json((dir / "notutf8.json").string(), U);
    const std::string utext = slurp(dir / "notutf8.json");
    CHECK(mini_json::is_utf8(utext), "report.json with names that are not UTF-8 is not UTF-8 itself");
    const bool uvalid = JsonParser::parse(utext, J);
    CHECK(uvalid, "report.json with names that are not UTF-8 is not valid JSON");
    if (uvalid) {
        const std::string fffd = "\xef\xbf\xbd";   // U+FFFD
        const Json* cand = J.get("candidates");
        CHECK(J.get("system")->arr[0].str == "C" + fffd && J.get("system")->arr[1].str == "A" + fffd &&
              J.get("potential")->str == "external:M" + fffd + "ller " + fffd + fffd + fffd && J.get("reference")->get("C" + fffd) != nullptr,
              "system, potential and reference keys: each bad byte must read back as U+FFFD (potential '%s')", J.get("potential")->str.c_str());
        CHECK(cand && !cand->arr.empty() && cand->arr[0].get("label")->str == "L" + fffd + fffd && cand->arr[0].get("parent")->str == "p" + fffd &&
              cand->arr[0].get("source")->str == "s" + fffd + fffd && cand->arr[0].get("screen")->get("verdict")->str == "V" + fffd,
              "label, parent, source and verdict: each bad byte must read back as U+FFFD");
    }
    // JSON has no inf and no nan: every non-finite number is written as null, and the finite ones stay numbers
    SearchResult N = R;
    const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    N.muA = inf; N.muB = -inf; N.hull[1].x = nan; N.hull[1].ef = inf;
    {
        Candidate& c = N.candidates[0];
        c.x = nan; c.e_per_atom = inf; c.ef = nan; c.e_hull = -inf; c.vol_per_atom = nan;
        c.elastic.bulk_voigt = inf; c.elastic.shear_voigt = nan; c.elastic.eigen[0] = -inf; c.elastic.C[0][0] = nan; c.elastic.C[0][1] = inf; c.elastic.C[3][3] = nan;
        c.thermal.T = inf; c.thermal.rms_disp = nan; c.thermal.dE_quench_per_atom = -inf; c.thermal.max_site_shift = nan;
        c.phonons.computed = true; c.phonons.min_THz = nan; c.phonons.max_THz = inf; c.phonons.gamma_acoustic_THz = nan;
        c.phonons.imag_tol_THz = inf; c.phonons.asr_violation = nan; c.phonons.min_width = -inf;
    }
    N.candidates[1].e_per_atom = -3.654321;   // written after the nulls: a null must leave the stream's format alone
    write_report_json((dir / "nonfinite.json").string(), N);
    const std::string ntext = slurp(dir / "nonfinite.json");
    CHECK(ntext.find("inf") == std::string::npos && ntext.find("nan") == std::string::npos, "report.json must not contain inf or nan:\n%s", ntext.c_str());
    CHECK(ntext.find("\"e_per_atom\": -3.65432, \"ef\": -0.09, ") != std::string::npos, "a finite number after the nulls is not spelt as before:\n%s", ntext.c_str());
    const bool nvalid = JsonParser::parse(ntext, J);
    CHECK(nvalid, "report.json with non-finite numbers is not valid JSON");
    if (nvalid) {
        auto null = [](const Json* v) { return v && v->t == Json::Null; };
        auto all_null = [&](const Json* o, std::initializer_list<const char*> keys) { bool a = o != nullptr; for (const char* k : keys) a = a && null(o->get(k)); return a; };
        const Json& c0 = J.get("candidates")->arr[0]; const Json& c1 = J.get("candidates")->arr[1];
        CHECK(null(J.get("reference")->get("Cu")->get("mu")) && null(J.get("reference")->get("Au")->get("mu")) && all_null(&J.get("hull")->arr[1], {"x", "ef"}), "reference mu and hull point must be null");
        CHECK(all_null(&c0, {"x", "e_per_atom", "ef", "e_hull", "vol_per_atom"}), "the candidate's non-finite numbers must be null");
        CHECK(all_null(c0.get("screen"), {"bulk_GPa", "shear_GPa", "min_C_eig_GPa", "C11", "C12", "C44", "md_T", "md_rms_disp", "dE_quench", "max_site_shift"}), "the screen's non-finite numbers must be null");
        CHECK(c0.get("screen") && all_null(c0.get("screen")->get("phonons"), {"min_THz", "max_THz", "gamma_acoustic_THz", "imag_tol_THz", "asr_violation_eV_A2", "min_width_A"}), "the phonon block's non-finite numbers must be null");
        CHECK(c1.get("x")->t == Json::Num && c1.get("ef")->num == -0.09 && J.get("hull")->arr[0].get("ef")->t == Json::Num && c0.get("natoms")->num == 4 &&
              c0.get("screen")->get("phonons")->get("n_q")->t == Json::Num, "finite numbers and integers must stay numbers");
    }
    // finite numbers are spelt as the stream spells a double at six significant digits, which is how they were spelt
    // before detail::JsonNumber: exponents where the stream uses them, -0 and a subnormal value as numbers, and the
    // stream's format unchanged for the numbers that follow. Each of the report's 25 numbers is in one of the strings.
    SearchResult F = R;
    F.muA = -3.54321; F.muB = 1.5e-7; F.hull[1].x = 0.123456789; F.hull[1].ef = -0.0;
    {
        Candidate& c = F.candidates[0];
        c.e_per_atom = 123456789.0; c.ef = std::numeric_limits<double>::denorm_min(); c.e_hull = 1e22; c.vol_per_atom = 12.3456789;
        c.elastic.bulk_voigt = 1e-5; c.elastic.shear_voigt = 100000; c.elastic.eigen[0] = 1e6; c.thermal.T = 0.1 + 0.2;
        c.thermal.dE_quench_per_atom = -0.00123456; c.thermal.max_site_shift = 0.0499999;
        c.phonons.computed = true; c.phonons.min_THz = -0.0123456789; c.phonons.max_THz = 7.123456; c.phonons.gamma_acoustic_THz = 1e-9;
        c.phonons.imag_tol_THz = 0.1; c.phonons.asr_violation = 2.5e-12; c.phonons.min_width = 10.5;
    }
    write_report_json((dir / "numbers.json").string(), F);
    const std::string ftext = slurp(dir / "numbers.json");
    for (const char* want : {"\"mu\": -3.54321}, ", "\"mu\": 1.5e-07}},", "{\"x\": 0.123457, \"ef\": -0, \"id\": 1}",
                             "\"x\": 0.25, \"e_per_atom\": 1.23457e+08, \"ef\": 4.94066e-324, \"e_hull\": 1e+22, \"vol_per_atom\": 12.3457, \"converged\": true",
                             "\"bulk_GPa\": 1e-05, \"shear_GPa\": 100000, \"min_C_eig_GPa\": 1e+06, \"C11\": 190, \"C12\": 120, \"C44\": 70, \"md_T\": 0.3, \"md_rms_disp\": 0.2, \"dE_quench\": -0.00123456, \"max_site_shift\": 0.0499999, \"phonons\": {",
                             "\"min_THz\": -0.0123457, \"max_THz\": 7.12346, \"gamma_acoustic_THz\": 1e-09, \"n_imaginary\": 0, \"imag_tol_THz\": 0.1, \"asr_violation_eV_A2\": 2.5e-12, \"min_width_A\": 10.5, \"assessed\": "})
        CHECK(ftext.find(want) != std::string::npos, "report.json must contain %s, but it is:\n%s", want, ftext.c_str());
    CHECK(JsonParser::parse(ftext, J) && J.get("hull")->arr[1].get("ef")->t == Json::Num && J.get("candidates")->arr[0].get("ef")->t == Json::Num && J.get("candidates")->arr[0].get("ef")->num > 0,
          "report.json with -0 and a subnormal number must be valid JSON with both as numbers");
    // empty result is still valid JSON
    SearchResult E; E.A = "Cu"; E.B = "Au";
    write_report_json((dir / "empty.json").string(), E);
    CHECK(JsonParser::parse(slurp(dir / "empty.json"), J) && J.get("candidates") && J.get("candidates")->arr.empty() && J.get("hull")->arr.empty(), "empty report must be valid JSON");

    // --- report.json from a real reduced search, plus structure files for every candidate (what the CLI writes)
    SearchOptions o;
    o.verbose = false; o.mc_parents = {"fcc"}; o.mc_fractions = {0.5}; o.mc_sweeps = 10; o.ss_seeds = 1; o.md_steps = 100;
    const auto RS = binary_search("Cu", "Au", o);
    write_report_json((dir / "real.json").string(), RS);
    const bool rvalid = JsonParser::parse(slurp(dir / "real.json"), J);
    CHECK(rvalid, "report.json from a real search is not valid JSON");
    if (rvalid) {
        CHECK(J.get("candidates") && J.get("candidates")->arr.size() == RS.candidates.size() && J.get("hull")->arr.size() == RS.hull.size(), "real report sizes (%zu candidates)", RS.candidates.size());
        bool finite = true;
        for (const auto& cj : J.get("candidates")->arr) for (const char* k : {"x", "e_per_atom", "ef", "e_hull", "vol_per_atom"}) finite &= cj.get(k) && std::isfinite(cj.get(k)->num);
        CHECK(finite, "non-finite number in real report");
    }
    for (const auto& c : RS.candidates) {
        write_poscar((dir / (std::to_string(c.id) + ".POSCAR")).string(), c.relaxed, els);
        write_extxyz((dir / (std::to_string(c.id) + ".xyz")).string(), c.relaxed, els, c.e_per_atom * double(c.relaxed.size()));
    }
    int mismatch = 0;
    for (const auto& c : RS.candidates) {
        const auto P = read_lines(dir / (std::to_string(c.id) + ".POSCAR")), X = read_lines(dir / (std::to_string(c.id) + ".xyz"));
        if (P.size() != 8 + c.relaxed.size() || X.size() != 2 + c.relaxed.size()) ++mismatch;
    }
    CHECK(mismatch == 0, "%d candidates have POSCAR/xyz files with the wrong line count", mismatch);
    fs::remove_all(dir);
}

// Run a program with an argument vector, capturing stdout and stderr.
struct CmdResult { int status{-1}; std::string out; };
static CmdResult run_argv(const std::vector<std::string>& args) {
    CmdResult r;
    if (args.empty() || args[0].empty()) return r;
    std::vector<char*> av;
    av.reserve(args.size() + 1);
    for (const std::string& a : args) av.push_back(const_cast<char*>(a.c_str()));
    av.push_back(nullptr);
    int fds[2];
    if (::pipe(fds) != 0) return r;
    const pid_t pid = ::fork();
    if (pid < 0) { ::close(fds[0]); ::close(fds[1]); return r; }
    if (pid == 0) {
        ::close(fds[0]);
        if (::dup2(fds[1], STDOUT_FILENO) < 0 || ::dup2(fds[1], STDERR_FILENO) < 0) ::_exit(127);
        if (fds[1] != STDOUT_FILENO && fds[1] != STDERR_FILENO) ::close(fds[1]);
        ::execvp(av[0], av.data());
        ::_exit(127);
    }
    ::close(fds[1]);
    char buf[4096];
    for (;;) {
        const ssize_t n = ::read(fds[0], buf, sizeof buf);
        if (n > 0) r.out.append(buf, static_cast<std::size_t>(n));
        else if (n == 0) break;
        else if (errno != EINTR) break;
    }
    ::close(fds[0]);
    int st = 0;
    for (;;) {
        if (::waitpid(pid, &st, 0) == pid) break;
        if (errno != EINTR) return r;
    }
    r.status = WIFEXITED(st) ? WEXITSTATUS(st) : 128;
    return r;
}
static const char* g_cli = nullptr;

static void test_cli_exe() {
    std::puts("[cli] the atomforge executable: usage and error exit codes, elements, relax, a reduced search that writes report + structures");
    if (!g_cli) { std::puts("  skipped: run as `test_atomforge cli <path-to-atomforge>`"); return; }
    auto has = [](const CmdResult& r, const char* s) { return r.out.find(s) != std::string::npos; };

    auto r = run_argv({g_cli});
    CHECK(r.status == 1 && has(r, "atomforge") && has(r, "search <A> <B>"), "no arguments: status %d, usage expected", r.status);
    r = run_argv({g_cli, "frobnicate"});
    CHECK(r.status == 1 && has(r, "atomforge validate"), "unknown command: status %d, usage expected", r.status);

    r = run_argv({g_cli, "elements"});
    int lines = 0; for (std::size_t p = 0; (p = r.out.find("Z=", p)) != std::string::npos; ++p) ++lines;
    CHECK(r.status == 0 && lines == 17 && has(r, "  Cu ") && has(r, "  Au "), "elements: status %d, %d element lines (expected 17)", r.status, lines);

    r = run_argv({g_cli, "relax", "L1_2", "Cu", "Au"});
    CHECK(r.status == 0 && has(r, "L1_2 (Cu3Au) CuAu: E = ") && has(r, "(converged)") && has(r, "Born-stable") && !has(r, "UNSTABLE"), "relax L1_2 Cu Au: status %d\n%s", r.status, r.out.c_str());
    double E = 0, V = 0; const auto e0 = r.out.find("E = ");
    if (e0 != std::string::npos) std::sscanf(r.out.c_str() + e0, "E = %lf eV/atom, V = %lf", &E, &V);
    CHECK(E < -3.4 && E > -4.0 && V > 11 && V < 16, "relax L1_2 CuAu energy/volume per atom %.4f eV, %.3f A^3 outside the physical window", E, V);
    r = run_argv({g_cli, "relax", "A1", "Cu"});
    CHECK(r.status == 0 && has(r, " Cu: E = ") && has(r, "Born-stable"), "relax A1 Cu (single element, B defaults to A): status %d", r.status);
    r = run_argv({g_cli, "relax", "A2", "Cu"});
    CHECK(r.status == 0 && has(r, "Born-UNSTABLE"), "bcc Cu must be reported Born-UNSTABLE: status %d", r.status);
    r = run_argv({g_cli, "relax", "ZZ9", "Cu", "Au"});
    CHECK(r.status == 1 && has(r, "unknown prototype ZZ9"), "unknown prototype: status %d", r.status);
    r = run_argv({g_cli, "relax", "L1_2", "Cu", "Xx"});
    CHECK(r.status == 2 && has(r, "error:") && has(r, "Xx"), "unsupported element: status %d '%s'", r.status, r.out.c_str());
    r = run_argv({g_cli, "relax", "L1_2"});
    CHECK(r.status == 1 && has(r, "atomforge relax"), "relax with missing arguments: status %d", r.status);
    r = run_argv({g_cli, "search", "Cu"});
    CHECK(r.status == 1 && has(r, "atomforge search"), "search with missing arguments: status %d", r.status);
    r = run_argv({g_cli, "search", "Cu", "Xx", "--mc-sweeps", "1", "--md-steps", "1"});
    CHECK(r.status == 2 && has(r, "error:"), "search with unsupported element: status %d", r.status);

    // reduced search: only flags the CLI exposes, so this is the user-visible path (all parents, one seed set is too slow -> small MC/MD)
    const fs::path dir = scratch_dir("cli");
    const auto t0 = std::chrono::steady_clock::now();
    r = run_argv({g_cli, "search", "Cu", "Au", "--out", (dir / "out").string(), "--mc-sweeps", "5", "--md-steps", "100", "--T", "300"});
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("  search Cu Au (reduced): status %d in %.1f s\n", r.status, secs);
    CHECK(r.status == 0 && has(r, "Stability screen:") && has(r, "wrote ") && has(r, "report.json"), "search: status %d\n%s", r.status, r.out.c_str());
    Json J;
    const bool ok = fs::exists(dir / "out" / "report.json") && JsonParser::parse(slurp(dir / "out" / "report.json"), J);
    CHECK(ok, "search did not write a valid report.json");
    if (ok) {
        const auto& cands = J.get("candidates")->arr;
        CHECK(cands.size() > 10 && J.get("hull")->arr.size() >= 2, "report has %zu candidates, %zu hull points", cands.size(), J.get("hull")->arr.size());
        int missing = 0, badxyz = 0;
        for (const auto& c : cands) {
            const std::string id = std::to_string(int(c.get("id")->num));
            const fs::path pos = dir / "out" / "structures" / (id + ".POSCAR"), xyz = dir / "out" / "structures" / (id + ".xyz");
            if (!fs::exists(pos) || !fs::exists(xyz)) { ++missing; continue; }
            const auto X = read_lines(xyz);
            if (X.empty() || int(numbers(X[0])[0]) != int(c.get("natoms")->num) || X.size() != 2 + std::size_t(c.get("natoms")->num)) ++badxyz;
        }
        CHECK(missing == 0 && badxyz == 0, "%d candidates lack structure files, %d xyz files disagree with report natoms", missing, badxyz);
        std::size_t listed = 0; for (const auto& e : fs::directory_iterator(dir / "out" / "structures")) listed += e.path().extension() == ".POSCAR";
        CHECK(listed == cands.size(), "%zu POSCAR files for %zu candidates", listed, cands.size());
    }
    fs::remove_all(dir);
}

// `io` and `cli` groups: the a02/a01 checks (always run) followed by the coverage checks
static void test_io() { test_io_errors(); test_io_roundtrip(); }
static void test_cli() { test_cli_args(); test_cli_exe(); }

int main(int argc, char** argv) {
    struct Group { const char* name; void (*fn)(); };
    const Group groups[] = {{"forces", test_forces}, {"virial", test_virial}, {"invariance", test_invariance}, {"relax", test_relax},
                            {"hull", test_hull}, {"born", test_born}, {"validate_unit", test_validate_unit}, {"unwrapped", test_unwrapped}, {"md_invariance", test_md_invariance},
                            {"nonfinite", test_nonfinite},
                            {"structure_misc", test_structure_misc}, {"io", test_io}, {"cli", test_cli}};
    if (argc > 2) {
        if (!argv[2][0] || std::strchr(argv[2], '\n')) {
            std::fprintf(stderr, "atomforge path is empty or contains a newline\n");
            return 2;
        }
        g_cli = argv[2];
    }
    const char* want = argc > 1 ? argv[1] : nullptr;
    bool ran = false;
    for (const auto& g : groups) {
        if (want && std::strcmp(want, g.name)) continue;
        const auto t0 = std::chrono::steady_clock::now();
        g.fn();
        std::printf("  (%s: %.2f s)\n", g.name, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        ran = true;
    }
    if (!ran) { std::fprintf(stderr, "unknown test group '%s'\n", want); return 2; }
    std::printf("\n%d checks passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
