// atomforge external-potential tests: the native Lennard-Jones potential, the ExternalPotential bridge against it (through
// quantum/worker.py lj), FIRE relaxation through the bridge, and the bridge's failure paths.
//
//   test_external <group>    groups: lj external external_relax external_errors
//   test_external external_search  the binary search pipeline through the bridge vs the native LJ (reduced)
//   test_external external_cli <path-to-atomforge>   `atomforge relax --potential external:...` end to end
//   test_external external_pyscf   periodic DFT (PySCF) through the bridge on fcc Al; skipped without the pyscf module
//   test_external external_mace    a MACE model through the bridge; skipped without mace-torch or ATOMFORGE_MACE_MODEL
//
// Groups that need python3 exit with status 77 (CTest SKIP_RETURN_CODE) when it is not on PATH.
#include "atomforge/atomforge.hpp"
#include "atomforge/external.hpp"
#include "atomforge/lj.hpp"
#include "json_mini.hpp"
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <random>
#include <string>
#include <thread>
#include <vector>
#include <fcntl.h>
#include <poll.h>
#include <clocale>
#include <csignal>
#include <filesystem>
#include <unistd.h>
#include <sys/wait.h>
#include <filesystem>
#include <fstream>
#include <sstream>

#ifndef ATOMFORGE_SOURCE_DIR
#define ATOMFORGE_SOURCE_DIR "."
#endif

using namespace atomforge;
static int g_fail = 0, g_pass = 0;
static bool g_skip = false;
#define CHECK(cond, ...) do { if (cond) { ++g_pass; } else { ++g_fail; std::printf("  FAIL %s:%d  ", __FILE__, __LINE__); std::printf(__VA_ARGS__); std::printf("\n"); } } while (0)

static const std::string kWorker = std::string(ATOMFORGE_SOURCE_DIR) + "/quantum/worker.py";
static LJParams make_lj(bool per_species) {
    LJParams p; p.epsilon = 0.0104; p.sigma = 3.40; p.rc = 8.5; p.mass = 39.948;
    if (per_species) { p.epsilon_by_species = {0.0104, 0.0141}; p.sigma_by_species = {3.40, 3.65}; }   // Ar-like, Kr-like
    return p;
}
static const LJParams kLJ = make_lj(false);
static const LJParams kLJ2 = make_lj(true);   // species-dependent: catches species mix-ups in the bridge

static std::string lj_command(const std::string& extra = "", const LJParams& p = kLJ) {
    char b[320];
    if (p.epsilon_by_species.empty())
        std::snprintf(b, sizeof b, " lj --epsilon %.17g --sigma %.17g --rc %.17g --mass %.17g", p.epsilon, p.sigma, p.rc, p.mass);
    else
        std::snprintf(b, sizeof b, " lj --epsilon %.17g,%.17g --sigma %.17g,%.17g --rc %.17g --mass %.17g", p.epsilon_by_species[0],
                      p.epsilon_by_species[1], p.sigma_by_species[0], p.sigma_by_species[1], p.rc, p.mass);
    return "python3 '" + kWorker + "'" + b + (extra.empty() ? "" : " " + extra);
}
// Exact-PID liveness (never pgrep -f: that matches unrelated command lines). A zombie counts as dead.
static bool pid_alive(long pid) {
    if (pid <= 0) return false;
    std::FILE* f = std::fopen(("/proc/" + std::to_string(pid) + "/stat").c_str(), "r");
    if (!f) return ::kill(pid_t(pid), 0) == 0 && !std::filesystem::exists("/proc/self");   // no procfs: kill(0) fallback
    char buf[512] = {0};
    const std::size_t n = std::fread(buf, 1, sizeof buf - 1, f);
    std::fclose(f);
    const char* rp = std::strrchr(buf, ')');
    return n > 0 && rp && rp[1] == ' ' && rp[2] != 'Z' && rp[2] != 'X';
}
static bool wait_dead(long pid, double secs) {
    for (int k = 0; k < int(secs * 20); ++k) { if (!pid_alive(pid)) return true; ::usleep(50000); }
    return !pid_alive(pid);
}
static long read_pid(const std::string& path) {
    for (int k = 0; k < 100; ++k) {   // up to 5 s for the process to write it
        std::FILE* f = std::fopen(path.c_str(), "r");
        long pid = 0;
        if (f) { if (std::fscanf(f, "%ld", &pid) != 1) pid = 0; std::fclose(f); }
        if (pid > 0) return pid;
        ::usleep(50000);
    }
    return 0;
}
static bool have_python() {
    if (std::system("command -v python3 >/dev/null 2>&1") == 0) return true;
    std::puts("  SKIP: python3 not found on PATH");
    g_skip = true;
    return false;
}
// The optional backends: `worker.py --check BACKEND` exits 77 when the backend's Python packages are missing.
// Any other status is a broken installation, which fails the test rather than skipping it.
static bool have_backend(const char* backend) {
    const int st = std::system(("python3 '" + kWorker + "' --check " + backend + " >/dev/null 2>&1").c_str());
    const int code = WIFEXITED(st) ? WEXITSTATUS(st) : -1;
    if (code == 0) return true;
    if (code == 77) {
        std::printf("  SKIP: the %s backend's Python packages are not installed (worker.py --check %s)\n", backend, backend);
        g_skip = true;
    } else {
        CHECK(false, "worker.py --check %s exited with status %d, not 0 or 77", backend, code);
    }
    return false;
}
// log_path() names a worker log, or another file of the group, in a directory of the group's own, which mkdtemp makes anew for
// each run: $TMPDIR/atomforge-test-<group>-XXXXXX. The names used to be fixed, and two suites that ran at the same time with
// one temporary directory (the builds of two compilers, say) deleted and overwrote each other's files. main() removes the
// directory when every check of the group passed; otherwise the directory stays and main() prints its path.
static const char* g_group = "";
static std::string g_group_dir;
static const std::string& group_dir() {
    if (g_group_dir.empty()) {
        const char* t = std::getenv("TMPDIR");
        const std::string base = t && *t ? t : "/tmp";
        std::string dir = base + "/atomforge-test-" + g_group + "-XXXXXX";
        if (!::mkdtemp(dir.data())) {
            const int e = errno;
            throw std::runtime_error("cannot create a temporary directory in " + base + ": " + std::strerror(e));
        }
        g_group_dir = dir;
    }
    return g_group_dir;
}
static std::string log_path(const char* tag) { return group_dir() + "/" + tag + ".log"; }
static void close_group_dir(bool passed) {
    if (g_group_dir.empty()) return;
    std::error_code ec;
    if (passed) std::filesystem::remove_all(g_group_dir, ec);
    else std::printf("  the worker logs and other files of this group are kept in %s\n", g_group_dir.c_str());
    if (ec) { ++g_fail; std::printf("  FAIL cannot remove %s: %s\n", g_group_dir.c_str(), ec.message().c_str()); }
    g_group_dir.clear();
}

static Structure proto(const std::string& name) {
    for (const auto& p : prototypes()) if (p.name.rfind(name, 0) == 0) return p.build(0, 1);
    throw std::runtime_error("no prototype " + name);
}
static Structure rattle(Structure s, double amp, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> U(-amp, amp);
    for (auto& r : s.pos) r += Vec3{U(rng), U(rng), U(rng)};
    return s;
}
// A general triclinic cell: L1_1 (rhombohedral) sheared further, rattled.
static Structure triclinic(unsigned seed) {
    Structure s = proto("L1_1").supercell(2, 1, 1);
    s.deform(Mat3::diag(5.4, 5.4, 5.4));
    Mat3 F = Mat3::identity(); F(0, 1) = 0.11; F(1, 2) = -0.07; F(2, 0) = 0.05; F(0, 0) = 1.03;
    s.deform(F);
    return rattle(s, 0.12, seed);
}
static Structure fcc_rattled(unsigned seed) {
    Structure s = proto("A1").supercell(2, 2, 2);
    s.deform(Mat3::diag(5.30, 5.30, 5.30));
    return rattle(s, 0.15, seed);
}

// ---------------------------------------------------------------- native LJ derivatives
static void test_lj() {
    std::puts("[lj] native Lennard-Jones: forces and virial vs finite differences, minimum position");
    LennardJones pot({"Ar", "Kr"}, kLJ);
    for (const Structure& s : {fcc_rattled(1), triclinic(2)}) {
        const auto ev = evaluate(s, pot);
        const double h = 1e-5;
        double worst = 0, fmax = 0;
        Vec3 sum{};
        for (const auto& f : ev.forces) { sum += f; fmax = std::max(fmax, norm(f)); }
        for (std::size_t i = 0; i < s.size(); i += 3) for (int k = 0; k < 3; ++k) {
            Structure p = s, m = s; p.pos[i][k] += h; m.pos[i][k] -= h;
            const double fd = -(evaluate(p, pot).energy - evaluate(m, pot).energy) / (2 * h);
            worst = std::max(worst, std::abs(fd - ev.forces[i][k]));
        }
        double wworst = 0, wmax = 0;
        for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) {
            Mat3 ep = Mat3::identity(), em = Mat3::identity();
            ep(a, b) += h / 2; ep(b, a) += h / 2; em(a, b) -= h / 2; em(b, a) -= h / 2;
            if (a == b) { ep(a, a) = 1 + h; em(a, a) = 1 - h; }
            Structure p = s, m = s; p.deform(ep); m.deform(em);
            const double fd = (evaluate(p, pot).energy - evaluate(m, pot).energy) / (2 * h);
            wworst = std::max(wworst, std::abs(fd - ev.virial(a, b)));
            wmax = std::max(wmax, std::abs(ev.virial(a, b)));
        }
        std::printf("  N=%-3zu max|F|=%.3f eV/A |F-FD|=%.2e |sumF|=%.2e  max|W|=%.3f eV |W-FD|=%.2e\n", s.size(), fmax, worst, norm(sum), wmax, wworst);
        CHECK(fmax > 0.01, "structure not displaced enough (max|F| %.3e)", fmax);
        CHECK(worst < 1e-7, "LJ force vs FD error %.3e", worst);
        CHECK(norm(sum) < 1e-12, "LJ net force %.3e", norm(sum));
        CHECK(wworst < 1e-7 * std::max(1.0, wmax), "LJ virial vs finite strain error %.3e", wworst);
    }
    // Dimer in a big box: minimum at 2^(1/6) sigma, depth eps (less the cutoff shift).
    Structure d; d.cell = Mat3::diag(30, 30, 30);
    const double rmin = std::pow(2.0, 1.0 / 6) * kLJ.sigma;
    d.pos = {{0, 0, 0}, {rmin, 0, 0}}; d.species = {0, 0};
    const auto ev = evaluate(d, pot);
    const double sr6 = std::pow(kLJ.sigma / kLJ.rc, 6), shift = 4 * kLJ.epsilon * (sr6 * sr6 - sr6);
    CHECK(std::abs(ev.energy - (-kLJ.epsilon - shift)) < 1e-14, "dimer energy %.15g", ev.energy);
    CHECK(norm(ev.forces[0]) < 1e-14, "dimer force at r_min %.3e", norm(ev.forces[0]));

    // Every parameter is tested on its own, before any is mixed: two negative well depths have a positive mixed one, and
    // the model used to run with it. A well depth of 1e200 eV is finite, but the mixed one is not.
    auto refuses = [](const std::function<void(LJParams&)>& set) {
        LJParams p;
        set(p);
        try { LennardJones model({"Ar", "Kr"}, p); } catch (const std::runtime_error& e) {
            return std::string(e.what()) == "LennardJones: need finite eps > 0, sigma > 0, rc > sigma and mass > 0";
        }
        return false;
    };
    int refused = 0;
    for (double bad : {-1.0, 0.0, HUGE_VAL, -HUGE_VAL, std::nan("")})
        for (const std::function<void(LJParams&)>& set : std::vector<std::function<void(LJParams&)>>{
                 [bad](LJParams& q) { q.epsilon = bad; }, [bad](LJParams& q) { q.sigma = bad; }, [bad](LJParams& q) { q.rc = bad; }, [bad](LJParams& q) { q.mass = bad; },
                 [bad](LJParams& q) { q.epsilon_by_species = {bad, bad}; }, [bad](LJParams& q) { q.epsilon_by_species = {0.01, bad}; },
                 [bad](LJParams& q) { q.sigma_by_species = {bad, bad}; }, [bad](LJParams& q) { q.sigma_by_species = {bad, 3.4}; }})
            refused += refuses(set);
    CHECK(refused == 40, "%d of 40 Lennard-Jones parameter sets with a value that is negative, zero or not finite are refused", refused);
    CHECK(refuses([](LJParams& q) { q.rc = q.sigma; }) && refuses([](LJParams& q) { q.sigma_by_species = {3.4, 9.0}; }) && refuses([](LJParams& q) { q.epsilon = 1e200; }) &&
          refuses([](LJParams& q) { q.epsilon = 1e-200; }) && !refuses([](LJParams&) {}),
          "a cutoff that is not above sigma, or a mixed well depth that overflows or vanishes, must be refused, and the defaults must not");
}

// ---------------------------------------------------------------- bridge vs native
static void test_external() {
    std::puts("[external] ExternalPotential(worker.py lj) vs native LennardJones: energy, forces, virial");
    if (!have_python()) return;
    LennardJones nat({"Ar", "Kr"}, kLJ);
    ExternalOptions o; o.log_path = log_path("external"); o.hello_timeout_s = 30; o.eval_timeout_s = 60;
    ExternalPotential ext(lj_command(), {"Ar", "Kr"}, o);
    CHECK(ext.name().find("external:lj(") == 0, "name '%s'", ext.name().c_str());
    CHECK(std::abs(ext.cutoff() - kLJ.rc) < 1e-12, "cutoff %.6g", ext.cutoff());
    CHECK(std::abs(ext.mass(1) - kLJ.mass) < 1e-12, "mass %.6g", ext.mass(1));
    struct Case { const char* name; Structure s; };
    Structure shifted = fcc_rattled(5);
    shifted.pos[3] += shifted.cell.row(0) * 2.0 - shifted.cell.row(2) * 1.0;   // unwrapped atom
    const Case cases[] = {{"fcc 2x2x2 rattled (32 atoms)", fcc_rattled(3)},
                          {"triclinic L1_1 2x1x1 rattled (4 atoms)", triclinic(4)},
                          {"fcc rattled, one atom 2 cells outside", shifted},
                          {"fcc 2x2x2 rattled, 2 species", [] { Structure s = fcc_rattled(6); for (std::size_t i = 0; i < s.size(); i += 2) s.species[i] = 1; return s; }()}};
    for (const auto& c : cases) {
        NeighborList nl;
        const auto a = nat.evaluate(c.s, nl);
        const auto b = evaluate(c.s, ext);
        double df = 0, dw = 0, fscale = 0, wscale = 0;
        CHECK(b.forces.size() == c.s.size(), "%s: %zu forces", c.name, b.forces.size());
        for (std::size_t i = 0; i < c.s.size() && i < b.forces.size(); ++i) { df = std::max(df, norm(a.forces[i] - b.forces[i])); fscale = std::max(fscale, norm(a.forces[i])); }
        for (int k = 0; k < 9; ++k) { dw = std::max(dw, std::abs(a.virial.m[k] - b.virial.m[k])); wscale = std::max(wscale, std::abs(a.virial.m[k])); }
        const double de = std::abs(a.energy - b.energy);
        std::printf("  %-42s E=%.6f eV |dE|=%.1e  max|F|=%.3f |dF|=%.1e  max|W|=%.3f |dW|=%.1e\n", c.name, a.energy, de, fscale, df, wscale, dw);
        CHECK(fscale > 0.01 && wscale > 0.01, "%s: trivial test structure", c.name);
        CHECK(de < 1e-9, "%s: energy differs by %.3e eV", c.name, de);
        CHECK(df < 1e-9, "%s: forces differ by %.3e eV/A", c.name, df);
        CHECK(dw < 1e-9, "%s: virial differs by %.3e eV", c.name, dw);
    }
    CHECK(ext.evaluations() == 4 && ext.alive(), "worker should have served 4 requests and still be alive (%ld)", ext.evaluations());

    // Species-dependent parameters on both sides (Lorentz-Berthelot), so a species mix-up in the bridge would show; once
    // with "virial" replies and once with "stress" replies (W/V, the form the pyscf and mace backends send).
    LennardJones nat2({"Ar", "Kr"}, kLJ2);
    auto two = [](Structure x) { for (std::size_t i = 0; i < x.size(); i += 2) x.species[i] = 1; return x; };
    const Structure mixed[] = {two(fcc_rattled(6)), two(triclinic(9))};
    for (const char* mode : {"virial", "stress"}) {
        ExternalOptions o2 = o; o2.log_path = log_path(mode);
        ExternalPotential e2(lj_command(std::string("--reply ") + mode, kLJ2), {"Ar", "Kr"}, o2);
        for (const auto& st : mixed) {
            const auto a = evaluate(st, nat2), b = evaluate(st, e2);
            double df = 0, dw = 0;
            for (std::size_t i = 0; i < st.size(); ++i) df = std::max(df, norm(a.forces[i] - b.forces[i]));
            for (int k = 0; k < 9; ++k) dw = std::max(dw, std::abs(a.virial.m[k] - b.virial.m[k]));
            std::printf("  two species, per-pair LJ, %-6s replies, N=%-3zu E=%.6f |dE|=%.1e |dF|=%.1e |dW|=%.1e\n", mode, st.size(), a.energy,
                        std::abs(a.energy - b.energy), df, dw);
            CHECK(std::abs(a.energy - b.energy) < 1e-9 && df < 1e-9 && dw < 1e-9, "%s replies: dE %.3e dF %.3e dW %.3e", mode, a.energy - b.energy, df, dw);
        }
        // the species really matter: swapping them changes the energy
        Structure sw = mixed[0]; for (auto& sp : sw.species) sp = 1 - sp;
        CHECK(std::abs(evaluate(sw, nat2).energy - evaluate(mixed[0], nat2).energy) > 1e-3, "per-species LJ does not depend on species");
    }

    // A worker whose backend prints to stdout (Python print and raw writes to fd 1, at start-up and per request, as
    // mace_mp does) still speaks clean protocol: worker.py moves the channel off fd 1.
    {
        ExternalOptions on = o; on.log_path = log_path("noisy"); std::remove(on.log_path.c_str());
        ExternalPotential noisy(lj_command("--noisy"), {"Ar", "Kr"}, on);
        const Structure st = fcc_rattled(3);
        const double d = std::abs(evaluate(st, noisy).energy - evaluate(st, nat).energy);
        std::ifstream lf(on.log_path); std::stringstream ls; ls << lf.rdbuf();
        CHECK(d < 1e-9, "noisy worker: energy differs by %.3e", d);
        CHECK(ls.str().find("noisy: raw fd 1 write during evaluate") != std::string::npos, "noisy output did not reach the log");
    }
}

// ---------------------------------------------------------------- FIRE through the bridge
static void test_external_relax() {
    std::puts("[external_relax] FIRE (positions + full cell) through the bridge matches FIRE on the native potential");
    if (!have_python()) return;
    LennardJones nat({"Ar"}, kLJ);
    ExternalOptions o; o.log_path = log_path("external_relax"); o.eval_timeout_s = 60;
    ExternalPotential ext(lj_command(), {"Ar"}, o);
    Structure s = proto("A1");
    s.deform(Mat3::diag(5.6, 5.6, 5.6));
    Mat3 F = Mat3::identity(); F(0, 1) = 0.04; F(2, 2) = 0.97;
    s.deform(F);
    s = rattle(s, 0.08, 7);
    for (auto& sp : s.species) sp = 0;
    const RelaxOptions ro{CellMode::Full, 1e-4, 2000, 0.0, 0.15};
    const auto t0 = std::chrono::steady_clock::now();
    const auto rn = relax(s, nat, ro);
    const auto re = relax(s, ext, ro);
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const double a = std::cbrt(re.s.volume() * 4 / double(re.s.size()));
    std::printf("  native: %d steps E=%.8f eV/atom   external: %d steps E=%.8f eV/atom  V=%.4f A^3/atom (a_cubic=%.4f A)  %ld worker calls, %.2f s\n",
                rn.steps, rn.energy / s.size(), re.steps, re.energy / s.size(), re.s.volume() / s.size(), a, ext.evaluations(), secs);
    CHECK(re.converged, "relaxation through the bridge did not converge (%d steps)", re.steps);
    CHECK(rn.steps == re.steps, "native and bridged FIRE took different paths (%d vs %d steps)", rn.steps, re.steps);
    CHECK(std::abs(rn.energy - re.energy) < 1e-9, "relaxed energies differ by %.3e eV", rn.energy - re.energy);
    CHECK(std::abs(rn.s.volume() - re.s.volume()) < 1e-6, "relaxed volumes differ by %.3e A^3", rn.s.volume() - re.s.volume());
    // relaxed residuals, independently
    const auto ev = evaluate(re.s, ext);
    double fm = 0; for (const auto& f : ev.forces) fm = std::max(fm, norm(f));
    const double pGPa = (ev.virial(0, 0) + ev.virial(1, 1) + ev.virial(2, 2)) / 3 / re.s.volume() * units::eV_per_A3_to_GPa;
    std::printf("  residual max|F| = %.2e eV/A, mean stress = %.2e GPa\n", fm, pGPa);
    CHECK(fm < 1e-3, "residual force %.3e", fm);
    CHECK(std::abs(pGPa) < 1e-2, "residual stress %.3e GPa", pGPa);
    CHECK(re.energy / s.size() < -0.06, "relaxed LJ fcc energy per atom %.4f eV is not bound", re.energy / s.size());
}

// ---------------------------------------------------------------- failure paths
template <class Fn>
static void expect_error(const char* what, Fn&& fn, const char* needle, double max_s = 20) {
    const auto t0 = std::chrono::steady_clock::now();
    bool threw = false; std::string msg;
    try { fn(); } catch (const ExternalPotentialError& e) { threw = true; msg = e.what(); }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const std::string first = msg.substr(0, msg.find('\n'));
    std::printf("  %-34s %.2f s  -> %s\n", what, secs, threw ? first.c_str() : "(no exception)");
    CHECK(threw, "%s: no ExternalPotentialError", what);
    CHECK(msg.find(needle) != std::string::npos, "%s: message lacks '%s': %s", what, needle, msg.c_str());
    CHECK(secs < max_s, "%s: took %.1f s", what, secs);
}
static void test_external_json() {
    std::puts("[external_json] the protocol's JSON reader and number formatting (no python3 needed)");
    // JSON parser corner cases (no python3 needed)
    CHECK(std::isnan(json::parse("{\"e\": NaN}").get("e")->num), "NaN token");
    CHECK(json::parse("[1, -2.5e-3, \"a\\\"b\", true, null]").arr.size() == 5, "array parse");
    auto rejects = [](const std::string& t) { try { (void)json::parse(t); } catch (const ExternalPotentialError&) { return true; } return false; };
    CHECK(rejects("{\"e\": 1,}"), "trailing comma must be rejected");
    CHECK(rejects(std::string("[1\0 5]", 6)), "an embedded NUL must be rejected");
    CHECK(rejects("[1.5.2]") && rejects("[01x]"), "malformed numbers must be rejected");
    CHECK(json::num(0.1) == "0.1" && json::parse("[" + json::num(1.0 / 3) + "]").arr[0].num == 1.0 / 3, "round trip of doubles");

    // A \u escape is read as UTF-8, whatever its length, and a surrogate pair as one character. Python's json.dumps
    // writes every character outside ASCII as such an escape, so this is how a Python worker's name and messages arrive.
    auto str = [](const std::string& t) { return json::parse(t).str; };
    const std::string fffd = "\xef\xbf\xbd";   // U+FFFD
    CHECK(str("\"\\u0041\\u00fc\\u20AC\\ud83d\\ude00\"") == "A\xc3\xbc\xe2\x82\xac\xf0\x9f\x98\x80" && str("\"a\\u0000b\"") == std::string("a\0b", 3),
          "\\u escapes must be read as UTF-8");
    CHECK(str("\"\\u007f\\u0080\\u07ff\\u0800\\uffff\\ud800\\udc00\\udbff\\udfff\"") == "\x7f\xc2\x80\xdf\xbf\xe0\xa0\x80\xef\xbf\xbf\xf0\x90\x80\x80\xf4\x8f\xbf\xbf",
          "\\u escapes at both ends of each UTF-8 length");
    // half a pair is no character: U+FFFD, and what follows it is read on its own
    CHECK(str("\"\\ud83d\"") == fffd && str("\"\\ude00\"") == fffd && str("\"\\ud83dx\"") == fffd + "x" && str("\"\\ud83d\\u0041\"") == fffd + "A" &&
          str("\"\\ud83d\\n\"") == fffd + "\n" && str("\"\\ude00\\ud83d\"") == fffd + fffd && str("\"\\ud83d\\ud83d\\ude00\"") == fffd + "\xf0\x9f\x98\x80",
          "half a surrogate pair must be read as U+FFFD");
    // just outside either half: the character before the high half, two low halves, two high halves, the one after the low half
    CHECK(str("\"\\ud7ff\\udc00\"") == "\xed\x9f\xbf" + fffd && str("\"\\udc00\\udc00\"") == fffd + fffd && str("\"\\ud800\\udbff\"") == fffd + fffd &&
          str("\"\\udbff\\ue000\"") == fffd + "\xee\x80\x80", "only a high half followed by a low half is a pair");
    auto why = [](const std::string& t) -> std::string { try { (void)json::parse(t); } catch (const ExternalPotentialError& e) { return e.what(); } return "(accepted)"; };
    auto bad_u = [&](const std::string& t) { return why(t).find("malformed JSON from worker (bad \\u escape at byte ") != std::string::npos; };
    CHECK(bad_u("\"\\u12\"") && bad_u("\"\\uzzzz\"") && bad_u("\"\\u00g1\"") && bad_u("\"\\u\"") && bad_u("\"\\u00") && bad_u("\"\\ud83d\\uzz00\"") &&
          bad_u("\"\\ud83d\\u\"") && bad_u("\"\\ud83d\\u12\"") && rejects("\"\\U0041\""), "a malformed \\u escape must be rejected");
    // what a number parser would let through: a sign, a blank or a 0x in place of a digit
    CHECK(bad_u("\"\\u+041\"") && bad_u("\"\\u-001\"") && bad_u("\"\\u 12b\"") && bad_u("\"\\u0x41\""), "a \\u escape takes four hex digits and nothing else");
    CHECK(bad_u(std::string("\"\\u00\0" "1\"", 8)) && bad_u("[\"\\u12\",\"]"), "a NUL or the closing quote among the four digits must be rejected");
    // the characters next to 0-9, A-F and a-f in ASCII
    CHECK(bad_u("\"\\u00/1\"") && bad_u("\"\\u00:1\"") && bad_u("\"\\u00@1\"") && bad_u("\"\\u00G1\"") && bad_u("\"\\u00`1\"") && bad_u("\"\\u00g1\""),
          "a character next to the hex digits must be rejected");
    // The rest of the string reader, which the escapes above share: the two-character escapes, what is no escape at all,
    // and bytes outside escapes, which are kept as they are (raw UTF-8, a byte that is not UTF-8, a raw tab, 0x01 and DEL).
    CHECK(str("\"\\/\\b\\f\\n\\r\\t\\\"\\\\\"") == "/\b\f\n\r\t\"\\", "the two-character escapes");
    CHECK(rejects("\"\\q\"") && rejects("\"\\a\"") && rejects("\"\\x41\"") && rejects("\"\\'\"") && rejects("\"\\ \"") && rejects("\"abc") && rejects("\"abc\\") &&
          rejects("\"abc\\\"") && why("\"abc").find("unterminated string") != std::string::npos && why("[\"abc\\\"").find("unterminated string") != std::string::npos,
          "an unknown escape, or a string without its end, must be rejected");
    CHECK(str("\"M\xc3\xbcller \xf0\x9f\x98\x80 M\xfcller \xff\t\x01\x7f\"") == "M\xc3\xbcller \xf0\x9f\x98\x80 M\xfcller \xff\t\x01\x7f", "bytes outside escapes must be kept as they are");
    CHECK(json::parse("{\"\\u00e9\":1,\"?\":2}").obj.size() == 2 && json::parse("{\"\\u0061\":7}").get("a"), "an escaped key must be the key it spells");
    {   // every escape of four digits against the tests' own reader, and pairs from the edges of both halves by decoding the result
        int wrong = 0;
        char t[32];
        for (unsigned cp = 0; cp < 0x10000; ++cp) {
            std::snprintf(t, sizeof t, "\"\\u%04x\"", cp);
            const std::string got = str(t);
            const bool surrogate = cp >= 0xD800 && cp <= 0xDFFF;
            wrong += !(mini_json::is_utf8(got) && got == (surrogate ? fffd : mini_json::parse(t).s));
            std::snprintf(t, sizeof t, "\"\\u%04X\"", cp);   // the same digits in capitals
            wrong += str(t) != got;
        }
        CHECK(wrong == 0, "%d of the 65536 four-digit escapes are read wrongly, in small or in capital digits", wrong);
        int pairs = 0;
        wrong = 0;
        for (unsigned hi = 0xD800; hi <= 0xDBFF; ++hi)
            for (unsigned lo = 0xDC00; lo <= 0xDFFF; ++lo) {
                if (hi > 0xD801 && hi < 0xDBFE && lo > 0xDC01 && lo < 0xDFFE) continue;   // the edges of either half
                std::snprintf(t, sizeof t, "\"\\u%04x\\u%04x\"", hi, lo);
                const std::string got = str(t);
                auto b = [&](int k) { return unsigned(static_cast<unsigned char>(got[std::size_t(k)])); };
                ++pairs;
                wrong += !(got.size() == 4 && mini_json::is_utf8(got) &&
                           (((b(0) & 7u) << 18) | ((b(1) & 0x3Fu) << 12) | ((b(2) & 0x3Fu) << 6) | (b(3) & 0x3Fu)) == 0x10000 + ((hi - 0xD800) << 10) + (lo - 0xDC00));
            }
        CHECK(pairs == 4 * 1024 + 4 * 1024 - 16 && wrong == 0, "%d of %d surrogate pairs are read wrongly", wrong, pairs);
    }

    // A worker names itself in its handshake, and that name goes into report.json as "potential". A name with a quote, a
    // backslash, a tab and a control character must come out escaped: the report used to be invalid JSON. The worker is
    // sh: it reads the hello, prints one line (\042 is a quote and \134 a backslash to printf) and waits for end of input:
    // The name ends in two characters that are not ASCII, written as a Python worker writes them:
    //   {"protocol":1,"name":"my \"tuned\" worker\\v2\t\u0001 M\u00fcller \ud83d\ude00","masses":[39.948]}
    // It then answers the first request with an error text written the same way:
    //   {"id":1,"error":"\u00e9nergie non converg\u00e9e \ud83d\ude00"}
    ExternalOptions o; o.log_path = log_path("named"); o.hello_timeout_s = 20; o.eval_timeout_s = 20;
    ExternalPotential named(R"(sh -c 'read hello; printf "{\042protocol\042:1,\042name\042:\042my \134\042tuned\134\042 worker\134\134v2\134t\134u0001 M\134u00fcller \134ud83d\134ude00\042,\042masses\042:[39.948]}\n"; read request; printf "{\042id\042:1,\042error\042:\042\134u00e9nergie non converg\134u00e9e \134ud83d\134ude00\042}\n"; read rest')",
                            {"Ar"}, o);
    const std::string want = "external:my \"tuned\" worker\\v2\t\x01 M\xc3\xbcller \xf0\x9f\x98\x80";
    CHECK(named.name() == want, "the worker's name was read as '%s'", named.name().c_str());
    SearchResult R; R.A = "Ar"; R.B = "Ar"; R.potential = named.name();
    const char* t = std::getenv("TMPDIR");
    std::string report = std::string(t && *t ? t : "/tmp") + "/atomforge-test-named-report-XXXXXX";   // a name of its own: two runs at once do not collide
    const int fd = ::mkstemp(report.data());
    CHECK(fd >= 0, "cannot create a temporary file %s", report.c_str());
    if (fd < 0) return;
    ::close(fd);
    write_report_json(report, R);
    std::ifstream in(report); std::stringstream text; text << in.rdbuf();
    std::remove(report.c_str());
    // The exact line, so that a raw tab or control character fails here: the reader below is the protocol's own, which
    // is lenient about control characters inside strings.
    CHECK(text.str().find("  \"potential\": \"external:my \\\"tuned\\\" worker\\\\v2\\t\\u0001 M\xc3\xbcller \xf0\x9f\x98\x80\",\n") != std::string::npos,
          "report.json does not spell that worker's name with its escapes:\n%s", text.str().c_str());
    bool valid = true; json::Value J;
    try { J = json::parse(text.str()); } catch (const ExternalPotentialError& e) { valid = false; std::printf("  %s\n", e.what()); }
    CHECK(valid && J.get("potential") && J.get("potential")->str == want, "report.json with that worker's name is not valid JSON, or the name changed:\n%s", text.str().c_str());

    // The worker gives argon's mass. A mass from the options replaces it, and has to be finite and > 0 as well, whichever
    // element it is for.
    CHECK(named.mass(0) == 39.948, "the worker's mass was read as %g", named.mass(0));
    int no_mass = 0;
    for (double m : {HUGE_VAL, -HUGE_VAL, std::nan(""), 0.0, -39.948}) {
        ExternalOptions x = o; x.log_path = log_path("mass"); x.masses = {40, m};
        const ExternalPotential p(R"(sh -c 'read hello; printf "{\042protocol\042:1,\042masses\042:[39.948,83.798]}\n"; read rest')", {"Ar", "Kr"}, x);
        try { if (p.mass(0) == 40) (void)p.mass(1); } catch (const ExternalPotentialError& e) { no_mass += std::string(e.what()).find("no mass for species 1") != std::string::npos; }
    }
    CHECK(no_mass == 5, "%d of 5 masses that are negative, zero or not finite are refused", no_mass);

    // The worker's error text reaches the exception with its characters, and a worker-side error leaves the worker in use.
    bool threw = false; std::string msg;
    try { evaluate(fcc_rattled(8), named); } catch (const ExternalPotentialError& e) { threw = true; msg = e.what(); }
    CHECK(threw && msg.find("worker reported an error: \xc3\xa9nergie non converg\xc3\xa9" "e \xf0\x9f\x98\x80") != std::string::npos,
          "the worker's error text was read as '%s'", msg.c_str());
    CHECK(named.alive(), "a worker-side error must not stop the worker");
}

// Locale independence: with a decimal-comma locale active, numbers are still written and read with a point. The locale is
// generated with localedef into a temporary LOCPATH, so the check does not depend on what the machine has installed.
static void test_external_locale() {
    std::puts("[external_locale] JSON numbers under a de_DE (decimal comma) locale");
    const std::string cmd = lj_command();   // snprintf in lj_command is locale dependent: build it in the C locale
    const std::string dir = log_path("locale") + ".d";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    const bool made = std::system(("localedef -i de_DE -f UTF-8 '" + dir + "/de_DE.UTF-8' >/dev/null 2>&1").c_str()) == 0;
    if (made) ::setenv("LOCPATH", dir.c_str(), 1);
    if (!made || !std::setlocale(LC_ALL, "de_DE.UTF-8")) {
        std::puts("  SKIP: cannot create or load a de_DE.UTF-8 locale (localedef and the de_DE locale sources are needed)");
        g_skip = true;
        std::filesystem::remove_all(dir);
        return;
    }
    char probe[32]; std::snprintf(probe, sizeof probe, "%.1f", 8.5);
    std::printf("  printf(\"%%.1f\", 8.5) in this locale gives \"%s\"\n", probe);
    CHECK(std::string(probe) == "8,5", "the generated locale does not use a decimal comma (got %s)", probe);
    CHECK(json::num(8.5) == "8.5" && json::num(-1e-300) == "-1e-300", "json::num depends on the locale: %s", json::num(8.5).c_str());
    CHECK(json::parse("[8.5, 2.25e3]").arr[0].num == 8.5 && json::parse("[8.5, 2.25e3]").arr[1].num == 2250, "json::parse depends on the locale");
    if (std::system("command -v python3 >/dev/null 2>&1") == 0) {   // the handshake sends cutoff 8.5 and LJ numbers
        ExternalOptions o; o.log_path = log_path("locale");
        ExternalPotential p(cmd, {"Ar"}, o);
        CHECK(std::abs(p.cutoff() - 8.5) < 1e-12, "cutoff read as %.6g under de_DE", p.cutoff());
        const auto a = evaluate(fcc_rattled(1), p);
        LennardJones nat({"Ar"}, kLJ);
        CHECK(std::abs(a.energy - evaluate(fcc_rattled(1), nat).energy) < 1e-9, "bridge result differs under de_DE");
    }
    std::setlocale(LC_ALL, "C");
    ::unsetenv("LOCPATH");
    std::filesystem::remove_all(dir);
}

static void test_external_errors() {
    std::puts("[external_errors] missing worker, crash, timeout, NaN, wrong shape, bad JSON, wrong id: clear exceptions, no hang");
    if (!have_python()) return;
    const Structure s = fcc_rattled(8);
    ExternalOptions o; o.hello_timeout_s = 20; o.eval_timeout_s = 20;
    auto with = [&](const char* tag) { ExternalOptions x = o; x.log_path = log_path(tag); std::remove(x.log_path.c_str()); return x; };

    expect_error("worker missing", [&] { ExternalPotential p("/nonexistent/atomforge-worker --x", {"Ar"}, with("missing")); }, "exit status 127");
    expect_error("worker missing (stderr in message)", [&] { ExternalPotential p("/nonexistent/atomforge-worker", {"Ar"}, with("missing2")); }, "worker stderr");
    expect_error("worker exits before handshake", [&] { ExternalPotential p("sh -c 'echo boom >&2; exit 4'", {"Ar"}, with("early")); }, "exit status 4");
    // The worker exits but a process it started keeps the socket open: noticed by the exit, not by end of file.
    expect_error("exit with a child holding the socket", [&] { ExternalPotential p("sh -c 'sleep 47.123 & exit 4'", {"Ar"}, with("holder")); }, "exit status 4", 5);
    expect_error("unusable log path", [&] { ExternalOptions x = o; x.log_path = "/nonexistent-atomforge-dir/w.log"; ExternalPotential p(lj_command(), {"Ar"}, x); }, "cannot open worker log");
    expect_error("silent worker (handshake timeout)", [&] { ExternalOptions x = with("silent"); x.hello_timeout_s = 1;
                                                             ExternalPotential p("sleep 30", {"Ar"}, x); }, "timed out", 5);
    expect_error("wrong protocol version", [&] { ExternalPotential p("sh -c 'read l; echo \"{\\\"protocol\\\": 99}\"; sleep 5'", {"Ar"}, with("proto")); }, "protocol 99");

    {
        ExternalPotential p(lj_command("--fault crash --fault-after 1"), {"Ar"}, with("crash"));
        evaluate(s, p);   // first request is fine
        expect_error("worker crashes mid-run", [&] { evaluate(s, p); }, "exit status 3");
        CHECK(!p.alive(), "crashed worker still marked alive");
        expect_error("call after a crash", [&] { evaluate(s, p); }, "not running");
    }
    {
        ExternalPotential p(lj_command("--fault spawn-exit"), {"Ar"}, with("spawnexit"));
        expect_error("exit mid-request, child keeps socket", [&] { evaluate(s, p); }, "exit status 5", 5);
    }
    {
        ExternalOptions x = with("hang"); x.eval_timeout_s = 1.5;
        ExternalPotential p(lj_command("--fault hang"), {"Ar"}, x);
        expect_error("worker hangs (eval timeout 1.5 s)", [&] { evaluate(s, p); }, "timed out", 6);
    }
    {
        ExternalOptions x = with("inf"); x.eval_timeout_s = HUGE_VAL; x.hello_timeout_s = 1e300;   // no deadline, no overflow
        ExternalPotential p(lj_command(), {"Ar"}, x);
        CHECK(evaluate(s, p).forces.size() == s.size(), "infinite timeouts");
        Structure bad = s; bad.pos[2].y = std::nan("");
        expect_error("NaN position (not sent)", [&] { evaluate(bad, p); }, "not finite");
        CHECK(p.alive(), "a rejected input must not kill the worker");
        Structure badc = s; badc.cell(1, 1) = HUGE_VAL;
        expect_error("infinite cell (not sent)", [&] { evaluate(badc, p); }, "not finite");
        CHECK(evaluate(s, p).forces.size() == s.size(), "worker still serves after rejected inputs");
    }
    {
        ExternalPotential p(lj_command("--fault errnull"), {"Ar"}, with("errnull"));
        bool ok = true;
        try { evaluate(s, p); } catch (const std::exception& e) { ok = false; std::printf("  %s\n", e.what()); }
        CHECK(ok, "a reply with \"error\": null must count as success");
    }
    {
        ExternalPotential p(lj_command("--fault nan"), {"Ar"}, with("nan"));
        expect_error("NaN energy", [&] { evaluate(s, p); }, "not finite");
    }
    {
        // In the forces, the virial and the stress the message names the entry. The worker is sh and answers one request.
        Structure one;
        one.cell = Mat3::diag(4, 4, 4); one.pos = {{0, 0, 0}}; one.species = {0};
        const struct { const char* what; const char* reply; const char* message; } entries[] = {
            {"-inf in the forces", R"(\"forces\":[[0,-Infinity,0]],\"virial\":[[0,0,0],[0,0,0],[0,0,0]])", "forces[0] has a non-finite entry"},
            {"NaN in the virial", R"(\"forces\":[[0,0,0]],\"virial\":[[0,0,0],[0,0,NaN],[0,0,0]])", "virial[1] has a non-finite entry"},
            {"inf in the stress", R"(\"forces\":[[0,0,0]],\"stress\":[[0,0,0],[0,0,0],[Infinity,0,0]])", "stress[2] has a non-finite entry"}};
        for (const auto& e : entries) {
            ExternalPotential p(std::string(R"(sh -c 'read hello; echo "{\"protocol\":1}"; read request; echo "{\"id\":1,\"energy\":-1,)") + e.reply + R"(}"; read rest')", {"Ar"}, with("entry"));
            expect_error(e.what, [&] { evaluate(one, p); }, e.message);
        }
    }
    {
        ExternalPotential p(lj_command("--fault shape"), {"Ar"}, with("shape"));
        expect_error("too few force vectors", [&] { evaluate(s, p); }, "must have 32 entries, got 31");
    }
    {
        ExternalPotential p(lj_command("--fault garbage"), {"Ar"}, with("garbage"));
        expect_error("non-JSON reply", [&] { evaluate(s, p); }, "malformed JSON");
    }
    {
        ExternalPotential p(lj_command("--fault badid"), {"Ar"}, with("badid"));
        expect_error("reply with the wrong id", [&] { evaluate(s, p); }, "does not match");
    }
    {
        // A worker-side error is reported, and the worker keeps serving.
        ExternalPotential p(lj_command("--fault error"), {"Ar"}, with("werr"));
        expect_error("worker-side error", [&] { evaluate(s, p); }, "injected worker-side error");
        bool ok = true;
        try { evaluate(s, p); } catch (const std::exception& e) { ok = false; std::printf("  %s\n", e.what()); }
        CHECK(ok && p.alive(), "worker should keep serving after a reported error");
    }
    {
        // stderr goes to the log file
        ExternalOptions x = with("log");
        { ExternalPotential p(lj_command(), {"Ar"}, x); evaluate(s, p); }
        std::FILE* f = std::fopen(x.log_path.c_str(), "r");
        std::string txt; char buf[256];
        while (f && std::fgets(buf, sizeof buf, f)) txt += buf;
        if (f) std::fclose(f);
        CHECK(txt.find("[worker] started lj(") != std::string::npos, "worker stderr not in log %s: '%s'", x.log_path.c_str(), txt.c_str());
    }
    // A failed worker's children die with it (the worker runs in its own process group). Checked by exact PID.
    {
        const std::string pf = log_path("childpid") + ".pid";
        std::remove(pf.c_str());
        expect_error("worker with a background child", [&] {
            ExternalPotential p("sh -c 'sleep 7.3125 & echo $! > " + pf + "; read l; echo garbage; sleep 9'", {"Ar"}, with("child")); }, "malformed JSON");
        const long child = read_pid(pf);
        CHECK(child > 0 && wait_dead(child, 3), "the worker's background child (pid %ld) survived the worker", child);
        std::remove(pf.c_str());
    }
    // A worker killed without a word: the message quotes this instance's stderr only, not an earlier run's.
    {
        ExternalOptions x = with("sections");
        { std::FILE* f = std::fopen(x.log_path.c_str(), "w"); if (f) { std::fputs("OLD-RUN-MARKER\n", f); std::fclose(f); } }
        std::string msg;
        try { ExternalPotential p("sh -c 'echo NEW-RUN-MARKER >&2; exit 3'", {"Ar"}, x); } catch (const ExternalPotentialError& e) { msg = e.what(); }
        CHECK(msg.find("NEW-RUN-MARKER") != std::string::npos && msg.find("OLD-RUN-MARKER") == std::string::npos, "log tail mixes runs: %s", msg.c_str());
        ExternalOptions d1 = o, d2 = o;
        ExternalPotential p1(lj_command(), {"Ar"}, d1), p2(lj_command(), {"Ar"}, d2);
        CHECK(p1.log_path() != p2.log_path(), "two potentials share the default log %s", p1.log_path().c_str());
    }
    // One worker serves one request at a time: a second thread's evaluate() while the first waits is refused.
    {
        ExternalPotential p(lj_command("--delay 1.0"), {"Ar"}, with("concurrent"));
        std::string first_err;
        std::thread t([&] { try { evaluate(s, p); } catch (const std::exception& e) { first_err = e.what(); } });
        ::usleep(300000);
        expect_error("concurrent evaluate()", [&] { evaluate(s, p); }, "called concurrently", 2);
        t.join();
        CHECK(first_err.empty() && p.alive(), "the first (legitimate) request failed: %s", first_err.c_str());
        CHECK(evaluate(s, p).forces.size() == s.size(), "worker usable after a refused concurrent call");
    }
    // N1: the supervisor is an exec'd shell: host descriptors without FD_CLOEXEC do not leak into it or the worker, and
    // host signal handlers do not run in it.
    {
        int pfd[2] = {-1, -1};
        CHECK(::pipe(pfd) == 0, "pipe");   // no FD_CLOEXEC, on purpose
        for (int& f : pfd) { const int hi = ::fcntl(f, F_DUPFD, 50); ::close(f); f = hi; }   // above the fds the child sets up
        ExternalPotential p(lj_command(), {"Ar"}, with("fdleak"));
        ::close(pfd[1]);
        pollfd q{pfd[0], POLLIN, 0};
        const int r = ::poll(&q, 1, 2000);
        char ch = 0;
        const ssize_t n = r > 0 ? ::read(pfd[0], &ch, 1) : -1;
        CHECK(r == 1 && n == 0, "a host pipe's write end is held by the supervisor or worker (poll %d, read %zd)", r, n);
        ::close(pfd[0]);
        CHECK(evaluate(s, p).forces.size() == s.size(), "worker after the fd check");
    }
    {
        // The host catches SIGTERM in one case and ignores it in the other (an ignored signal, unlike a handler, would
        // survive exec), and blocks SIGUSR1; the supervisor must still die of the default action.
        static volatile std::sig_atomic_t hits = 0;
        for (int mode = 0; mode < 2; ++mode) {
            struct sigaction sa{}, old{};
            if (mode == 0) sa.sa_handler = [](int) { hits = hits + 1; };
            else sa.sa_handler = SIG_IGN;
            sigemptyset(&sa.sa_mask);
            ::sigaction(SIGTERM, &sa, &old);
            sigset_t blk, oldmask; sigemptyset(&blk); sigaddset(&blk, SIGUSR1);
            ::sigprocmask(SIG_BLOCK, &blk, &oldmask);
            ExternalPotential p(lj_command(), {"Ar"}, with("sigterm"));
            ::sigprocmask(SIG_SETMASK, &oldmask, nullptr);
            ::sigaction(SIGTERM, &old, nullptr);
            const pid_t sup = p.supervisor_pid();
            ::kill(sup, SIGTERM);
            const bool died = wait_dead(sup, 3);
            CHECK(died && hits == 0, "%s SIGTERM in the host: the supervisor did not die of it (died %d, host handler hits %d)",
                  mode == 0 ? "caught" : "ignored", int(died), int(hits));
            ExternalPotential q(lj_command(), {"Ar"}, with("sigusr1"));
            ::kill(q.supervisor_pid(), SIGUSR1);
            CHECK(wait_dead(q.supervisor_pid(), 3), "a signal blocked in the host stayed blocked in the supervisor");
        }
    }
    // N4: a host that ignores SIGCHLD (children are reaped automatically): exits are still noticed, the destructor is quick.
    {
        struct sigaction ign{}, old{};
        ign.sa_handler = SIG_IGN;
        sigemptyset(&ign.sa_mask);
        ::sigaction(SIGCHLD, &ign, &old);
        expect_error("SIGCHLD ignored: exit, child holds socket", [&] { ExternalPotential p("sh -c 'sleep 47.5 & exit 4'", {"Ar"}, with("sigchld")); }, "worker exited", 5);
        const auto t0 = std::chrono::steady_clock::now();
        { ExternalPotential p(lj_command(), {"Ar"}, with("sigchld2")); evaluate(s, p); }
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        CHECK(secs < 1.5, "with SIGCHLD ignored, start + evaluate + shutdown took %.2f s", secs);
        ::sigaction(SIGCHLD, &old, nullptr);
    }
    // N5: a worker killed by a signal is reported as such (the supervisor re-raises it, with a core-size limit of 0).
    expect_error("worker killed by SIGSEGV", [&] { ExternalPotential p("sh -c 'kill -SEGV $$'", {"Ar"}, with("segv")); }, "killed by signal 11", 3);
    // The socket closed well before the exit, as when a host's core-dump helper holds the dying supervisor: the message
    // must still carry the exit status, whether the bridge notices on writing the request or on reading the reply. The
    // worker is a script file, so that the command is plain and exec'd and nothing but the worker holds the socket.
    {
        const std::string sh = log_path("late_exit") + ".sh";
        { std::ofstream f(sh); f << "exec 0<&- 1>&-\nsleep 0.5\nexit 7\n"; }
        expect_error("output closed 0.5 s before exit", [&] { ExternalPotential p("sh " + sh, {"Ar"}, with("late_exit")); },
                     "exit status 7", 3);
        // The same after a good handshake: the next request finds the socket closed (a broken pipe on writing).
        { std::ofstream f(sh); f << "read line\nprintf '%s\\n' '{\"protocol\":1,\"name\":\"late\",\"masses\":[39.948]}'\n"
                                     "exec 0<&- 1>&-\nsleep 0.5\nexit 7\n"; }
        ExternalPotential p("sh " + sh, {"Ar"}, with("late_exit2"));
        ::usleep(200000);
        expect_error("socket closed 0.3 s before exit", [&] { evaluate(s, p); }, "exit status 7", 3);
        std::remove(sh.c_str());
    }
    // N3: a leading variable assignment, the usual way to set DFT thread counts
    {
        ExternalPotential p("OMP_NUM_THREADS=1 " + lj_command(), {"Ar"}, with("envassign"));
        CHECK(evaluate(s, p).forces.size() == s.size(), "OMP_NUM_THREADS=1 worker");
    }
    // Commands with shell operators run without the "exec" prefix (a leading builtin works).
    {
        ExternalPotential p("cd '" + std::string(ATOMFORGE_SOURCE_DIR) + "/quantum' && python3 worker.py lj", {"Ar"}, with("cd"));
        CHECK(evaluate(s, p).forces.size() == s.size(), "cd ... && worker");
    }

}

// ---------------------------------------------------------------- the search pipeline through the bridge
static void test_external_search() {
    std::puts("[external_search] binary_search through ExternalPotential(lj) reproduces the native LJ search; report names the backend");
    if (!have_python()) return;
    // Reduced: two prototypes, no 48-site solid-solution / MC cells (about 50 ms per call in pure Python), short MD,
    // Gamma-only phonons. The native run below covers the full reduced pipeline including MC.
    SearchOptions o;
    o.prototypes = {"L1_2", "B2"};
    o.ss_parents = {}; o.mc_parents = {};
    o.md_steps = 50; o.volume_per_atom = {38, 38}; o.verbose = false;
    o.phonons = true; o.phonon_opt.n[0] = o.phonon_opt.n[1] = o.phonon_opt.n[2] = 1;
    LennardJones nat({"Ar", "Kr"}, kLJ);
    const auto Rn = binary_search("Ar", "Kr", nat, o);
    ExternalOptions xo; xo.log_path = log_path("external_search"); xo.eval_timeout_s = 120;
    ExternalPotential ext(lj_command(), {"Ar", "Kr"}, xo);
    const auto t0 = std::chrono::steady_clock::now();
    const auto Re = binary_search("Ar", "Kr", ext, o);
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    CHECK(Rn.candidates.size() == Re.candidates.size() && !Re.candidates.empty(), "candidate counts %zu vs %zu", Rn.candidates.size(), Re.candidates.size());
    double dE = 0, dV = 0; int nscreen = 0, same_verdict = 0, nph = 0;
    for (std::size_t k = 0; k < std::min(Rn.candidates.size(), Re.candidates.size()); ++k) {
        const auto &a = Rn.candidates[k], &b = Re.candidates[k];
        dE = std::max(dE, std::abs(a.e_per_atom - b.e_per_atom));
        dV = std::max(dV, std::abs(a.vol_per_atom - b.vol_per_atom));
        if (b.screened) { ++nscreen; same_verdict += (a.verdict == b.verdict); nph += b.phonons.computed; }
    }
    std::printf("  %zu candidates, %d screened, %ld worker calls, %.1f s: max |dE| %.1e eV/atom, max |dV| %.1e A^3/atom, potential '%s'\n",
                Re.candidates.size(), nscreen, ext.evaluations(), secs, dE, dV, Re.potential.c_str());
    CHECK(dE < 1e-9 && dV < 1e-9, "bridge and native searches differ (dE %.3e, dV %.3e)", dE, dV);
    CHECK(nscreen > 0 && same_verdict == nscreen && nph == nscreen, "screen: %d screened, %d same verdicts, %d with phonons", nscreen, same_verdict, nph);
    CHECK(Re.potential.rfind("external:lj(", 0) == 0, "SearchResult::potential '%s'", Re.potential.c_str());
    const std::string path = log_path("external_search_report") + ".json";
    write_report_json(path, Re);
    std::ifstream f(path); std::stringstream ss; ss << f.rdbuf();
    const std::string js = ss.str();
    CHECK(js.find("\"potential\": \"external:lj(") != std::string::npos, "report.json does not name the external backend");
    // Gamma-only phonons (1x1x1, to keep the Python worker cheap) are reported as not assessed, never as stable
    CHECK(js.find("\"phonons\": {\"supercell\": [1, 1, 1]") != std::string::npos && js.find("\"assessed\": false") != std::string::npos &&
          js.find("\"dynamically_stable\": true") == std::string::npos, "report.json screen.phonons block (1x1x1 must be not assessed)");
    bool claims = false;
    for (const auto& c : Re.candidates) claims = claims || (c.screened && c.verdict.find("dynamically stable") != std::string::npos);
    CHECK(!claims, "a verdict claims dynamical stability from a Gamma-only check");
    bool parsed = true;
    try { (void)json::parse(js); } catch (const std::exception& e) { parsed = false; std::printf("  %s\n", e.what()); }
    CHECK(parsed, "report.json with phonons is not valid JSON");
    std::remove(path.c_str());

    // the full reduced pipeline (solid solutions, MC ordering) on the native LJ, with a non-Zhou element pair
    SearchOptions full; full.verbose = false; full.ss_seeds = 1; full.mc_sweeps = 2; full.md_steps = 50;
    full.mc_parents = {"fcc"}; full.mc_fractions = {0.5}; full.volume_per_atom = {38, 38};
    const auto Rf = binary_search("Ar", "Kr", nat, full);
    int nmc = 0; for (const auto& c : Rf.candidates) nmc += c.source == "mc-ordering";
    CHECK(nmc == 1 && Rf.candidates.size() > Re.candidates.size(), "full native LJ search: %zu candidates, %d MC", Rf.candidates.size(), nmc);
    bool threw = false;
    try { SearchOptions bad = o; bad.volume_per_atom.clear(); (void)binary_search("Ar", "Kr", nat, bad); } catch (const std::runtime_error& e) { threw = std::string(e.what()).find("volume_per_atom") != std::string::npos; }
    CHECK(threw, "an element outside the Zhou04 table without volume_per_atom must be rejected");
}

// ---------------------------------------------------------------- the CLI path
static std::string g_cli;
static int run(const std::vector<std::string>& args, std::string& out) {
    out.clear();
    if (args.empty() || args[0].empty()) return 127;
    std::vector<char*> av;
    av.reserve(args.size() + 1);
    for (const std::string& a : args) av.push_back(const_cast<char*>(a.c_str()));
    av.push_back(nullptr);
    int fds[2];
    if (::pipe(fds) != 0) return 127;
    const pid_t pid = ::fork();
    if (pid < 0) { ::close(fds[0]); ::close(fds[1]); return 127; }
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
        if (n > 0) out.append(buf, static_cast<std::size_t>(n));
        else if (n == 0) break;
        else if (errno != EINTR) break;
    }
    ::close(fds[0]);
    int st = 0;
    for (;;) {
        if (::waitpid(pid, &st, 0) == pid) break;
        if (errno != EINTR) return 127;
    }
    return WIFEXITED(st) ? WEXITSTATUS(st) : 128;
}
static double field(const std::string& out, const char* key) {
    const auto k = out.find(key);
    return k == std::string::npos ? std::nan("") : std::atof(out.c_str() + k + std::strlen(key));
}
static void test_external_cli_args() {
    std::puts("[external_cli_args] relax --potential argument and failure exit codes (no python3 needed)");
    if (g_cli.empty()) { std::puts("  SKIP: no atomforge path given"); g_skip = true; return; }
    std::string c;
    auto invoke = [&](std::vector<std::string> tail) {
        std::vector<std::string> args{"/usr/bin/timeout", "60s", g_cli};
        args.insert(args.end(), tail.begin(), tail.end());
        return run(args, c);
    };
    // Exit codes without python3: 1 for usage / argument errors, 2 for failures while running.
    int sc = invoke({"relax", "A1", "Ar", "--volume", "40", "--no-elastic", "--potential", "bogus"});
    CHECK(sc == 1 && c.find("unknown --potential") != std::string::npos, "bogus spec (a bad value): status %d", sc);
    sc = invoke({"relax", "A1", "Ar", "--volume", "40", "--no-elastic", "--potential", "lj:1,2"});
    CHECK(sc == 1 && c.find("lj:EPS,SIGMA,RC") != std::string::npos, "malformed lj spec: status %d", sc);
    sc = invoke({"relax", "A1", "Ar", "--potential", "lj"});
    CHECK(sc == 2 && c.find("--volume") != std::string::npos, "element without a reference volume: status %d", sc);
    sc = invoke({"relax", "L1_2", "Cu", "Xx"});
    CHECK(sc == 2 && c.find("no parameters for Xx") != std::string::npos, "unsupported element: status %d '%s'", sc, c.c_str());
    sc = invoke({"relax", "L1_2", "Cu", "Au", "extra"});
    CHECK(sc == 1 && c.find("unexpected argument extra") != std::string::npos, "extra argument: status %d", sc);
    sc = invoke({"relax", "A1", "Cu", "--fmax", "nope"});
    CHECK(sc == 1 && c.find("--fmax expects") != std::string::npos, "bad option value: status %d", sc);
    sc = invoke({"relax", "A1", "Ar", "--volume", "40", "--no-elastic", "--potential", "external:true", "--worker-log", "/nonexistent-atomforge-dir/w.log"});
    CHECK(sc == 2 && c.find("cannot open worker log") != std::string::npos, "unusable --worker-log: status %d '%s'", sc, c.c_str());
}

static void test_external_cli() {
    std::puts("[external_cli] atomforge relax --potential external:\"python3 quantum/worker.py lj\" matches --potential lj");
    if (g_cli.empty()) { std::puts("  SKIP: no atomforge path given"); g_skip = true; return; }
    std::string a, b, c;
    auto invoke = [&](std::string& out, std::vector<std::string> tail, const char* limit = "60s") {
        std::vector<std::string> args{"/usr/bin/timeout", limit, g_cli};
        args.insert(args.end(), tail.begin(), tail.end());
        return run(args, out);
    };
    if (!have_python()) return;
    int sc = 0;

    const int sa = invoke(a, {"relax", "A1", "Ar", "--volume", "40", "--no-elastic", "--potential", "lj"});
    const int sb = invoke(b, {"relax", "A1", "Ar", "--volume", "40", "--no-elastic", "--potential", "external:" + lj_command(), "--worker-log", log_path("cli")});
    std::printf("%s%s", a.c_str(), b.c_str());
    CHECK(sa == 0 && sb == 0, "exit status %d / %d", sa, sb);
    CHECK(b.find("potential: external:lj(") != std::string::npos && b.find("worker evaluations") != std::string::npos, "external run output");
    const double ea = field(a, "E = "), eb = field(b, "E = "), va = field(a, "V = "), vb = field(b, "V = ");
    CHECK(std::abs(ea - eb) < 1e-12 && std::abs(va - vb) < 1e-12 && ea < -0.07, "E %.6f vs %.6f, V %.4f vs %.4f", ea, eb, va, vb);
    sc = invoke(c, {"relax", "A1", "Ar", "--volume", "40", "--no-elastic", "--potential", "external:/nonexistent/worker"});
    CHECK(sc == 2 && c.find("error:") != std::string::npos && c.find("exit status 127") != std::string::npos, "missing worker: status %d '%s'", sc, c.c_str());
    sc = invoke(c, {"relax", "A1", "Ar", "--volume", "40", "--no-elastic", "--worker-timeout", "inf", "--potential", "external:" + lj_command()});
    CHECK(sc == 0, "--worker-timeout inf: status %d", sc);

    // atomforge killed (Ctrl-C = SIGINT, or SIGKILL) while the worker is busy: the worker must not outlive it. Once with
    // worker.py (which also has its own watchdog), once with a plain shell worker that relies on atomforge's supervisor.
    struct Kill { const char* sig; bool shell; };
    for (const Kill k : {Kill{"INT", false}, Kill{"KILL", false}, Kill{"INT", true}}) {
        const char* sig = k.sig;
        const std::string pf = log_path("orphan") + "." + sig + (k.shell ? ".sh" : "") + ".pid";
        std::remove(pf.c_str());
        // $$ is the worker shell's own pid; that shell then replaces itself with sleep.
        const std::string worker = k.shell ? "sh -c 'echo $$ > " + pf + "; exec sleep 30'" : lj_command("--fault hang --pid-file " + pf);
        sc = run({"/usr/bin/timeout", "-s", sig, "2", g_cli, "relax", "A1", "Ar", "--volume", "40", "--potential", "external:" + worker}, c);
        const long wpid = read_pid(pf);
        const bool gone = wpid > 0 && wait_dead(wpid, 5);
        std::printf("  SIG%s to atomforge mid-%s (%s worker): status %d, worker pid %ld %s\n", sig, k.shell ? "handshake" : "evaluation",
                    k.shell ? "shell" : "worker.py", sc, wpid, gone ? "exited" : "STILL RUNNING");
        CHECK(wpid > 0 && gone, "worker %ld outlived atomforge after SIG%s", wpid, sig);
        if (wpid > 0 && !gone) ::kill(pid_t(wpid), SIGKILL);   // exact pid, created by this test
        std::remove(pf.c_str());
    }

    // search end to end through the worker (reduced: one prototype, no solid solutions or MC, Gamma-only phonons)
    const std::string dir = log_path("cli_search") + ".d";
    sc = invoke(c, {"search", "Ar", "Kr", "--potential", "external:" + lj_command(), "--volume", "38,38",
                    "--prototypes", "L1_2", "--no-ss", "--no-mc", "--md-steps", "20", "--phonon-supercell", "1", "--out", dir}, "120s");
    std::ifstream rf(dir + "/report.json");
    std::stringstream rs; rs << rf.rdbuf();
    const std::string rep = rs.str();
    std::printf("  search: status %d, report %zu bytes\n", sc, rep.size());
    CHECK(sc == 0 && c.find("worker evaluations") != std::string::npos && c.find("not assessed") != std::string::npos &&
          c.find("dynamically stable") == std::string::npos, "search via the worker (1x1x1 phonons: not assessed): status %d\n%s", sc, c.c_str());
    CHECK(rep.find("\"potential\": \"external:lj(") != std::string::npos, "report.json does not name the external backend");
    CHECK(rep.find("\"phonons\": {") != std::string::npos && rep.find("L1_2 Ar3Kr") != std::string::npos, "report.json lacks the screened L1_2 candidate with phonons");
    bool ok = true;
    try { (void)json::parse(rep); } catch (const std::exception&) { ok = false; }
    CHECK(ok, "report.json is not valid JSON");
    std::filesystem::remove_all(dir);
    sc = run({g_cli, "search", "Ar", "Kr", "--potential", "lj"}, c);
    CHECK(sc == 2 && c.find("volume_per_atom") != std::string::npos, "search outside the Zhou04 table without --volume: status %d", sc);
    sc = run({g_cli, "search", "Cu", "Au", "--volume", "12"}, c);
    CHECK(sc == 1 && c.find("--volume expects VA,VB") != std::string::npos, "bad --volume: status %d", sc);
}

// ---------------------------------------------------------------- the optional backends, end to end
// r -> (I + e) r for a symmetric strain e.
static Structure strained(Structure s, const Mat3& e) {
    Mat3 F = Mat3::identity();
    for (int k = 0; k < 9; ++k) F.m[k] += e.m[k];
    s.deform(F);
    return s;
}
static double trace(const Mat3& m) { return m(0, 0) + m(1, 1) + m(2, 2); }

// Periodic Kohn-Sham DFT through the bridge on the smallest sensible system: the 1-atom primitive cell of fcc Al, PBE,
// GTH pseudopotential, gth-szv, 2x2x2 k-points, Fermi smearing. The settings are far from converged; the test checks the
// plumbing (units, sign conventions, energy consistent with the stress, the relaxer driving DFT), not aluminium.
static void test_external_pyscf() {
    std::puts("[external_pyscf] PySCF (PBE, GTH, k-points) through the bridge: fcc Al energy, forces and stress vs finite differences, relaxation");
    if (!have_python() || !have_backend("pyscf")) return;
    const std::string cmd = "python3 '" + kWorker + "' pyscf --basis gth-szv --kpts 2,2,2 --threads 2";
    ExternalOptions o; o.log_path = log_path("pyscf"); o.hello_timeout_s = 120; o.eval_timeout_s = 600;
    const auto t0 = std::chrono::steady_clock::now();
    auto secs = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    ExternalPotential ext(cmd, {"Al"}, o);
    CHECK(ext.name().find("external:pyscf(PBE/gth-szv/gth-pbe,k=2,2,2") == 0, "name '%s'", ext.name().c_str());
    CHECK(std::abs(ext.mass(0) - 26.98) < 0.01, "Al mass %.4f", ext.mass(0));

    const Structure s = primitive_fcc(4.05);
    const auto e0 = evaluate(s, ext);
    const double w0 = trace(e0.virial);
    double off = 0;
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) if (a != b) off = std::max(off, std::abs(e0.virial(a, b)));
    const double aniso = std::max(std::abs(e0.virial(0, 0) - w0 / 3), std::max(std::abs(e0.virial(1, 1) - w0 / 3), std::abs(e0.virial(2, 2) - w0 / 3)));
    std::printf("  a = 4.05 A: F = %.6f eV, |force| = %.1e eV/A, tr W = %.5f eV, anisotropy %.1e, off-diagonal %.1e eV  (%.0f s)\n",
                e0.energy, norm(e0.forces[0]), w0, aniso, off, secs());
    // Regression value: PySCF 2.15.1, results/pyscf_bridge_fd_log.txt (free energy with 0.01 Ha Fermi smearing).
    CHECK(std::abs(e0.energy - (-56.499177)) < 5e-3, "energy %.6f eV, expected -56.499177", e0.energy);
    CHECK(norm(e0.forces[0]) < 1e-5, "force on the only atom %.3e eV/A (zero by symmetry)", norm(e0.forces[0]));
    CHECK(aniso < 1e-4 && off < 1e-4, "cubic cell: virial not isotropic (%.2e, %.2e eV)", aniso, off);
    CHECK(w0 < -0.3 && w0 > -1.0, "tr W = %.4f eV: at 4.05 A this basis wants to expand (about -0.64 eV)", w0);

    // The energy must be the quantity the stress is the derivative of (the free energy): finite isotropic strain.
    const double h = 2e-3;
    const double ep = evaluate(strained(s, Mat3::diag(h, h, h)), ext).energy;
    const double em = evaluate(strained(s, Mat3::diag(-h, -h, -h)), ext).energy;
    const double wfd = (ep - em) / (2 * h);
    std::printf("  tr W: analytic %.5f eV, finite strain %.5f eV  (%.0f s)\n", w0, wfd, secs());
    CHECK(std::abs(wfd - w0) < 0.01 * std::abs(w0), "analytic tr W %.5f vs finite strain %.5f eV", w0, wfd);

    // Forces and a shear component of the virial against finite differences, which the 1-atom cubic cell cannot test
    // (there both vanish by symmetry): Al in the 2-atom tetragonal cell of the fcc lattice (a/sqrt2, a/sqrt2, a) with one
    // atom displaced by (0.3, -0.3, 0.1) A, at the Gamma point only (6 electrons, an even number) to keep it cheap. Then
    // the same structure with --multigrid, which must give the same energy, forces and virial as the standard integrator.
    {
        ExternalOptions og = o; og.log_path = log_path("pyscf_gamma");
        const std::string gcmd = "python3 '" + kWorker + "' pyscf --basis gth-szv --kpts 1,1,1 --threads 2";
        ExternalPotential g(gcmd, {"Al"}, og);
        const double at = 4.05 / std::sqrt(2.0);
        Structure s2;
        s2.cell = Mat3::diag(at, at, 4.05);
        s2.add_frac(Vec3{0, 0, 0}, 0);
        s2.add_frac(Vec3{0.5, 0.5, 0.5}, 0);
        s2.pos[1] += Vec3{0.30, -0.30, 0.10};
        const auto eg = evaluate(s2, g);
        const double hd = 2e-3;
        Structure p = s2, m = s2;
        p.pos[1][0] += hd;
        m.pos[1][0] -= hd;
        const double ffd = -(evaluate(p, g).energy - evaluate(m, g).energy) / (2 * hd);
        Mat3 sp{}, sm{};                                   // symmetric strain e_xy = e_yx = +-h/2: dE = W_xy h
        sp(0, 1) = sp(1, 0) = hd / 2;
        sm(0, 1) = sm(1, 0) = -hd / 2;
        const double wxy = (evaluate(strained(s2, sp), g).energy - evaluate(strained(s2, sm), g).energy) / (2 * hd);
        std::printf("  2-atom cell, Gamma: F_x(atom 2) analytic %.5f, finite difference %.5f eV/A; W_xy analytic %.5f, finite strain %.5f eV  (%.0f s)\n",
                    eg.forces[1][0], ffd, eg.virial(0, 1), wxy, secs());
        CHECK(std::abs(eg.forces[1][0]) > 0.1 && std::abs(eg.virial(0, 1)) > 0.02, "test structure: F_x %.4f eV/A, W_xy %.4f eV too small to test",
              eg.forces[1][0], eg.virial(0, 1));
        CHECK(std::abs(ffd - eg.forces[1][0]) < 5e-4 + 0.01 * std::abs(ffd), "force: analytic %.5f vs finite difference %.5f eV/A", eg.forces[1][0], ffd);
        CHECK(std::abs(wxy - eg.virial(0, 1)) < 5e-4 + 0.01 * std::abs(wxy), "W_xy: analytic %.5f vs finite strain %.5f eV", eg.virial(0, 1), wxy);
        ExternalOptions om = og; om.log_path = log_path("pyscf_mg");
        ExternalPotential mg(gcmd + " --multigrid", {"Al"}, om);
        const auto& es = eg;
        const auto emg = evaluate(s2, mg);
        double dfm = 0, dwm = 0;
        for (std::size_t i = 0; i < s2.size(); ++i) dfm = std::max(dfm, norm(emg.forces[i] - es.forces[i]));
        for (int k = 0; k < 9; ++k) dwm = std::max(dwm, std::abs(emg.virial.m[k] - es.virial.m[k]));
        std::printf("  --multigrid: |dE| = %.1e eV, |dF| = %.1e eV/A, |dW| = %.1e eV  (%.0f s)\n", std::abs(emg.energy - es.energy), dfm, dwm, secs());
        CHECK(mg.name().find("multigrid") != std::string::npos, "name '%s'", mg.name().c_str());
        CHECK(std::abs(emg.energy - es.energy) < 1e-5 && dfm < 1e-4 && dwm < 1e-3, "multigrid vs standard: dE %.2e eV, dF %.2e eV/A, dW %.2e eV",
              emg.energy - es.energy, dfm, dwm);
    }

    // FIRE on the cell volume, driven by the DFT stress.
    const auto r = relax(s, ext, RelaxOptions{CellMode::Hydrostatic, 2e-2, 40});
    const double a1 = std::cbrt(4 * r.s.volume());
    const auto e1 = evaluate(r.s, ext);
    const double pGPa = trace(e1.virial) / 3 / r.s.volume() * units::eV_per_A3_to_GPa;
    std::printf("  relaxed: a = %.4f A, F = %.6f eV, %d steps, residual stress %.3f GPa, %ld worker calls  (%.0f s)\n", a1, r.energy,
                r.steps, pGPa, ext.evaluations(), secs());
    CHECK(r.converged, "hydrostatic relaxation did not converge in %d steps", r.steps);
    CHECK(a1 > 4.05 && a1 < 4.6, "relaxed lattice constant %.4f A", a1);
    CHECK(r.energy < e0.energy - 1e-3, "relaxation did not lower the energy (%.6f -> %.6f eV)", e0.energy, r.energy);
    CHECK(std::abs(pGPa) < 0.5, "residual stress %.3f GPa", pGPa);

    // The unrestricted (spin-polarised) path: aluminium has no moment, so it must fall back onto the restricted result.
    ExternalOptions ou = o; ou.log_path = log_path("pyscf_u");
    ExternalPotential extu(cmd + " --spin-polarised", {"Al"}, ou);
    const auto u0 = evaluate(s, extu);
    std::printf("  spin-polarised start: F = %.6f eV (restricted %.6f), tr W = %.5f eV  (%.0f s)\n", u0.energy, e0.energy, trace(u0.virial), secs());
    CHECK(extu.name().find("spin-polarised") != std::string::npos, "name '%s'", extu.name().c_str());
    CHECK(std::abs(u0.energy - e0.energy) < 1e-4, "unrestricted %.6f vs restricted %.6f eV", u0.energy, e0.energy);
    CHECK(std::abs(trace(u0.virial) - w0) < 1e-3, "unrestricted tr W %.5f vs restricted %.5f eV", trace(u0.virial), w0);

    // 3 electrons on 27 k-points cannot be paired. PySCF's restricted smearing would silently add one electron to the
    // 27 cells; the worker must refuse, and stay usable.
    ExternalOptions oo = o; oo.log_path = log_path("pyscf_odd");
    ExternalPotential odd("python3 '" + kWorker + "' pyscf --basis gth-szv --kpts 3,3,3 --threads 2", {"Al"}, oo);
    bool threw = false; std::string msg;
    try { (void)evaluate(s, odd); } catch (const ExternalPotentialError& e) { threw = true; msg = e.what(); }
    CHECK(threw && msg.find("odd number") != std::string::npos && msg.find("--spin-polarised") != std::string::npos,
          "odd electron count with restricted orbitals was not refused: %s", msg.c_str());
    // The refusal is an error reply: the worker must still answer. A second request gets the same refusal.
    threw = false;
    msg.clear();
    try { (void)evaluate(s, odd); } catch (const ExternalPotentialError& e) { threw = true; msg = e.what(); }
    CHECK(threw && msg.find("odd number") != std::string::npos && odd.alive(), "the worker did not survive the refusal: %s", msg.c_str());
}

// A MACE foundation model through the bridge. Needs mace-torch and a model file named by ATOMFORGE_MACE_MODEL (the test
// does not download anything). MACE is a machine-learned potential, not DFT; the last check is the reason it is here:
// it gives B2 NiAl a formation energy of the right sign and size, which the Zhou04 mixing rule does not.
static void test_external_mace() {
    std::puts("[external_mace] MACE through the bridge: forces and virial vs finite differences, B2 NiAl formation energy");
    if (!have_python()) return;
    const char* model = std::getenv("ATOMFORGE_MACE_MODEL");
    if (!model || !*model) { std::puts("  SKIP: ATOMFORGE_MACE_MODEL does not name a model file"); g_skip = true; return; }
    if (!have_backend("mace")) return;
    ExternalOptions o; o.log_path = log_path("mace"); o.hello_timeout_s = 300; o.eval_timeout_s = 300;
    ExternalPotential ext("python3 '" + kWorker + "' mace --model '" + model + "' --threads 2", {"Ni", "Al"}, o);
    CHECK(ext.name().find("external:mace(") == 0, "name '%s'", ext.name().c_str());

    // rattled B2 NiAl 2x2x2 (16 atoms), slightly sheared
    Structure s = proto("B2").supercell(2, 2, 2);
    s.deform(Mat3::diag(2.89, 2.89, 2.89));
    Mat3 F = Mat3::identity(); F(0, 1) = 0.03; F(2, 2) = 1.02;
    s.deform(F);
    s = rattle(s, 0.08, 11);
    const auto ev = evaluate(s, ext);
    const double h = 1e-3;
    double df = 0, fmax = 0, dw = 0, wmax = 0;
    for (std::size_t i : {std::size_t(0), std::size_t(5)}) for (int k = 0; k < 3; ++k) {
        Structure p = s, m = s; p.pos[i][k] += h; m.pos[i][k] -= h;
        const double fd = -(evaluate(p, ext).energy - evaluate(m, ext).energy) / (2 * h);
        df = std::max(df, std::abs(fd - ev.forces[i][k])); fmax = std::max(fmax, std::abs(ev.forces[i][k]));
    }
    for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) {
        Mat3 e{}; e(a, b) += h / 2; e(b, a) += h / 2;
        Mat3 me{}; me(a, b) -= h / 2; me(b, a) -= h / 2;
        const double fd = (evaluate(strained(s, e), ext).energy - evaluate(strained(s, me), ext).energy) / (2 * h);   // e_ab = e_ba = h/2: dE = W_ab h
        dw = std::max(dw, std::abs(fd - ev.virial(a, b))); wmax = std::max(wmax, std::abs(ev.virial(a, b)));
    }
    std::printf("  rattled B2 2x2x2: max|F| %.3f eV/A, |F - FD| %.1e;  max|W| %.3f eV, |W - FD| %.1e\n", fmax, df, wmax, dw);
    CHECK(fmax > 0.05 && wmax > 0.05, "trivial test structure");
    CHECK(df < 1e-4, "forces differ from finite differences by %.3e eV/A", df);
    CHECK(dw < 3e-3, "virial differs from finite strain by %.3e eV", dw);   // finite-strain truncation is about 4e-4

    // formation energy of B2 NiAl against fcc Ni and fcc Al, all three relaxed
    auto relaxed = [&](const char* p, int a, int b, double a0) {
        Structure st;
        for (const auto& pr : prototypes()) if (pr.name.rfind(p, 0) == 0) st = pr.build(a, b);
        st.deform(Mat3::diag(a0, a0, a0));
        const auto r = relax(st, ext, RelaxOptions{CellMode::Hydrostatic, 1e-3, 300});
        CHECK(r.converged, "%s did not relax", p);
        std::printf("  %-3s a = %.4f A, E = %.5f eV/atom (%d steps)\n", p, std::cbrt(r.s.volume()), r.energy / double(st.size()), r.steps);
        return std::make_pair(r.energy / double(st.size()), std::cbrt(r.s.volume()));
    };
    const auto ni = relaxed("A1", 0, 0, 3.52), al = relaxed("A1", 1, 1, 4.05), b2 = relaxed("B2", 0, 1, 2.89);
    const double ef = b2.first - 0.5 * (ni.first + al.first);
    std::printf("  B2 NiAl formation energy %.4f eV/atom (calorimetry -0.685, Rzyman et al.; Zhou04 EAM +0.07)\n", ef);
    CHECK(std::abs(ni.second - 3.52) < 0.05 && std::abs(al.second - 4.05) < 0.06 && std::abs(b2.second - 2.89) < 0.04,
          "lattice constants %.4f %.4f %.4f A", ni.second, al.second, b2.second);
    // Measured B2 Ef for the pinned model (sha256 75428afe…, mace-torch 0.3.17).
    // All three print -0.6593 eV/atom. The total energies agree to 1e-5 eV/atom:
    //   results/NiAl_mace_run.txt: -659.3 meV/atom (prototype search; torch 2.15.0+cu132 on CPU)
    //   results/NiAl_mace_mpa0_relax.txt: Ni -5.78666, Al -3.74000, B2 -5.42262,
    //     Ef = -5.42262 - 0.5*(-5.78666 - 3.74000) = -0.6593 (same host and torch)
    //   this test on 2026-12-14, Ubuntu, torch 2.15.0+cpu (the wheel CI installs), same model:
    //     Ni -5.78666, Al -3.74000, B2 -5.42262, Ef -0.6593
    // Cross-platform difference at the printed 0.0001 eV/atom: none, so 0.02 eV/atom is not
    // what the measurements support. The bound is 0.001 eV/atom, ten times that printed place.
    // Calorimetry is -0.685 eV/atom (K. Rzyman, Z. Moser and J.-C. Gachon; README).
    // L1_2 Ni3Al in the relax record is -0.4262 and is not recomputed here.
    CHECK(std::abs(ef - (-0.6593)) < 0.001, "B2 NiAl formation energy %.4f eV/atom, expected -0.6593 within 0.001", ef);
}

int main(int argc, char** argv) {
    struct Group { const char* name; void (*fn)(); };
    const Group groups[] = {{"lj", test_lj}, {"external", test_external}, {"external_relax", test_external_relax}, {"external_errors", test_external_errors}, {"external_json", test_external_json},
                            {"external_locale", test_external_locale}, {"external_cli_args", test_external_cli_args}, {"external_cli", test_external_cli}, {"external_search", test_external_search},
                            {"external_pyscf", test_external_pyscf}, {"external_mace", test_external_mace}};
    const char* want = argc > 1 ? argv[1] : nullptr;
    if (argc > 2) {
        if (!argv[2][0] || std::strchr(argv[2], '\n')) {
            std::fprintf(stderr, "atomforge path is empty or contains a newline\n");
            return 2;
        }
        g_cli = argv[2];
    }
    bool ran = false;
    for (const auto& g : groups) {
        if (want && std::strcmp(want, g.name)) continue;
        const auto t0 = std::chrono::steady_clock::now();
        const int failed_before = g_fail;
        g_group = g.name;
        try { g.fn(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL %s: uncaught exception: %s\n", g.name, e.what()); }
        close_group_dir(g_fail == failed_before);
        std::printf("  (%s: %.2f s)\n", g.name, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        ran = true;
    }
    if (!ran) { std::fprintf(stderr, "unknown test group '%s'\n", want); return 2; }
    std::printf("\n%d checks passed, %d failed%s\n", g_pass, g_fail, g_skip ? " (some groups skipped: python3, a backend's packages or a model file not found)" : "");
    if (g_fail) return 1;
    return (g_skip && g_pass == 0) ? 77 : 0;
}
