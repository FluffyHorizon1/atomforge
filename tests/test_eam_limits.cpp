// EAM limits: tests that pin what the Zhou-Johnson-Wadley EAM (the default potential of search and relax) cannot do.
//
//   test_eam_limits eam_nial    Ni-Al is a KNOWN FAILURE (README "Validation"): the ordered prototypes come out near zero or positive
//                               in formation energy (the lowest, L1_2 NiAl3, at -9 meV/atom), where calorimetry gives -0.685 eV/atom
//                               for B2 NiAl. This group asserts the current known-bad numbers, so it passes while the failure is
//                               unchanged and FAILS (with a message saying what to update) if the failure changes in either
//                               direction: a fixed potential, or a regression that moves the numbers. It is not a statement that the
//                               numbers are right.
//   test_eam_limits eam_warn    What users see of that failure: the CLI's warning, eam_known_failure in report.json and the suffix on
//                               the screen verdicts. Cu-Au gets none of them, and relaxing elemental Ni does not warn.
//   test_eam_limits eam_scope   Which elements the EAM can treat at all: 17 metals. O, N, Si and Nb (the QPU stack's oxides, nitride,
//                               substrate and a second superconductor) have no parameters; asking for them is an error, not a guess.
//   test_eam_limits cli_deadline  The helper that runs the CLI for eam_warn kills a hung child at its deadline.
//
// The pins are the values recorded in results/NiAl/report.json (potential Zhou04-EAM), except B2's energy above the hull and the number
// of hull vertices, which are for the hull of the ordered prototypes alone (see kEhullB2). eam_nial also checks the formation energies
// of the ten ordered prototypes of that file against a fresh computation, so those ten numbers cannot drift from the code unnoticed.
// The record's solid-solution and Monte Carlo entries are not checked; step 3 of test_eam_nial says why.
#include "atomforge/atomforge.hpp"
#include "json_mini.hpp"
#include <chrono>
#include <cmath>
#include <cerrno>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <poll.h>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <sys/wait.h>
#include <unistd.h>
#include <utility>
#include <vector>

// The CLI path is a compile-time path to the built executable, not a command-line
// argument. Passing it through argv and popen is what CodeQL reported on #58.
#ifndef ATOMFORGE_CLI
#define ATOMFORGE_CLI ""
#endif

#ifndef ATOMFORGE_SOURCE_DIR
#define ATOMFORGE_SOURCE_DIR "."
#endif

using namespace atomforge;
static int g_fail = 0, g_pass = 0;
#define CHECK(cond, ...) do { if (cond) { ++g_pass; } else { ++g_fail; std::printf("  FAIL %s:%d  ", __FILE__, __LINE__); std::printf(__VA_ARGS__); std::printf("\n"); } } while (0)

// What to do if a pin or an inequality of eam_nial fails, or if an ordered prototype of the record is missing or has another formation
// energy. Printed in each of these cases.
static const char* kUpdate =
    "the EAM Ni-Al known failure, or its record, has CHANGED. If that is intended (new potential, fixed mixing), update together: the pins in "
    "tests/test_eam_limits.cpp; what README.md, docs/EAM_LIMITATIONS.md, CMakeLists.txt, tests/test_external.cpp (external_mace) and the CLI's "
    "warning (src/main.cpp) say about Ni-Al with the EAM; the record, results/NiAl/ with results/NiAl_run.txt (made by `atomforge search Ni Al`), "
    "its entry in results/PROVENANCE.md, which gives the build of the committed one, and its line in tests/check_results_provenance.py; and, if "
    "Ni-Al no longer fails, that warning itself, eam_known_failure_system in include/atomforge/search.hpp, the EAM caveat in "
    "include/atomforge/materials.hpp and the tests of these three. If it is not intended, either a change to the potential, the relaxation, the "
    "prototypes or the hull moved a number that was meant to stay put, or results/NiAl/report.json was edited.";

// Experiment, README "Validation": calorimetry gives -0.685 eV/atom for B2 NiAl, -0.60 to -0.70 across methods. The checks use the weak
// end of that range.
static constexpr double kExperimentB2 = -0.6;
// Pins, eV/atom. kEfB2 and the elemental energies are the values in results/NiAl/report.json (Zhou04-EAM, default search options).
// kEhullB2 is relative to the hull of the ordered prototypes only (report.json's 0.0746 includes the Monte Carlo point at NiAl3,
// which this fast test does not run). kEfMinProto is L1_2 NiAl3, the most strongly bound prototype: -9 meV/atom, "near zero".
static constexpr double kEfB2 = 0.0676393, kEhullB2 = 0.0738018, kMuNi = -4.45, kMuAl = -3.58, kEfMinProto = -0.00924;
// Ordering failure (equiatomic ordered phases): the EAM puts B2 (the observed NiAl structure) 56 meV ABOVE L1_1 and 51 meV above L1_0.
static constexpr double kEfL10 = 0.0162, kEfL11 = 0.0121;
static constexpr double kBoundFloor = -0.05;   // no Ni-Al prototype or hull vertex may bind by more than 50 meV/atom (experiment: 600 to 700 for B2 NiAl)
static constexpr double kTolPin = 2e-3;       // eV/atom: tight enough that any change to the potential or relaxation shows
static constexpr double kTolRecord = 1e-6;    // fresh computation vs the committed report.json: the same code, so equal to the 6
                                              // significant digits of the record, which round |Ef| < 1 eV/atom by at most 5e-7
static constexpr int kPrototypes = 10;        // ordered prototypes of a binary search; the record has the same ten

static SearchResult nial_prototypes() {
    SearchOptions o;
    o.verbose = false;
    o.ss_parents.clear();         // no random solid solutions
    o.mc_parents.clear();         // no Monte Carlo ordering: the ordered prototypes decide the verdict and are deterministic
    o.screen_window = -1;         // no stability screen: its MD is not what is pinned here
    return binary_search("Ni", "Al", o);
}

static void test_eam_nial() {
    std::puts("[eam_nial] Ni-Al with the Zhou04 EAM: the documented known failure, pinned");
    const SearchResult R = nial_prototypes();
    const Candidate* b2 = nullptr; const Candidate* l10 = nullptr; const Candidate* l11 = nullptr;
    double min_proto_ef = 1e9; std::string min_proto;
    int n_proto = 0;
    for (const auto& c : R.candidates) {
        if (c.source != "prototype") continue;
        ++n_proto;
        if (c.label.rfind("B2 ", 0) == 0) b2 = &c;
        if (c.label.rfind("L1_0 NiAl", 0) == 0) l10 = &c;
        if (c.label.rfind("L1_1 NiAl", 0) == 0) l11 = &c;
        if (c.ef < min_proto_ef) { min_proto_ef = c.ef; min_proto = c.label; }
    }
    std::printf("  references: %s (%.4f eV), %s (%.4f eV); %d ordered prototypes, lowest Ef %+.4f eV/atom (%s)\n",
                R.refA.c_str(), R.muA, R.refB.c_str(), R.muB, n_proto, min_proto_ef, min_proto.c_str());
    CHECK(R.refA == "Ni A1 (fcc)" && R.refB == "Al A1 (fcc)", "references are %s / %s, expected Ni A1 (fcc) / Al A1 (fcc); %s", R.refA.c_str(), R.refB.c_str(), kUpdate);
    CHECK(std::abs(R.muA - kMuNi) < kTolPin && std::abs(R.muB - kMuAl) < kTolPin, "elemental energies %.4f / %.4f eV, pinned %.4f / %.4f; %s", R.muA, R.muB, kMuNi, kMuAl, kUpdate);
    CHECK(b2 != nullptr, "no B2 NiAl prototype among the candidates; %s", kUpdate);
    if (!b2) return;
    std::printf("  B2 NiAl: Ef %+.5f eV/atom, Ehull %.5f eV/atom, %.3f A^3/atom (experiment: -0.60 to -0.70 eV/atom)\n", b2->ef, b2->e_hull, b2->vol_per_atom);
    CHECK(b2->converged, "B2 NiAl relaxation did not converge");
    CHECK(std::abs(b2->x - 0.5) < 1e-12 && b2->relaxed.size() == 2, "B2 NiAl should be the 2-atom 50:50 cell");

    // 1. The known-bad numbers, pinned.
    CHECK(std::abs(b2->ef - kEfB2) < kTolPin, "B2 NiAl Ef = %+.5f eV/atom, pinned %+.5f +- %.0e; %s", b2->ef, kEfB2, kTolPin, kUpdate);
    CHECK(std::abs(b2->e_hull - kEhullB2) < kTolPin, "B2 NiAl Ehull = %.5f eV/atom, pinned %.5f +- %.0e; %s", b2->e_hull, kEhullB2, kTolPin, kUpdate);

    // 2. The failure itself, stated as inequalities so that the message says which direction it moved.
    CHECK(b2->ef > 0, "B2 NiAl Ef = %+.5f: no longer positive. The EAM now binds Ni-Al; %s", b2->ef, kUpdate);
    CHECK(b2->ef - kExperimentB2 > 0.5, "B2 NiAl Ef = %+.5f eV/atom is within 0.5 eV of experiment (%.1f); the failure shrank; %s", b2->ef, kExperimentB2, kUpdate);
    // Ordering failure: of the equiatomic ordered phases the EAM ranks B2 above L1_1 and L1_0 (the wrong way round for NiAl).
    CHECK(l10 && l11, "L1_0 / L1_1 NiAl prototypes missing");
    if (l10 && l11) {
        std::printf("  equiatomic Ef: L1_1 %+.4f, L1_0 %+.4f, B2 %+.4f eV/atom\n", l11->ef, l10->ef, b2->ef);
        CHECK(std::abs(l10->ef - kEfL10) < kTolPin && std::abs(l11->ef - kEfL11) < kTolPin, "L1_0 / L1_1 NiAl Ef = %+.5f / %+.5f, pinned %+.4f / %+.4f; %s", l10->ef, l11->ef, kEfL10, kEfL11, kUpdate);
        CHECK(b2->ef > l10->ef + 0.03 && b2->ef > l11->ef + 0.03, "B2 NiAl is no longer 30 meV or more above L1_0 and L1_1 (the ordering failure changed); %s", kUpdate);
    }
    // The most strongly bound prototype is still only -9 meV/atom ("near zero"): nothing comes close to a real intermetallic.
    CHECK(std::abs(min_proto_ef - kEfMinProto) < kTolPin && min_proto == "L1_2 NiAl3", "lowest prototype Ef = %+.5f (%s), pinned %+.5f (L1_2 NiAl3); %s", min_proto_ef, min_proto.c_str(), kEfMinProto, kUpdate);
    CHECK(min_proto_ef > kBoundFloor, "an ordered Ni-Al prototype now binds by %.3f eV/atom (%s), more than %.2f; %s", -min_proto_ef, min_proto.c_str(), -kBoundFloor, kUpdate);
    // Prototype-only hull: the two elements plus that one weakly bound NiAl3 point; no strongly bound compound.
    double hull_min = 0; for (const auto& h : R.hull) hull_min = std::min(hull_min, h.ef);
    CHECK(R.hull.size() == 3 && hull_min > kBoundFloor, "prototype hull has %zu vertices (pinned 3: Ni, L1_2 NiAl3, Al), deepest Ef %+.5f; %s", R.hull.size(), hull_min, kUpdate);

    // 3. The committed record (results/NiAl/report.json) says the same as the code: each of its ten ordered prototypes, B2 among
    //    them, has the formation energy computed here. The record's solid-solution and Monte Carlo entries are not compared.
    //    This test does not compute them (it stops after the prototypes; the full search takes minutes), and the Monte Carlo
    //    ones depend on the build: the record is from a -march=native build (results/PROVENANCE.md), and a build without that
    //    flag, such as CI's, anneals to other orderings, with MC-bcc NiAl3, the deepest hull point, at -11.2 instead of -10.4
    //    meV/atom.
    const std::string path = std::string(ATOMFORGE_SOURCE_DIR) + "/results/NiAl/report.json";
    std::ifstream f(path);
    CHECK(bool(f), "cannot open %s", path.c_str());
    if (!f) return;
    std::stringstream ss; ss << f.rdbuf();
    const mini_json::Value J = mini_json::parse(ss.str());
    CHECK(J.at("potential").s == "Zhou04-EAM", "results/NiAl/report.json potential is %s", J.at("potential").s.c_str());
    std::set<std::string> compared;   // labels of the record's prototypes that were found among the computed ones
    double max_diff = 0;
    for (const auto& c : J.at("candidates").a) {
        if (c.at("source").s != "prototype") continue;
        const std::string& label = c.at("label").s;
        const Candidate* fresh = nullptr;
        for (const auto& k : R.candidates) if (k.source == "prototype" && k.label == label) fresh = &k;
        CHECK(fresh != nullptr, "results/NiAl/report.json prototype %s is not among the computed prototypes; %s", label.c_str(), kUpdate);
        if (!fresh) continue;
        CHECK(compared.insert(label).second, "results/NiAl/report.json lists the prototype %s twice", label.c_str());
        const double diff = std::abs(c.at("ef").n - fresh->ef);
        max_diff = std::max(max_diff, diff);
        CHECK(diff < kTolRecord, "results/NiAl/report.json %s ef %.7f vs computed %.7f; %s", label.c_str(), c.at("ef").n, fresh->ef, kUpdate);
    }
    std::printf("  record: %zu ordered prototypes of results/NiAl/report.json compared, largest Ef difference %.1e eV/atom\n", compared.size(), max_diff);
    CHECK(compared.count(b2->label) == 1, "results/NiAl/report.json has no B2 NiAl prototype");
    CHECK(int(compared.size()) == kPrototypes && n_proto == kPrototypes, "results/NiAl/report.json has %zu of the %d computed prototypes; both numbers should be %d; %s",
          compared.size(), n_proto, kPrototypes, kUpdate);
}

static void test_eam_scope() {
    std::puts("[eam_scope] elements the Zhou04 EAM can and cannot treat (QPU materials stack)");
    CHECK(zhou04::table.size() == 17, "the Zhou04 table has %zu elements, documented 17 (docs/EAM_LIMITATIONS.md lists them)", zhou04::table.size());
    // Present: metals only. Al, Ta and Ti are elements of the QPU stack that the EAM can describe as bulk metals.
    for (const char* el : {"Al", "Ta", "Ti"}) CHECK(ZhouEAM::lookup(el) != nullptr, "%s should be in the Zhou04 table", el);
    // Absent: the oxygen, nitrogen, silicon and niobium the stack needs (AlOx barriers, Nb/Ta oxides, TiN, Si substrate).
    for (const char* el : {"O", "N", "Si", "Nb"}) {
        CHECK(ZhouEAM::lookup(el) == nullptr, "%s is now in the Zhou04 table: update docs/EAM_LIMITATIONS.md and this test", el);
        bool threw = false; std::string msg;
        try { ZhouEAM p({"Al", el}); } catch (const std::runtime_error& e) { threw = true; msg = e.what(); }
        CHECK(threw && msg.find(std::string("no parameters for ") + el) != std::string::npos, "ZhouEAM({Al, %s}) should refuse with 'no parameters for %s' (got: %s)", el, el, threw ? msg.c_str() : "no error");
        threw = false; msg.clear();
        try { binary_search("Al", el, SearchOptions{}); } catch (const std::runtime_error& e) { threw = true; msg = e.what(); }
        CHECK(threw, "binary_search(Al, %s) should fail, not produce numbers", el);
    }
    // The compounds the stack is made of cannot be set up: each needs at least one absent element.
    const char* compounds[][3] = {{"AlOx barrier", "Al", "O"}, {"Nb2O5 / Ta2O5 surface oxide", "Ta", "O"}, {"TiN", "Ti", "N"}, {"Si substrate", "Si", "Si"}};
    for (const auto& c : compounds) {
        bool treatable = ZhouEAM::lookup(c[1]) && ZhouEAM::lookup(c[2]);
        std::printf("  %-30s %s + %s: %s\n", c[0], c[1], c[2], treatable ? "TREATABLE" : "not treatable (no EAM parameters)");
        CHECK(!treatable, "%s became treatable; the README 'Toward the quantum level' paragraph and docs/EAM_LIMITATIONS.md need updating", c[0]);
    }
}

struct CliRun {
    int status;          // exit code (127 if dup2, setpgid or exec failed in the child); 128 + signal if killed; 0 if stopped on the marker, or
                         // if waitpid failed (SIGCHLD ignored); -1 if exe is empty, or if pipe, fork or, unexpectedly, the parent's setpgid failed
    std::string out;     // stdout and stderr, interleaved
    bool timed_out;      // the deadline expired and the child's process group was killed
    long pid;            // child pid (0 if it was never started); always reaped by the time run_child returns
};

// Deadlines of the CLI helper, in seconds. A hung CLI must not outlive the test, so run_child kills it at the deadline.
static constexpr int kCliDeadlineS = 180;           // a CLI run that must finish
static constexpr int kCliWarningDeadlineS = 60;     // a run stopped as soon as the known-failure line is out
static constexpr int kTermGraceMs = 2000;           // SIGTERM to SIGKILL grace when stopping a child that was not hung

static bool process_alive(pid_t p) {
    if (::kill(p, 0) != 0) return false;            // ESRCH: gone and reaped
    std::ifstream f("/proc/" + std::to_string(static_cast<long>(p)) + "/stat");
    std::string line;
    if (std::getline(f, line)) {                    // Linux: a zombie (state Z) is dead, only not yet reaped by its new parent
        const auto rp = line.rfind(')');
        if (rp != std::string::npos && rp + 2 < line.size() && line[rp + 2] == 'Z') return false;
    }
    return true;
}

// True once the child pid has terminated. WNOWAIT leaves it an unreaped zombie, so its PID, which is also the
// process-group ID, cannot be reused yet and a killpg(pid) still reaches only the child's own group.
// block = false polls (WNOHANG). ECHILD (nothing left to wait for) counts as exited.
static bool leader_exited(pid_t pid, bool block) {
    for (;;) {
        siginfo_t si{};
        if (::waitid(P_PID, static_cast<id_t>(pid), &si, WEXITED | WNOWAIT | (block ? 0 : WNOHANG)) == 0) return si.si_pid == pid;
        if (errno != EINTR) return true;
    }
}

// Runs exe with args (argv, not a shell command) in its own process group and collects stdout+stderr.
// Ends when the child exits; when stop_marker (if not empty) shows up in the output, after which the child is
// stopped with SIGTERM and, if it ignores that, SIGKILL; or at timeout_ms, when the whole process group is
// SIGKILLed and timed_out is set. In every case the group is SIGKILLed while the leader is still unreaped (alive
// or a zombie), then the leader is reaped, so no member of the group is left running.
// Limit: a descendant that calls setsid() (or setpgid() into another group) leaves the process group, and
// killpg cannot reach it. The CLI does not do that; a daemonising child would need a cgroup or PID namespace.
static CliRun run_child(const std::string& exe, const std::vector<std::string>& args, int timeout_ms, const std::string& stop_marker) {
    if (exe.empty()) return {-1, "ATOMFORGE_CLI is empty", false, 0};
    // argv is built before fork(): between fork() and exec() the child only calls async-signal-safe functions
    // (dup2, close, setpgid, write, execv, _exit), with no allocation.
    std::vector<std::string> owned;
    owned.reserve(args.size() + 1);
    owned.emplace_back(exe);
    owned.insert(owned.end(), args.begin(), args.end());
    std::vector<char*> av;
    av.reserve(owned.size() + 1);
    for (auto& s : owned) av.push_back(&s[0]);
    av.push_back(nullptr);
    int fds[2];
    if (::pipe(fds) != 0) return {-1, "pipe failed", false, 0};
    const pid_t pid = ::fork();
    if (pid < 0) { ::close(fds[0]); ::close(fds[1]); return {-1, "fork failed", false, 0}; }
    if (pid == 0) {
        if (::dup2(fds[1], STDOUT_FILENO) < 0 || ::dup2(fds[1], STDERR_FILENO) < 0) _exit(127);
        ::close(fds[0]);
        ::close(fds[1]);
        if (::setpgid(0, 0) != 0) {                 // own group, so one killpg reaches the CLI and anything it spawned
            static const char msg[] = "[test helper] setpgid failed in the child; not starting it\n";
            const ssize_t w = ::write(STDOUT_FILENO, msg, sizeof msg - 1);
            (void)w;
            _exit(127);                             // never exec outside its own group
        }
        ::execv(av[0], av.data());
        _exit(127);
    }
    // Also from the parent, so the group exists before the first killpg. EACCES means the child has already
    // exec'd, which it only does after its own setpgid succeeded; ESRCH means it has already exited. Anything
    // else is unexpected: kill the child itself (not the group, which may not exist), reap it and fail.
    if (::setpgid(pid, pid) != 0 && errno != EACCES && errno != ESRCH) {
        const std::string err = std::strerror(errno);
        ::kill(pid, SIGKILL);
        while (::waitpid(pid, nullptr, 0) < 0 && errno == EINTR) {}
        ::close(fds[0]);
        ::close(fds[1]);
        return {-1, "setpgid failed in the parent: " + err, false, static_cast<long>(pid)};
    }
    ::close(fds[1]);
    std::string out;
    bool eof = false, exited = false, stopped = false, timed_out = false;
    int st = 0;
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::milliseconds(timeout_ms);
    auto drain = [&](int wait_ms) {
        for (;;) {
            if (eof) return;
            pollfd pfd{};
            pfd.fd = fds[0];
            pfd.events = POLLIN;
            const int pr = ::poll(&pfd, 1, wait_ms);
            if (pr < 0 && errno == EINTR) continue;
            if (pr <= 0) return;
            char buf[4096];
            const ssize_t n = ::read(fds[0], buf, sizeof buf);
            if (n > 0) { out.append(buf, static_cast<std::size_t>(n)); wait_ms = 0; continue; }
            if (n < 0 && errno == EINTR) continue;
            eof = true;                              // EOF: the child may have closed stdout and still be running
            return;
        }
    };
    for (;;) {
        if (!stop_marker.empty() && out.find(stop_marker) != std::string::npos) { stopped = true; break; }
        if (leader_exited(pid, false)) { exited = true; break; }
        if (std::chrono::steady_clock::now() >= deadline) { timed_out = true; break; }
        if (eof) ::usleep(5000);
        else drain(20);
    }
    if (exited) {
        eof = false;
        drain(0);                                    // whatever it wrote before it exited
    } else {
        // Deadline, or stopped early. A child that is stopped early gets SIGTERM and a grace period; one that hit
        // the deadline is hung, so the whole group is SIGKILLed at once.
        if (stopped) {
            ::kill(pid, SIGTERM);
            const auto until = std::chrono::steady_clock::now() + std::chrono::milliseconds(kTermGraceMs);
            while (std::chrono::steady_clock::now() < until && !exited) {
                if (leader_exited(pid, false)) exited = true;
                else ::usleep(5000);
            }
        }
    }
    // Sweep the group on every path, including a normal exit, to kill grandchildren the CLI left behind. The
    // leader has not been reaped yet (leader_exited uses WNOWAIT), so pid is still its PID and the group's ID and
    // cannot have been reused by an unrelated process group. A killpg after the reap would have that window.
    ::killpg(pid, SIGKILL);
    if (!exited) {
        ::kill(pid, SIGKILL);                        // the leader itself too, in case it never made it into its group
        leader_exited(pid, true);
    }
    while (::waitpid(pid, &st, 0) < 0 && errno == EINTR) {}   // the one reap of the leader
    ::close(fds[0]);
    int code = -1;
    if (WIFEXITED(st)) code = WEXITSTATUS(st);
    else if (WIFSIGNALED(st)) code = 128 + WTERMSIG(st);
    if (stopped) code = 0;
    if (timed_out)
        out += "\n[test helper] timed out after " + std::to_string(timeout_ms / 1000.0) + " s; the child's process group was killed and reaped\n";
    return {code, out, timed_out, static_cast<long>(pid)};
}

// The atomforge CLI. argv is a list of arguments, not a shell command. until_warning stops once the
// known-failure line has been printed: that line is written before the search, and
// `search Ni Al --quick` at -O0 exceeds the coverage job's per-test timeout.
// A CLI that is still running at its deadline (60 s until_warning, else 180 s) is killed and the check fails.
static CliRun run_cli(const std::vector<std::string>& args, bool until_warning) {
    const int secs = until_warning ? kCliWarningDeadlineS : kCliDeadlineS;
    CliRun r = run_child(ATOMFORGE_CLI, args, secs * 1000, until_warning ? "docs/EAM_LIMITATIONS.md" : "");
    CHECK(!r.timed_out, "the CLI did not finish within its %d s deadline and was killed (args: %s ...)\n%s", secs,
          args.empty() ? "" : args[0].c_str(), r.out.c_str());
    return r;
}

// --- cli_deadline: the helper kills a hung child at its deadline -----------------------------------------------------------------------
// The test re-executes itself as the hung child (hidden first argument), so it needs no shell, sleep binary or the CLI.
static std::string g_self;

[[noreturn]] static void child_hang(bool close_stdout) {
    ::signal(SIGTERM, SIG_IGN);                      // a hung CLI does not stop for SIGTERM
    const pid_t g = ::fork();
    if (g == 0) { for (;;) ::pause(); }
    std::printf("grandchild %ld\n", static_cast<long>(g));
    std::fflush(stdout);
    if (close_stdout) { ::close(STDOUT_FILENO); ::close(STDERR_FILENO); }
    for (;;) ::pause();
}

// A child that leaves a grandchild running (holding the output pipe) and exits normally.
[[noreturn]] static void child_exit_orphan() {
    const pid_t g = ::fork();
    if (g == 0) { for (;;) ::pause(); }
    std::printf("grandchild %ld\n", static_cast<long>(g));
    std::fflush(stdout);
    std::_Exit(0);
}

static bool gone_within(pid_t p, int ms) {
    for (int t = 0; t <= ms; t += 20) {
        if (!process_alive(p)) return true;
        ::usleep(20000);
    }
    return !process_alive(p);
}

static long parse_grandchild(const std::string& out) {
    const auto k = out.find("grandchild ");
    return k == std::string::npos ? 0 : std::atol(out.c_str() + k + 11);
}

static void test_cli_deadline() {
    std::puts("[cli_deadline] the CLI helper kills a hung child, its process group and reaps it at the deadline");
    using clock = std::chrono::steady_clock;
    int st = 0;
    {   // hung child with a grandchild: killed at the 1 s deadline, not after 180 s
        const auto t0 = clock::now();
        const CliRun r = run_child(g_self, {"__hang"}, 1000, "");
        const double s = std::chrono::duration<double>(clock::now() - t0).count();
        CHECK(r.timed_out, "a hung child did not report timed_out");
        CHECK(s >= 0.9 && s < 10.0, "deadline run took %.2f s, expected about 1 s", s);
        CHECK(r.status == 128 + SIGKILL, "hung child status %d, expected %d (SIGKILL)", r.status, 128 + SIGKILL);
        CHECK(r.out.find("timed out after") != std::string::npos, "no clear timeout message in:\n%s", r.out.c_str());
        const long g = parse_grandchild(r.out);
        CHECK(g > 0, "the hung child did not report its grandchild pid:\n%s", r.out.c_str());
        CHECK(r.pid > 0 && !process_alive(static_cast<pid_t>(r.pid)), "the hung child is still alive");
        if (g > 0) CHECK(gone_within(static_cast<pid_t>(g), 5000), "the grandchild %ld survived the deadline kill (orphan)", g);
        CHECK(::waitpid(-1, &st, WNOHANG) < 0 && errno == ECHILD, "an unreaped (zombie) child is left behind");
    }
    {   // the child closed stdout and then hung: EOF must not turn into an unbounded wait
        const auto t0 = clock::now();
        const CliRun r = run_child(g_self, {"__hang_closed"}, 1000, "");
        const double s = std::chrono::duration<double>(clock::now() - t0).count();
        CHECK(r.timed_out && s < 10.0, "a child that closed stdout and hung was not killed at its deadline (%.2f s)", s);
        const long g = parse_grandchild(r.out);
        CHECK(g > 0 && gone_within(static_cast<pid_t>(g), 5000), "grandchild %ld of the closed-stdout child survived", g);
        CHECK(::waitpid(-1, &st, WNOHANG) < 0 && errno == ECHILD, "an unreaped (zombie) child is left behind");
    }
    {   // a child that finishes normally: exit code and output are reported, no timeout
        const CliRun r = run_child(g_self, {"__exit3"}, 30000, "");
        CHECK(!r.timed_out && r.status == 3 && r.out == "hello\n", "normal child: status %d timed_out %d out '%s'", r.status, r.timed_out ? 1 : 0, r.out.c_str());
    }
    {   // a child that exits normally but leaves a grandchild running: the sweep before the reap kills the grandchild
        const auto t0 = clock::now();
        const CliRun r = run_child(g_self, {"__exit_orphan"}, 30000, "");
        const double s = std::chrono::duration<double>(clock::now() - t0).count();
        CHECK(!r.timed_out && r.status == 0 && s < 10.0, "orphaning child: status %d timed_out %d (%.2f s)", r.status, r.timed_out ? 1 : 0, s);
        const long g = parse_grandchild(r.out);
        CHECK(g > 0, "the orphaning child did not report its grandchild pid:\n%s", r.out.c_str());
        if (g > 0) CHECK(gone_within(static_cast<pid_t>(g), 5000), "grandchild %ld survived its parent's normal exit (no sweep)", g);
        CHECK(::waitpid(-1, &st, WNOHANG) < 0 && errno == ECHILD, "an unreaped (zombie) child is left behind");
    }
    {   // stopped early on a marker; the child ignores SIGTERM, so it takes the SIGKILL escalation
        const auto t0 = clock::now();
        const CliRun r = run_child(g_self, {"__hang"}, 30000, "grandchild ");
        const double s = std::chrono::duration<double>(clock::now() - t0).count();
        CHECK(!r.timed_out && r.status == 0, "early stop: status %d timed_out %d", r.status, r.timed_out ? 1 : 0);
        CHECK(s < 10.0, "early stop took %.2f s", s);
        const long g = parse_grandchild(r.out);
        CHECK(g > 0 && gone_within(static_cast<pid_t>(g), 5000), "grandchild %ld survived the early stop", g);
        CHECK(!process_alive(static_cast<pid_t>(r.pid)), "the child survived the early stop");
        CHECK(::waitpid(-1, &st, WNOHANG) < 0 && errno == ECHILD, "an unreaped (zombie) child is left behind");
    }
}

static void test_eam_warn() {
    std::puts("[eam_warn] Ni-Al Zhou04 EAM: warning, report flag, verdict is not evidence");
    CHECK(eam_known_failure_system("Ni", "Al", "Zhou04-EAM"), "Ni-Al on Zhou04 should be the known failure");
    CHECK(eam_known_failure_system("Al", "Ni", "Zhou04-EAM"), "Al-Ni order should be the known failure");
    CHECK(!eam_known_failure_system("Cu", "Au", "Zhou04-EAM"), "Cu-Au is not this known failure");
    CHECK(!eam_known_failure_system("Ni", "Al", "external:mace(model)"), "an external potential is the route out, not the failure");

    SearchOptions o;
    o.verbose = false;
    o.ss_parents.clear();
    o.mc_parents.clear();
    o.prototypes = {"L1_2", "B2"};
    o.md_steps = 20;
    o.screen_window = 1.0;
    const SearchResult R = binary_search("Ni", "Al", o);
    CHECK(R.eam_known_failure, "Ni-Al search did not set eam_known_failure");
    CHECK(std::abs(R.muA + 4.45) < 0.01 && std::abs(R.muB + 3.58) < 0.01, "elemental references moved");
    int screened = 0;
    for (const auto& c : R.candidates) {
        if (!c.screened) continue;
        ++screened;
        CHECK(c.verdict.find("(EAM known failure; not evidence)") != std::string::npos,
              "verdict '%s' is missing the known-failure suffix", c.verdict.c_str());
    }
    CHECK(screened >= 1, "no Ni-Al candidate was screened, so the suffix was not exercised");

    const auto dir = std::filesystem::temp_directory_path() / ("atomforge-eam-warn-" + std::to_string(::getpid()));   // this process's own
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    write_report_json((dir / "library.json").string(), R);
    {
        std::ifstream f(dir / "library.json");
        std::stringstream ss; ss << f.rdbuf();
        const mini_json::Value J = mini_json::parse(ss.str());
        CHECK(J.has("eam_known_failure") && J.at("eam_known_failure").type == mini_json::Value::Bool && J.at("eam_known_failure").b,
              "report.json should carry eam_known_failure true");
    }
    const SearchResult cu = binary_search("Cu", "Au", o);
    CHECK(!cu.eam_known_failure, "Cu-Au search set eam_known_failure");
    for (const auto& c : cu.candidates)
        if (c.screened) CHECK(c.verdict.find("EAM known failure") == std::string::npos, "Cu-Au verdict was tagged: %s", c.verdict.c_str());
    write_report_json((dir / "cuau.json").string(), cu);
    {
        std::ifstream f(dir / "cuau.json");
        std::stringstream ss; ss << f.rdbuf();
        const mini_json::Value J = mini_json::parse(ss.str());
        CHECK(!J.has("eam_known_failure"), "Cu-Au report.json must not gain eam_known_failure");
    }

    const auto quick = run_cli({"search", "Ni", "Al", "--quick", "--out", (dir / "quick").string()}, true);
    CHECK(quick.status == 0 && quick.out.find("known failure") != std::string::npos,
          "search Ni Al --quick did not warn:\n%s", quick.out.c_str());
    const std::string nial_out = (dir / "nial").string();
    const auto finished = run_cli({"search", "Ni", "Al", "--no-ss", "--no-mc", "--prototypes", "L1_2,B2", "--md-steps", "20", "--out", nial_out}, false);
    CHECK(finished.status == 0, "short Ni-Al search exited %d\n%s", finished.status, finished.out.c_str());
    CHECK(finished.out.find("docs/EAM_LIMITATIONS.md") != std::string::npos, "short Ni-Al search did not warn");
    {
        std::ifstream f(nial_out + "/report.json");
        std::stringstream ss; ss << f.rdbuf();
        const mini_json::Value J = mini_json::parse(ss.str());
        CHECK(J.at("potential").s == "Zhou04-EAM" && J.has("eam_known_failure") && J.at("eam_known_failure").b,
              "CLI report.json missing the flag");
        bool tagged = false;
        for (const auto& c : J.at("candidates").a)
            if (c.has("screen") && c.at("screen").at("verdict").s.find("(EAM known failure; not evidence)") != std::string::npos)
                tagged = true;
        CHECK(tagged, "CLI report has no suffixed screen verdict");
    }
    const auto relax = run_cli({"relax", "B2", "Ni", "Al", "--no-elastic"}, false);
    CHECK(relax.status == 0 && relax.out.find("docs/EAM_LIMITATIONS.md") != std::string::npos,
          "relax B2 Ni Al did not warn (status %d)", relax.status);
    const auto elemental = run_cli({"relax", "A1", "Ni", "--no-elastic"}, false);
    CHECK(elemental.status == 0 && elemental.out.find("known failure") == std::string::npos,
          "relax A1 Ni should not warn about the Ni-Al failure");
    const auto cu_cli = run_cli({"search", "Cu", "Au", "--no-ss", "--no-mc", "--prototypes", "L1_2", "--md-steps", "20", "--out", (dir / "cu").string()}, false);
    CHECK(cu_cli.status == 0 && cu_cli.out.find("known failure") == std::string::npos,
          "Cu-Au search printed the Ni-Al warning");
    std::filesystem::remove_all(dir);
}

int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    // Hidden child modes of cli_deadline: this binary re-executes itself as a hung or short-lived child.
    if (!std::strcmp(g, "__hang")) child_hang(false);
    if (!std::strcmp(g, "__hang_closed")) child_hang(true);
    if (!std::strcmp(g, "__exit_orphan")) child_exit_orphan();
    if (!std::strcmp(g, "__exit3")) { std::puts("hello"); return 3; }
    g_self = std::filesystem::absolute(argv[0]).string();
    const bool all = !std::strcmp(g, "all");
    bool ran = false;
    if (all || !std::strcmp(g, "eam_nial")) { test_eam_nial(); ran = true; }
    if (all || !std::strcmp(g, "eam_scope")) { test_eam_scope(); ran = true; }
    if (all || !std::strcmp(g, "eam_warn")) { test_eam_warn(); ran = true; }
    if (all || !std::strcmp(g, "cli_deadline")) { test_cli_deadline(); ran = true; }
    if (!ran) { std::fprintf(stderr, "usage: test_eam_limits [eam_nial|eam_scope|eam_warn|cli_deadline|all]\n"); return 2; }
    std::printf("\n%d checks passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
