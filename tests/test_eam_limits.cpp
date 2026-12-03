// EAM limits: tests that pin what the Zhou-Johnson-Wadley EAM (the only built-in potential for search) cannot do.
//
//   test_eam_limits eam_nial    Ni-Al is a KNOWN FAILURE (README "Validation"): the ordered prototypes come out at zero or positive
//                               formation energy, where experiment gives about -0.6 eV/atom for B2 NiAl. This group asserts the
//                               current known-bad numbers, so it passes while the failure is unchanged and FAILS (with a message
//                               saying what to update) if the failure changes in either direction: a fixed potential, or a
//                               regression that moves the numbers. It is not a statement that the numbers are right.
//   test_eam_limits eam_scope   Which elements the EAM can treat at all: 17 metals. O, N, Si and Nb (the QPU stack's oxides, nitride,
//                               substrate and a second superconductor) have no parameters; asking for them is an error, not a guess.
//   test_eam_limits eam_known_failure <path-to-atomforge>
//                               A Ni-Al run with the EAM is flagged rather than refused (include/atomforge/eam_limits.hpp): the CLI
//                               warns on stderr for search and relax, every verdict ends in "(EAM known failure; not evidence)", and
//                               report.json and the materials sidecar carry a "known_failure" object. Cu-Au, single elements and
//                               Ni-Al through another potential are not flagged, and an argument error exits before the warning.
//
// The pins are the values recorded in results/NiAl/report.json (potential Zhou04-EAM); eam_nial also checks that file's ordered
// prototypes against a fresh computation, so the committed record cannot drift from the code unnoticed.
#include "atomforge/atomforge.hpp"
#include "atomforge/lj.hpp"
#include "json_mini.hpp"
#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>

#ifndef ATOMFORGE_SOURCE_DIR
#define ATOMFORGE_SOURCE_DIR "."
#endif

using namespace atomforge;
static int g_fail = 0, g_pass = 0;
#define CHECK(cond, ...) do { if (cond) { ++g_pass; } else { ++g_fail; std::printf("  FAIL %s:%d  ", __FILE__, __LINE__); std::printf(__VA_ARGS__); std::printf("\n"); } } while (0)

// What to do if a pin below fails. Printed with every failure of the group.
static const char* kUpdate =
    "the EAM Ni-Al known failure has CHANGED. If that is intended (new potential, fixed mixing), update together: the pins in "
    "tests/test_eam_limits.cpp, README.md 'Ni-Al: fails', docs/EAM_LIMITATIONS.md, the known-failure flag in include/atomforge/eam_limits.hpp "
    "(its summary, and whether Ni-Al is still flagged), and results/NiAl/ with results/NiAl_run.txt "
    "(`atomforge search Ni Al > results/NiAl_run.txt 2>&1`, default options). "
    "If it is not intended, a change to the potential, the relaxation or the prototypes moved a number that was meant to stay put.";

// Experiment, README "Validation": B2 NiAl forms with about -0.6 eV/atom.
static constexpr double kExperimentB2 = -0.6;
// Pins, eV/atom. kEfB2 and the elemental energies are the values in results/NiAl/report.json (Zhou04-EAM, default search options).
// kEhullB2 is relative to the hull of the ordered prototypes only (report.json's 0.0746 includes the Monte Carlo point at NiAl3,
// which this fast test does not run). kEfMinProto is L1_2 NiAl3, the most strongly bound prototype: -9 meV/atom, "near zero".
static constexpr double kEfB2 = 0.0676393, kEhullB2 = 0.0738018, kMuNi = -4.45, kMuAl = -3.58, kEfMinProto = -0.00924;
// Ordering failure (equiatomic ordered phases): the EAM puts B2 (the observed NiAl structure) 55 meV ABOVE L1_1 and 51 meV above L1_0.
static constexpr double kEfL10 = 0.0162, kEfL11 = 0.0121;
static constexpr double kBoundFloor = -0.05;   // no Ni-Al prototype or hull vertex may bind by more than 50 meV/atom (experiment: ~600)
static constexpr double kTolPin = 2e-3;       // eV/atom: tight enough that any change to the potential or relaxation shows
static constexpr double kTolRecord = 1e-6;    // fresh computation vs the committed report.json: the same code, so equal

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
    CHECK(b2 != nullptr, "no B2 NiAl prototype among the candidates");
    if (!b2) return;
    std::printf("  B2 NiAl: Ef %+.5f eV/atom, Ehull %.5f eV/atom, %.3f A^3/atom (experiment: about %.1f eV/atom)\n", b2->ef, b2->e_hull, b2->vol_per_atom, kExperimentB2);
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

    // 3. The committed record (results/NiAl/report.json) says the same as the code, for B2 and every other ordered prototype.
    //    Its solid-solution and Monte Carlo entries are not compared: random orderings and annealing amplify floating-point
    //    differences between builds, and the record was made by a -march=native build (the CLI's flags in its commit).
    const std::string path = std::string(ATOMFORGE_SOURCE_DIR) + "/results/NiAl/report.json";
    std::ifstream f(path);
    CHECK(bool(f), "cannot open %s", path.c_str());
    if (!f) return;
    std::stringstream ss; ss << f.rdbuf();
    const mini_json::Value J = mini_json::parse(ss.str());
    CHECK(J.at("potential").s == "Zhou04-EAM", "results/NiAl/report.json potential is %s", J.at("potential").s.c_str());
    bool found = false;
    int compared = 0;
    for (const auto& c : J.at("candidates").a) {
        if (c.at("source").s != "prototype") continue;
        const Candidate* fresh = nullptr;
        for (const auto& k : R.candidates) if (k.source == "prototype" && k.label == c.at("label").s) fresh = &k;
        CHECK(fresh != nullptr, "results/NiAl/report.json prototype %s is not among the computed ones", c.at("label").s.c_str());
        if (!fresh) continue;
        ++compared;
        found = found || fresh == b2;
        // report.json has 6 significant digits, which for |ef| < 1 eV/atom is within kTolRecord
        CHECK(std::abs(c.at("ef").n - fresh->ef) < kTolRecord, "results/NiAl/report.json %s ef %.7f vs computed %.7f", fresh->label.c_str(), c.at("ef").n, fresh->ef);
    }
    CHECK(found, "results/NiAl/report.json has no B2 NiAl candidate");
    CHECK(compared == n_proto, "results/NiAl/report.json has %d of the %d computed prototypes", compared, n_proto);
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

// ---------------------------------------------------------------- eam_known_failure
static std::string g_cli;   // the atomforge executable (second argument); without it the CLI part is skipped

static bool contains(const std::string& s, const std::string& t) { return s.find(t) != std::string::npos; }
static bool ends_with(const std::string& s, const std::string& t) { return s.size() >= t.size() && s.compare(s.size() - t.size(), t.size(), t) == 0; }
static std::string slurp(const std::string& path) { std::ifstream f(path, std::ios::binary); std::stringstream ss; ss << f.rdbuf(); return ss.str(); }
static std::vector<std::string> keys(const mini_json::Value& v) { std::vector<std::string> k; for (const auto& kv : v.o) k.push_back(kv.first); return k; }

static std::string make_temp_dir() {
    const char* t = std::getenv("TMPDIR");
    std::string tmpl = std::string(t && *t ? t : "/tmp") + "/af_known_failure_XXXXXX";
    std::vector<char> buf(tmpl.begin(), tmpl.end());
    buf.push_back('\0');
    return ::mkdtemp(buf.data()) ? std::string(buf.data()) : std::string();
}

struct CliRun { int status = -1; std::string out, err; };
// The atomforge executable with stdout and stderr captured separately (files in `dir`), without a shell.
static CliRun run_cli(const std::vector<std::string>& args, const std::string& dir) {
    CliRun r;
    const std::string fo = dir + "/cli_stdout.txt", fe = dir + "/cli_stderr.txt";
    std::vector<std::string> words{g_cli};
    words.insert(words.end(), args.begin(), args.end());
    std::vector<char*> av;
    for (auto& w : words) av.push_back(const_cast<char*>(w.c_str()));
    av.push_back(nullptr);
    std::fflush(stdout);
    const pid_t pid = ::fork();
    if (pid < 0) return r;
    if (pid == 0) {
        const int o = ::open(fo.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0600);
        const int e = ::open(fe.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0600);
        if (o < 0 || e < 0 || ::dup2(o, STDOUT_FILENO) < 0 || ::dup2(e, STDERR_FILENO) < 0) ::_exit(127);
        ::execv(av[0], av.data());
        ::_exit(127);
    }
    int st = 0;
    while (::waitpid(pid, &st, 0) < 0)
        if (errno != EINTR) return r;
    r.status = WIFEXITED(st) ? WEXITSTATUS(st) : 128;
    r.out = slurp(fo);
    r.err = slurp(fe);
    return r;
}

// Every line starts with "warning: ", the text ends with a newline, and it is plain ASCII.
static bool warning_lines(const std::string& s) {
    if (s.empty() || s.back() != '\n') return false;
    for (std::size_t p = 0; p < s.size(); p = s.find('\n', p) + 1)
        if (s.compare(p, 9, "warning: ") != 0) return false;
    return std::none_of(s.begin(), s.end(), [](char c) { return static_cast<unsigned char>(c) >= 0x80; });
}

// The flag in a parsed report.json: the "known_failure" object right after "potential", and every verdict marked.
static void check_report(const mini_json::Value& J, const KnownFailure& k, const char* what) {
    const std::vector<std::string> want{"system", "potential", "known_failure", "reference", "hull", "candidates"};
    CHECK(keys(J) == want, "%s: report.json keys are not system, potential, known_failure, reference, hull, candidates", what);
    if (!J.has("known_failure")) return;
    const mini_json::Value& f = J.at("known_failure");
    CHECK(f.at("id").s == k.id && f.at("system").s == k.system && f.at("summary").s == k.summary && f.at("doc").s == kEamLimitsDoc &&
          f.at("use_instead").s == kKnownFailureUseInstead && f.at("verdict_suffix").s == kKnownFailureSuffix,
          "%s: report.json known_failure fields differ from eam_known_failure()", what);
    int screened = 0;
    for (const auto& c : J.at("candidates").a) {
        if (!c.has("screen")) continue;
        ++screened;
        CHECK(ends_with(c.at("screen").at("verdict").s, kKnownFailureSuffix), "%s: report.json verdict '%s' lacks the suffix", what, c.at("screen").at("verdict").s.c_str());
    }
    CHECK(screened > 0, "%s: report.json has no screened candidate, so the suffix is untested", what);
}

static void test_eam_known_failure() {
    std::puts("[eam_known_failure] Ni-Al with the EAM is flagged (warning, verdict suffix, report.json and sidecar); other runs are not");
    const std::string suffix = kKnownFailureSuffix;

    // 1. Which runs are flagged: Ni-Al, in either order, with the Zhou04 EAM and nothing else.
    const auto k = eam_known_failure("Zhou04-EAM", "Ni", "Al");
    CHECK(k && k->id == "zhou04-eam:Ni-Al" && k->potential == "Zhou04-EAM" && k->system == "Ni-Al" && !k->summary.empty(),
          "Ni-Al with Zhou04-EAM must be the known failure zhou04-eam:Ni-Al");
    const auto k2 = eam_known_failure("Zhou04-EAM", "Al", "Ni");
    CHECK(k2 && k2->id == "zhou04-eam:Ni-Al", "Al-Ni (the pair in the other order) must be flagged too");
    for (const auto& p : std::vector<std::pair<const char*, const char*>>{{"Ni", "Ni"}, {"Al", "Al"}, {"Cu", "Au"}, {"Ni", "Cu"}, {"Cu", "Al"}, {"Ni", ""}})
        CHECK(!eam_known_failure("Zhou04-EAM", p.first, p.second), "%s-%s with Zhou04-EAM must not be flagged", p.first, p.second);
    for (const char* pot : {"LJ(eps=0.010400,sigma=3.400000,rc=8.500000)", "external:mace", "external:pyscf", "zhou04-eam", ""})
        CHECK(!eam_known_failure(pot, "Ni", "Al"), "Ni-Al through '%s' must not be flagged: the failure is the EAM's", pot);
    if (!k) return;
    const std::string warning = known_failure_warning(*k), reminder = known_failure_reminder(*k);
    CHECK(warning_lines(warning) && contains(warning, kEamLimitsDoc) && contains(warning, "--potential external:") && contains(warning, k->summary),
          "the warning must be 'warning: ' lines naming %s, the summary and the --potential external route:\n%s", kEamLimitsDoc, warning.c_str());
    CHECK(warning_lines(reminder) && std::count(reminder.begin(), reminder.end(), '\n') == 1 && contains(reminder, kEamLimitsDoc),
          "the reminder must be one 'warning: ' line naming %s:\n%s", kEamLimitsDoc, reminder.c_str());

    // 2. The library. A reduced search (L1_2 prototypes, no solid solutions, no Monte Carlo, 20 MD steps) still screens
    //    L1_2 NiAl3, which is on the prototype hull.
    SearchOptions o;
    o.verbose = false; o.prototypes = {"L1_2"}; o.ss_parents.clear(); o.mc_parents.clear(); o.md_steps = 20;
    const SearchResult R = binary_search("Ni", "Al", o);
    CHECK(R.known_failure && R.known_failure->id == k->id, "binary_search(Ni, Al) with the EAM must set known_failure");
    int screened = 0;
    for (const auto& c : R.candidates) {
        if (!c.screened) continue;
        ++screened;
        CHECK(c.verdict == screen_verdict(c, o.phonons) + suffix, "Ni-Al %s: verdict '%s' must be the screen verdict plus '%s'", c.label.c_str(), c.verdict.c_str(), suffix.c_str());
    }
    CHECK(screened > 0, "the reduced Ni-Al search screened no candidate, so the suffix is untested");
    const SearchResult C = binary_search("Cu", "Au", o);
    int cscreened = 0;
    for (const auto& c : C.candidates) {
        if (!c.screened) continue;
        ++cscreened;
        CHECK(c.verdict == screen_verdict(c, o.phonons), "Cu-Au %s: verdict '%s' must not be marked", c.label.c_str(), c.verdict.c_str());
    }
    CHECK(!C.known_failure && cscreened > 0, "Cu-Au must not be flagged (and must screen something: %d)", cscreened);
    const LennardJones lj({"Ni", "Al"});
    const SearchResult L = binary_search("Ni", "Al", lj, o);
    CHECK(!L.known_failure && L.potential.rfind("LJ(", 0) == 0, "Ni-Al through the LJ potential must not be flagged");
    for (const auto& c : L.candidates)
        if (c.screened) CHECK(!ends_with(c.verdict, suffix), "Ni-Al through LJ %s: verdict '%s' must not be marked", c.label.c_str(), c.verdict.c_str());

    // 3. report.json and the forge.materials.v0 sidecar: the flag only for the flagged run, the rest of the layout unchanged.
    const std::string dir = make_temp_dir();
    CHECK(!dir.empty(), "cannot make a temporary directory");
    if (dir.empty()) return;
    write_report_json(dir + "/nial.json", R);
    write_report_json(dir + "/cuau.json", C);
    write_report_json(dir + "/nial_lj.json", L);
    check_report(mini_json::parse(slurp(dir + "/nial.json")), *k, "library Ni-Al");
    for (const char* f : {"/cuau.json", "/nial_lj.json"}) {
        const mini_json::Value J = mini_json::parse(slurp(dir + f));
        CHECK(keys(J) == (std::vector<std::string>{"system", "potential", "reference", "hull", "candidates"}), "%s: an unflagged report must not change its keys", f + 1);
    }
    const mini_json::Value S = mini_json::parse(materials_contract_json(R)), SC = mini_json::parse(materials_contract_json(C));
    CHECK(keys(S) == keys(SC), "the sidecar's top-level keys must not depend on the flag");
    const mini_json::Value& comp = S.at("atomforge_computed");
    CHECK(comp.has("known_failure") && comp.at("known_failure").at("id").s == k->id && comp.at("known_failure").at("doc").s == kEamLimitsDoc,
          "the Ni-Al sidecar must carry atomforge_computed.known_failure");
    CHECK(!SC.at("atomforge_computed").has("known_failure"), "the Cu-Au sidecar must not carry known_failure");
    for (const auto& hp : comp.at("hull_phases").a)
        if (hp.has("verdict")) CHECK(ends_with(hp.at("verdict").s, suffix), "sidecar hull phase verdict '%s' lacks the suffix", hp.at("verdict").s.c_str());

    // 4. The CLI.
    if (g_cli.empty()) {
        std::puts("  CLI part skipped: run as `test_eam_limits eam_known_failure <path-to-atomforge>`");
    } else {
        auto search = [&](const char* A, const char* B, const std::string& out, std::vector<std::string> extra) {
            std::vector<std::string> a{"search", A, B, "--quick", "--prototypes", "L1_2", "--no-ss", "--no-mc", "--md-steps", "20", "--out", out};
            a.insert(a.end(), extra.begin(), extra.end());
            return run_cli(a, dir);
        };
        // search Ni Al: the warning comes first on stderr and the reminder last; stdout only gains the marked verdicts.
        auto r = search("Ni", "Al", dir + "/cli_nial", {"--materials"});
        CHECK(r.status == 0, "search Ni Al: exit %d; stderr:\n%s", r.status, r.err.c_str());
        CHECK(r.err.rfind(warning, 0) == 0, "search Ni Al: stderr must start with the known-failure warning; got:\n%s", r.err.c_str());
        CHECK(ends_with(r.err, reminder), "search Ni Al: stderr must end with the reminder; got:\n%s", r.err.c_str());
        CHECK(!contains(r.out, "warning"), "search Ni Al: the warning must not go to stdout:\n%s", r.out.c_str());
        CHECK(contains(r.out, suffix + "\n"), "search Ni Al: the stability screen on stdout must end in '%s':\n%s", suffix.c_str(), r.out.c_str());
        if (r.status == 0) {
            check_report(mini_json::parse(slurp(dir + "/cli_nial/report.json")), *k, "search Ni Al");
            const mini_json::Value M = mini_json::parse(slurp(dir + "/cli_nial/materials-contract-NiAl.json"));
            CHECK(M.path("atomforge_computed.known_failure.id").s == k->id, "search Ni Al --materials: the sidecar must carry the flag");
        }
        // the pair in the other order
        r = search("Al", "Ni", dir + "/cli_alni", {});
        CHECK(r.status == 0 && r.err.rfind(warning, 0) == 0 && ends_with(r.err, reminder), "search Al Ni: exit %d, warning and reminder expected; stderr:\n%s", r.status, r.err.c_str());
        if (r.status == 0) check_report(mini_json::parse(slurp(dir + "/cli_alni/report.json")), *k, "search Al Ni");
        // relax: exactly the warning on stderr; stdout as without it
        for (const auto& args : std::vector<std::vector<std::string>>{{"relax", "B2", "Ni", "Al"}, {"relax", "L1_2", "Al", "Ni"}}) {
            r = run_cli(args, dir);
            CHECK(r.status == 0 && r.err == warning, "%s %s %s %s: exit %d, stderr must be exactly the warning; got:\n%s", args[0].c_str(), args[1].c_str(),
                  args[2].c_str(), args[3].c_str(), r.status, r.err.c_str());
            CHECK(r.out.rfind(args[1], 0) == 0 && contains(r.out, ": E = ") && contains(r.out, "Born-") && !contains(r.out, "warning"),
                  "relax %s %s %s: stdout changed:\n%s", args[1].c_str(), args[2].c_str(), args[3].c_str(), r.out.c_str());
        }
        // Controls: no warning, no marked verdict, no flag.
        r = search("Cu", "Au", dir + "/cli_cuau", {});
        CHECK(r.status == 0 && !contains(r.err, "warning") && !contains(r.out, suffix), "search Cu Au: exit %d, no warning expected; stderr:\n%s", r.status, r.err.c_str());
        if (r.status == 0) CHECK(!mini_json::parse(slurp(dir + "/cli_cuau/report.json")).has("known_failure"), "search Cu Au: report.json must not carry known_failure");
        r = search("Ni", "Al", dir + "/cli_lj", {"--potential", "lj"});
        CHECK(r.status == 0 && !contains(r.err, "warning") && !contains(r.out, suffix), "search Ni Al --potential lj: exit %d, no warning expected; stderr:\n%s", r.status, r.err.c_str());
        if (r.status == 0) CHECK(!mini_json::parse(slurp(dir + "/cli_lj/report.json")).has("known_failure"), "search Ni Al --potential lj: report.json must not carry known_failure");
        for (const auto& args : std::vector<std::vector<std::string>>{{"relax", "A1", "Ni"}, {"relax", "A1", "Al"}, {"relax", "B2", "Ni", "Al", "--potential", "lj"}}) {
            r = run_cli(args, dir);
            CHECK(r.status == 0 && r.err.empty(), "relax %s %s ...: exit %d, nothing on stderr expected; got:\n%s", args[1].c_str(), args[2].c_str(), r.status, r.err.c_str());
        }
        // An argument error exits 1 before anything runs, and before the warning.
        for (const auto& args : std::vector<std::vector<std::string>>{{"search", "Ni", "Al", "--bogus"}, {"search", "Ni", "Al", "--potential", "bogus"},
                                                                       {"relax", "B2", "Ni", "Al", "--bogus"}, {"relax", "ZZ9", "Ni", "Al"}}) {
            r = run_cli(args, dir);
            CHECK(r.status == 1 && !contains(r.err, "warning"), "%s %s %s %s: exit %d, 1 without the warning expected; stderr:\n%s", args[0].c_str(), args[1].c_str(),
                  args[2].c_str(), args[3].c_str(), r.status, r.err.c_str());
        }
    }
    std::error_code ec;
    std::filesystem::remove_all(dir, ec);
}

int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    if (argc > 2) g_cli = argv[2];
    const bool all = !std::strcmp(g, "all");
    bool ran = false;
    auto run = [&](const char* name, void (*fn)()) {
        if (!all && std::strcmp(g, name)) return;
        ran = true;
        try { fn(); } catch (const std::exception& e) { ++g_fail; std::printf("  FAIL %s: exception: %s\n", name, e.what()); }
    };
    run("eam_nial", test_eam_nial);
    run("eam_scope", test_eam_scope);
    run("eam_known_failure", test_eam_known_failure);
    if (!ran) { std::fprintf(stderr, "usage: test_eam_limits [eam_nial|eam_scope|eam_known_failure|all] [path-to-atomforge]\n"); return 2; }
    std::printf("\n%d checks passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
