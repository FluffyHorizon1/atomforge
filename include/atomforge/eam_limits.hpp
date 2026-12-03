// atomforge — documented failures of the built-in EAM (docs/EAM_LIMITATIONS.md)
//
// The Zhou04 EAM runs for any pair of its 17 metals, but for some pairs its alloy energies are known to be qualitatively
// wrong. Such a run is not refused; it is flagged:
//   - binary_search sets SearchResult::known_failure and appends kKnownFailureSuffix to every stability verdict;
//   - write_report_json adds a top-level "known_failure" object, and the forge.materials.v0 sidecar adds one inside
//     "atomforge_computed" (both only for a flagged run, so other output is unchanged);
//   - the CLI prints known_failure_warning() to stderr for `search` and `relax`.
// The flag goes by the potential's name (Potential::name()), so the same pair through another potential, for example
// `--potential external:...` with a DFT or ML worker, is not flagged.
#pragma once
#include <optional>
#include <string>

namespace atomforge {

struct KnownFailure {
    std::string id;          // machine-readable and stable: "zhou04-eam:Ni-Al"
    std::string potential;   // the Potential::name() it applies to: "Zhou04-EAM"
    std::string system;      // the pair in the documented order: "Ni-Al"
    std::string summary;     // one sentence (ASCII)
};

inline constexpr const char* kEamLimitsDoc = "docs/EAM_LIMITATIONS.md";
// Appended to each stability-screen verdict of a flagged run, so "STABLE (...)" still starts the string.
inline constexpr const char* kKnownFailureSuffix = " (EAM known failure; not evidence)";
inline constexpr const char* kKnownFailureUseInstead =
    "--potential external:<worker command> with a DFT or ML worker (docs/EXTERNAL_PROTOCOL.md)";

// The documented failure of `potential` for the pair A-B, if there is one. The pair matches in either order; a single
// element (A == B) never matches: the EAM's elemental metals are not the failure.
inline std::optional<KnownFailure> eam_known_failure(const std::string& potential, const std::string& A, const std::string& B) {
    if (potential != "Zhou04-EAM" || A == B) return std::nullopt;
    if ((A == "Ni" && B == "Al") || (A == "Al" && B == "Ni"))
        return KnownFailure{"zhou04-eam:Ni-Al", "Zhou04-EAM", "Ni-Al",
                            "B2 NiAl, the observed compound, comes out unbound (Ef about +0.07 eV/atom; calorimetry -0.685 eV/atom), "
                            "and the hull is nearly flat, so STABLE verdicts for Ni-Al are artefacts, not predictions."};
    return std::nullopt;
}

// What the CLI prints to stderr before a flagged `search` or `relax` runs: three lines, each starting "warning: ".
inline std::string known_failure_warning(const KnownFailure& k) {
    return "warning: " + k.system + " is a known failure of the built-in EAM (" + k.potential + "); see " + kEamLimitsDoc + ".\n" +
           "warning: " + k.summary + "\n" +
           "warning: " + k.system + " energies and verdicts from this potential are not evidence; for " + k.system + " use " +
           kKnownFailureUseInstead + ".\n";
}

// One line for the end of a flagged `search`, after the results table (the warning above has scrolled away by then).
inline std::string known_failure_reminder(const KnownFailure& k) {
    return "warning: " + k.system + " with " + k.potential + " is a known failure: the verdicts above are not evidence (" +
           kEamLimitsDoc + ").\n";
}

} // namespace atomforge
