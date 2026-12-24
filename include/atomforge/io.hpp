// atomforge — structure + report output
#pragma once
#include "search.hpp"
#include <cmath>
#include <cstdio>
#include <fstream>
#include <ostream>
#include <stdexcept>
#include <iomanip>

namespace atomforge {

inline void check_write(std::ofstream& f, const std::string& path) {
    f.flush();
    if (!f) throw std::runtime_error("cannot write " + path);
    f.close();
    if (!f) throw std::runtime_error("cannot write " + path);
}


// VASP POSCAR (feed straight into DFT for verification: VASP / Quantum ESPRESSO via ASE / GPAW)
inline void write_poscar(const std::string& path, const Structure& s, const std::vector<std::string>& els) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("cannot write " + path);
    f << s.label << "\n1.0\n" << std::fixed << std::setprecision(10);
    for (int i = 0; i < 3; ++i) f << "  " << s.cell(i, 0) << " " << s.cell(i, 1) << " " << s.cell(i, 2) << "\n";
    std::vector<int> present;
    for (std::size_t e = 0; e < els.size(); ++e) for (int sp : s.species) if (sp == int(e)) { present.push_back(int(e)); break; }
    for (int e : present) f << " " << els[e];
    f << "\n";
    for (int e : present) { int n = 0; for (int sp : s.species) n += (sp == e); f << " " << n; }
    f << "\nDirect\n";
    for (int e : present)
        for (std::size_t i = 0; i < s.size(); ++i)
            if (s.species[i] == e) { Vec3 fr = s.to_frac(s.pos[i]); f << "  " << fr.x << " " << fr.y << " " << fr.z << "\n"; }
    check_write(f, path);
}

// Extended XYZ (opens in OVITO / ASE / VESTA)
inline void write_extxyz(const std::string& path, const Structure& s, const std::vector<std::string>& els, double energy = 0) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("cannot write " + path);
    f << s.size() << "\n" << std::fixed << std::setprecision(8) << "Lattice=\"";
    for (int i = 0; i < 9; ++i) f << s.cell.m[i] << (i < 8 ? " " : "");
    f << "\" Properties=species:S:1:pos:R:3 energy=" << energy << " pbc=\"T T T\" label=\"" << s.label << "\"\n";
    for (std::size_t i = 0; i < s.size(); ++i)
        f << els[s.species[i]] << " " << s.pos[i].x << " " << s.pos[i].y << " " << s.pos[i].z << "\n";
    check_write(f, path);
}

// The body of a JSON string. Quote, backslash and control characters are escaped, and well-formed UTF-8 passes through
// unchanged. A byte that is not part of a well-formed UTF-8 sequence (RFC 3629: no overlong form, no surrogate, nothing
// above U+10FFFF) is written as \ufffd, the replacement character, so the result is valid JSON whatever the bytes are.
// The report and the forge.materials.v0 sidecar both use it.
inline std::string json_escape(const std::string& s) {
    std::string o;
    const std::size_t n = s.size();
    auto byte = [&](std::size_t k) { return static_cast<unsigned>(static_cast<unsigned char>(s[k])); };
    auto in = [&](std::size_t k, unsigned lo, unsigned hi) { return k < n && byte(k) >= lo && byte(k) <= hi; };
    auto cont = [&](std::size_t k) { return in(k, 0x80, 0xBF); };
    for (std::size_t i = 0; i < n;) {
        const unsigned c = byte(i);
        if (c < 0x80) {
            if (c == '"' || c == '\\') { o += '\\'; o += char(c); }
            else if (c == '\n') o += "\\n";
            else if (c == '\t') o += "\\t";
            else if (c < 0x20) { char b[8]; std::snprintf(b, sizeof b, "\\u%04x", c); o += b; }
            else o += char(c);
            ++i;
            continue;
        }
        std::size_t len = 0;   // length of the well-formed sequence that starts at i; 0 if there is none
        if (c >= 0xC2 && c <= 0xDF) len = cont(i + 1) ? 2 : 0;
        else if (c == 0xE0) len = in(i + 1, 0xA0, 0xBF) && cont(i + 2) ? 3 : 0;                       // no overlong form
        else if (c == 0xED) len = in(i + 1, 0x80, 0x9F) && cont(i + 2) ? 3 : 0;                       // no surrogate
        else if (c >= 0xE1 && c <= 0xEF) len = cont(i + 1) && cont(i + 2) ? 3 : 0;
        else if (c == 0xF0) len = in(i + 1, 0x90, 0xBF) && cont(i + 2) && cont(i + 3) ? 4 : 0;        // no overlong form
        else if (c == 0xF4) len = in(i + 1, 0x80, 0x8F) && cont(i + 2) && cont(i + 3) ? 4 : 0;        // not above U+10FFFF
        else if (c >= 0xF1 && c <= 0xF3) len = cont(i + 1) && cont(i + 2) && cont(i + 3) ? 4 : 0;
        if (len) { o.append(s, i, len); i += len; }
        else { o += "\\ufffd"; ++i; }
    }
    return o;
}

namespace detail {
// A number for report.json. JSON has no inf and no nan, so a non-finite value is written as null; a finite one goes
// to the stream as it always did.
struct JsonNumber { double value; };
inline std::ostream& operator<<(std::ostream& o, JsonNumber x) { return std::isfinite(x.value) ? o << x.value : o << "null"; }
} // namespace detail

inline void write_report_json(const std::string& path, const SearchResult& R) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("cannot write " + path);
    auto num = [](double v) { return detail::JsonNumber{v}; };
    // Every string goes through json_escape: an external worker names itself, and element names come from the caller.
    f << std::setprecision(6) << "{\n  \"system\": [\"" << json_escape(R.A) << "\", \"" << json_escape(R.B) << "\"],\n"
      << "  \"potential\": \"" << json_escape(R.potential) << "\",\n";
    if (R.eam_known_failure)
        f << "  \"eam_known_failure\": true,\n";
    f << "  \"reference\": {\"" << json_escape(R.A) << "\": {\"phase\": \"" << json_escape(R.refA) << "\", \"mu\": " << num(R.muA) << "}, \""
      << json_escape(R.B) << "\": {\"phase\": \"" << json_escape(R.refB) << "\", \"mu\": " << num(R.muB) << "}},\n  \"hull\": [";
    for (std::size_t k = 0; k < R.hull.size(); ++k)
        f << (k ? ", " : "") << "{\"x\": " << num(R.hull[k].x) << ", \"ef\": " << num(R.hull[k].ef) << ", \"id\": " << R.hull[k].id << "}";
    f << "],\n  \"candidates\": [\n";
    for (std::size_t k = 0; k < R.candidates.size(); ++k) {
        const auto& c = R.candidates[k];
        f << "    {\"id\": " << c.id << ", \"label\": \"" << json_escape(c.label) << "\", \"source\": \"" << json_escape(c.source)
          << "\", \"parent\": \"" << json_escape(c.parent) << "\", \"natoms\": " << c.relaxed.size() << ", \"x\": " << num(c.x)
          << ", \"e_per_atom\": " << num(c.e_per_atom) << ", \"ef\": " << num(c.ef) << ", \"e_hull\": " << num(c.e_hull)
          << ", \"vol_per_atom\": " << num(c.vol_per_atom) << ", \"converged\": " << (c.converged ? "true" : "false");
        if (c.screened) {
            f << ", \"screen\": {\"verdict\": \"" << json_escape(c.verdict) << "\", \"bulk_GPa\": " << num(c.elastic.bulk_voigt)
              << ", \"shear_GPa\": " << num(c.elastic.shear_voigt) << ", \"min_C_eig_GPa\": " << num(c.elastic.eigen[0])
              << ", \"C11\": " << num(c.elastic.C[0][0]) << ", \"C12\": " << num(c.elastic.C[0][1]) << ", \"C44\": " << num(c.elastic.C[3][3])
              << ", \"md_T\": " << num(c.thermal.T) << ", \"md_rms_disp\": " << num(c.thermal.rms_disp)
              << ", \"dE_quench\": " << num(c.thermal.dE_quench_per_atom) << ", \"max_site_shift\": " << num(c.thermal.max_site_shift);
            if (c.phonons.computed) {
                const auto& P = c.phonons;
                f << ", \"phonons\": {\"supercell\": [" << P.n[0] << ", " << P.n[1] << ", " << P.n[2] << "], \"n_q\": " << P.nq
                  << ", \"min_THz\": " << num(P.min_THz) << ", \"max_THz\": " << num(P.max_THz) << ", \"gamma_acoustic_THz\": " << num(P.gamma_acoustic_THz)
                  << ", \"n_imaginary\": " << P.n_imag << ", \"imag_tol_THz\": " << num(P.imag_tol_THz)
                  << ", \"asr_violation_eV_A2\": " << num(P.asr_violation) << ", \"min_width_A\": " << num(P.min_width)
                  << ", \"assessed\": " << (P.assessed ? "true" : "false")
                  << ", \"dynamically_stable\": " << (P.stable ? "true" : "false") << ", \"evaluations\": " << P.evaluations << "}";
            }
            f << "}";
        }
        f << "}" << (k + 1 < R.candidates.size() ? "," : "") << "\n";
    }
    f << "  ]\n}\n";
    check_write(f, path);
}

} // namespace atomforge
