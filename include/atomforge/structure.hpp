// atomforge — periodic atomic structure + neighbour list (header-only, C++17)
#pragma once
#include "math.hpp"
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#include <cmath>

namespace atomforge {

struct Structure {
    Mat3 cell;                    // rows = lattice vectors (Angstrom)
    std::vector<Vec3> pos;        // Cartesian positions (Angstrom)
    std::vector<int> species;     // index into the potential's element list
    std::string label;            // e.g. "L1_2", "fcc", "mc-ordered"

    std::size_t size() const { return pos.size(); }
    double volume() const { return std::abs(det(cell)); }
    // True if every cell entry and every coordinate is a finite number.
    bool finite() const {
        for (int k = 0; k < 9; ++k) if (!std::isfinite(cell.m[k])) return false;
        for (const Vec3& r : pos) if (!std::isfinite(r.x) || !std::isfinite(r.y) || !std::isfinite(r.z)) return false;
        return true;
    }

    Vec3 to_frac(const Vec3& r) const { return transpose(inverse(cell)) * r; }
    Vec3 to_cart(const Vec3& f) const { return transpose(cell) * f; }

    void add_frac(const Vec3& f, int sp) { pos.push_back(to_cart(f)); species.push_back(sp); }

    void wrap() {
        const Mat3 inv_t = transpose(inverse(cell));
        const Mat3 cell_t = transpose(cell);
        for (auto& r : pos) {
            Vec3 f = inv_t * r;
            for (int k = 0; k < 3; ++k) f[k] -= std::floor(f[k]);
            r = cell_t * f;
        }
    }

    // Apply a deformation F (r -> F r) to cell and positions.
    void deform(const Mat3& F) {
        cell = transpose(F * transpose(cell));
        for (auto& r : pos) r = F * r;
    }

    Structure supercell(int n1, int n2, int n3) const {
        Structure s;
        s.label = label;
        s.cell = Mat3::rows(cell.row(0) * n1, cell.row(1) * n2, cell.row(2) * n3);
        for (int a = 0; a < n1; ++a) for (int b = 0; b < n2; ++b) for (int c = 0; c < n3; ++c) {
            const Vec3 shift = cell.row(0) * a + cell.row(1) * b + cell.row(2) * c;
            for (std::size_t i = 0; i < size(); ++i) { s.pos.push_back(pos[i] + shift); s.species.push_back(species[i]); }
        }
        return s;
    }

    std::map<int, int> composition() const {
        std::map<int, int> c; for (int s : species) ++c[s]; return c;
    }
    double fraction(int sp) const {
        int n = 0; for (int s : species) n += (s == sp); return size() ? double(n) / size() : 0.0;
    }
};

// Perpendicular widths of the cell (distance between opposite faces).
inline Vec3 face_widths(const Mat3& cell) {
    const Vec3 a = cell.row(0), b = cell.row(1), c = cell.row(2);
    const double V = std::abs(dot(a, cross(b, c)));
    return {V / norm(cross(b, c)), V / norm(cross(c, a)), V / norm(cross(a, b))};
}

// Half neighbour list (each pair once) over all periodic images within rc.
// Brute force O(N^2 * images): fine for the cell sizes used in structure search (<~1000 atoms).
// Positions need not be wrapped: the image range grows with how far atoms lie outside the home cell (cost grows with it, so
// long simulations should still wrap; run_md does).
// build() throws std::runtime_error for a cell, a position or a cutoff that is not finite. With such a cell the loops would
// find no pair, and the energy of no pairs is 0; with one such position they would leave out that atom, and the energy
// would be that of the others. It also throws for a cell without a volume or too large to compute its face widths, and for
// a cutoff that reaches 1e9 images of the cell or more along a lattice vector: the loops count them in an int. A list that
// refuses a structure stays as it was.
struct NeighborList {
    struct Pair { int i, j; Vec3 shift; };   // r_ij = pos[j] + shift - pos[i]
    std::vector<Pair> pairs;
    double cutoff{0}, skin{0};
    std::vector<Vec3> ref_pos;
    Mat3 ref_cell;

    void build(const Structure& s, double rc, double skin_ = 0.3) {
        if (!std::isfinite(rc) || !std::isfinite(skin_)) throw std::runtime_error("neighbour list: the cutoff is not finite");
        if (!s.finite()) throw std::runtime_error("neighbour list: the cell or a position is not finite");
        const double rl = rc + skin_, rl2 = rl * rl;
        const Vec3 w = face_widths(s.cell);
        // Image range. A pair (i, j) with image shift a (in cells) has fractional separation f_j - f_i + a along each axis, and
        // it can only lie within rl if |f_j - f_i + a| < rl / w. For atoms inside the home cell |f_j - f_i| < 1, which gives
        // ceil(rl / w) images. Atoms outside the cell (unwrapped MD, shifted images) have a larger spread, so widen the range by
        // the actual spread of the fractional coordinates. For positions inside one cell (spread < 1) floor(rl / w + spread)
        // <= ceil(rl / w), so the range, the pairs found, and their order are identical to before.
        const Mat3 inv_t = transpose(inverse(s.cell));
        if (!(w.x > 0) || !(w.y > 0) || !(w.z > 0)) throw std::runtime_error("neighbour list: the cell is too large to compute with");   // the square of a face area overflows
        double fmin[3] = {0, 0, 0}, fmax[3] = {0, 0, 0};
        for (std::size_t i = 0; i < s.size(); ++i) {
            const Vec3 f = inv_t * s.pos[i];
            for (int k = 0; k < 3; ++k) {
                if (i == 0 || f[k] < fmin[k]) fmin[k] = f[k];
                if (i == 0 || f[k] > fmax[k]) fmax[k] = f[k];
            }
        }
        auto nimg = [&](double width, int k) {
            const double x = rl / width, spread = fmax[k] - fmin[k];
            if (!(std::abs(x + spread) < 1e9)) throw std::runtime_error("neighbour list: the cutoff reaches more periodic images of the cell than can be counted");
            return std::max(int(std::ceil(x)), int(std::floor(x + spread)));
        };
        const int n0 = nimg(w.x, 0), n1 = nimg(w.y, 1), n2 = nimg(w.z, 2);
        // The list changes only now that nothing is refused any more. Until it is complete it belongs to no structure.
        cutoff = rc; skin = skin_;
        pairs.clear(); ref_pos.clear();
        const int N = int(s.size());
        for (int a = -n0; a <= n0; ++a) for (int b = -n1; b <= n1; ++b) for (int c = -n2; c <= n2; ++c) {
            const Vec3 shift = s.cell.row(0) * a + s.cell.row(1) * b + s.cell.row(2) * c;
            const bool zero = (a == 0 && b == 0 && c == 0);
            for (int i = 0; i < N; ++i) for (int j = (zero ? i + 1 : i); j < N; ++j) {
                // For i==j with nonzero shift, count only one of (shift, -shift).
                if (i == j && !(a > 0 || (a == 0 && (b > 0 || (b == 0 && c > 0))))) continue;
                const Vec3 d = s.pos[j] + shift - s.pos[i];
                if (dot(d, d) < rl2) pairs.push_back({i, j, shift});
            }
        }
        ref_pos = s.pos; ref_cell = s.cell;
    }

    // True if atoms moved / cell changed enough that the list may be stale. A cell entry or a position that is not a number
    // always asks for a rebuild, which build() then refuses: a comparison with NaN is false, and the stale list would be kept.
    bool needs_rebuild(const Structure& s) const {
        if (ref_pos.size() != s.size()) return true;
        for (int k = 0; k < 9; ++k) if (!(std::abs(ref_cell.m[k] - s.cell.m[k]) <= 1e-9)) return true;
        double mx = 0;
        for (std::size_t i = 0; i < s.size(); ++i) {
            const Vec3 d = s.pos[i] - ref_pos[i];
            if (std::isnan(dot(d, d))) return true;
            mx = std::max(mx, dot(d, d));
        }
        return std::sqrt(mx) > 0.5 * skin;
    }
};

} // namespace atomforge
