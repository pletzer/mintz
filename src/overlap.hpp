// Does a simplex overlap an axis aligned box? (separating axis theorem)
#pragma once
#include <algorithm>
#include <cmath>
#include <vector>

#include "bvh.hpp"
#include "clip.hpp"

namespace mintz {

class SimplexShape {
public:
    // "margin" is the distance below which a simplex and a box still overlap
    SimplexShape(const Simplex& s, double margin) : margin_(margin) {
        for (int i = 0; i <= s.dim; ++i) box_.add(s.v[i]);
        // the box axes are covered by the bounding box test; the others are
        // the face normals and the cross products of edges with the box axes
        for (int i = 0; i <= s.dim; ++i)
            for (int j = i + 1; j <= s.dim; ++j) {
                const Vec3 e = s.v[j] - s.v[i];
                add(s, {0, e[2], -e[1]});
                add(s, {-e[2], 0, e[0]});
                add(s, {e[1], -e[0], 0});
                for (int k = j + 1; k <= s.dim; ++k) add(s, cross(e, s.v[k] - s.v[i]));
            }
    }

    // false only if the two are certainly more than the margin apart
    bool overlaps(const Box& b) const {
        if (!box_.overlaps(b, margin_)) return false;
        const Vec3 centre = 0.5 * (b.lo + b.hi), half = 0.5 * (b.hi - b.lo);
        for (const Axis& a : axes_) {
            const double c = dot(a.n, centre);
            const double r = std::abs(a.n[0]) * (half[0] + margin_) +
                             std::abs(a.n[1]) * (half[1] + margin_) +
                             std::abs(a.n[2]) * (half[2] + margin_);
            if (a.lo > c + r || a.hi < c - r) return false;
        }
        return true;
    }

private:
    struct Axis {
        Vec3 n;
        double lo, hi;  // extent of the simplex along n
    };

    void add(const Simplex& s, const Vec3& n) {
        if (n[0] == 0 && n[1] == 0 && n[2] == 0) return;
        Axis a{n, dot(n, s.v[0]), dot(n, s.v[0])};
        for (int i = 1; i <= s.dim; ++i) {
            a.lo = std::min(a.lo, dot(n, s.v[i]));
            a.hi = std::max(a.hi, dot(n, s.v[i]));
        }
        axes_.push_back(a);
    }

    Box box_;
    double margin_;
    std::vector<Axis> axes_;
};

} // namespace mintz
