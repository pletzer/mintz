// Clipping of a k-simplex against a half space.
#pragma once
#include <vector>
#include "vec3.hpp"

namespace mintz {

struct Simplex {
    int dim;
    Vec3 v[4];
};

struct Plane {
    Vec3 n;           // unit normal, pointing inside
    Vec3 p;           // a point of the plane
    bool inclusive;   // keep simplices lying in the plane
};

// generic directions of the symbolic perturbation
inline constexpr Vec3 kPerturb[3] = {{0.5772156649, 0.6180339887, 0.5336},
                                     {-0.7071, 0.4142135624, 0.5724},
                                     {0.3183098862, 0.7320508076, -0.6018}};

// does the infinitesimally shifted plane point lie on the inside?
inline bool tieInside(const Vec3& n) {
    for (const Vec3& d : kPerturb) {
        const double s = dot(n, d);
        if (std::abs(s) > 1e-9) return s > 0;
    }
    return true;
}

namespace detail {

// split until no edge crosses the plane, keep the non negative pieces.
// Replacing one vertex by a point of an edge preserves orientation.
inline void split(const Simplex& s, const double (&d)[4], std::vector<Simplex>& out) {
    int pos = -1, neg = -1;
    for (int i = 0; i <= s.dim; ++i) {
        if (d[i] > 0 && pos < 0) pos = i;
        if (d[i] < 0 && neg < 0) neg = i;
    }
    if (neg < 0) {
        out.push_back(s);
        return;
    }
    if (pos < 0) return;
    const double t = d[pos] / (d[pos] - d[neg]);
    const Vec3 m = s.v[pos] + t * (s.v[neg] - s.v[pos]);
    for (int i : {pos, neg}) {
        Simplex c = s;
        double e[4] = {d[0], d[1], d[2], d[3]};
        c.v[i] = m;
        e[i] = 0;
        split(c, e, out);
    }
}

} // namespace detail

// append to "out" the parts of s on the inside of the plane
inline void clip(const Simplex& s, const Plane& plane, double tol, std::vector<Simplex>& out) {
    double d[4] = {0, 0, 0, 0};
    bool inPlane = true;
    for (int i = 0; i <= s.dim; ++i) {
        d[i] = dot(plane.n, s.v[i] - plane.p);
        if (std::abs(d[i]) <= tol) d[i] = 0;
        else inPlane = false;
    }
    if (inPlane) {
        if (plane.inclusive || tieInside(plane.n)) out.push_back(s);
        return;
    }
    detail::split(s, d, out);
}

} // namespace mintz
