// Conventions of the reference hexahedron and the trilinear map.
#pragma once
#include "vec3.hpp"

namespace mintz {

// reference coordinates of the VTK_HEXAHEDRON nodes
inline constexpr int kNode[8][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                                    {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};

// local edges, oriented along the increasing reference coordinate
inline constexpr int kEdge[12][2] = {{0, 1}, {1, 2}, {3, 2}, {0, 3}, {4, 5}, {5, 6},
                                     {7, 6}, {4, 7}, {0, 4}, {1, 5}, {3, 7}, {2, 6}};

// local faces x-, x+, y-, y+, z-, z+; cycles are oriented with the +xi, +eta, +zeta normal
inline constexpr int kFace[6][4] = {{0, 3, 7, 4}, {1, 2, 6, 5}, {0, 4, 5, 1},
                                    {3, 7, 6, 2}, {0, 1, 2, 3}, {4, 5, 6, 7}};

// 1d linear basis function attached to end "side" (0 or 1)
inline double lin(int side, double x) { return side ? x : 1.0 - x; }

struct Jacobian {
    Vec3 x;                  // position
    Vec3 col[3];             // dx/dxi_a
};

inline Jacobian evaluateMap(const Vec3 (&nodes)[8], const Vec3& xi) {
    Jacobian j{{0, 0, 0}, {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}};
    for (int v = 0; v < 8; ++v) {
        double f[3], df[3];
        for (int a = 0; a < 3; ++a) {
            f[a] = lin(kNode[v][a], xi[a]);
            df[a] = kNode[v][a] ? 1.0 : -1.0;
        }
        j.x = j.x + (f[0] * f[1] * f[2]) * nodes[v];
        j.col[0] = j.col[0] + (df[0] * f[1] * f[2]) * nodes[v];
        j.col[1] = j.col[1] + (f[0] * df[1] * f[2]) * nodes[v];
        j.col[2] = j.col[2] + (f[0] * f[1] * df[2]) * nodes[v];
    }
    return j;
}

inline double determinant(const Jacobian& j) { return dot(j.col[0], cross(j.col[1], j.col[2])); }

// rows of the inverse Jacobian, i.e. grad xi_a
inline void inverseRows(const Jacobian& j, Vec3 (&rows)[3]) {
    const double inv = 1.0 / determinant(j);
    rows[0] = inv * cross(j.col[1], j.col[2]);
    rows[1] = inv * cross(j.col[2], j.col[0]);
    rows[2] = inv * cross(j.col[0], j.col[1]);
}

} // namespace mintz
