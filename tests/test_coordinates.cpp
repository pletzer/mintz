// Coordinate independence. Fields and targets are defined in rectilinear
// coordinates r. The same problem is solved on a rectilinear grid and in warped
// coordinates x = warp(r), where the mesh has the mapped vertices and the same
// degrees of freedom. A target which is straight in r is curved in x, so it is
// split into pieces whose vertices are mapped. Both results must converge to the
// exact integrals, hence to each other, as the resolution increases.
//
// usage: test_coordinates [largest number of cells per direction, default 16]
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

#include "mintz/Mesh.hpp"
#include "vec3.hpp"

using mintz::cross;
using mintz::dot;
using mintz::operator+;
using mintz::operator-;
using mintz::operator*;
using V = mintz::Vec3;

static const double pi = std::acos(-1.0);

// the fields: value (0-form), F.dr (1-form), flux of G (2-form), density (3-form)
static double phi(const V& r) { return std::sin(2 * r[0] + r[1]) + r[2] * r[2]; }
static V F(const V& r) { return {std::sin(2 * r[1]), r[2] * r[2], r[0] * r[1] + std::cos(2 * r[2])}; }
static V G(const V& r) { return {std::cos(2 * r[1]), r[0] * r[2], std::sin(2 * r[0]) + r[2]}; }
static double rho(const V& r) { return 1 + std::sin(2 * r[0]) * std::cos(2 * r[1]) + r[2] * r[2]; }

static V warp(const V& r) {
    return {r[0] + 0.1 * std::sin(pi * r[1]) * std::sin(pi * r[2]) + 0.05 * r[1],
            r[1] + 0.1 * std::sin(pi * r[0]) - 0.08 * r[2] * r[0],
            r[2] + 0.12 * r[0] * r[1] + 0.05 * std::sin(2 * pi * r[0])};
}
static V identity(const V& r) { return r; }

// 4 point Gauss rule on [0, 1]
static const double gx[4] = {0.0694318442029737, 0.3300094782075719, 0.6699905217924281,
                             0.9305681557970263};
static const double gw[4] = {0.1739274225687269, 0.3260725774312731, 0.3260725774312731,
                             0.1739274225687269};

// integral of the k-form over the parallelepiped-like map (u) -> at(u) of the
// unit cube onto a simplex (collapsed coordinates), with "cells" intervals
static double exactIntegral(const std::vector<V>& s, int cells) {
    const int k = static_cast<int>(s.size()) - 1;
    if (k == 0) return phi(s[0]);
    V e[3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (int i = 0; i < k; ++i) e[i] = s[i + 1] - s[0];
    const int n = 4 * cells;
    auto node = [&](int i) { return (i / 4 + gx[i % 4]) / cells; };
    auto weight = [&](int i) { return gw[i % 4] / cells; };
    double sum = 0;
    for (int i = 0; i < n; ++i) {
        const double a = node(i);
        if (k == 1) {
            sum += weight(i) * dot(F(s[0] + a * e[0]), e[0]);
            continue;
        }
        for (int j = 0; j < n; ++j) {
            const double b = (1 - a) * node(j), wab = weight(i) * weight(j) * (1 - a);
            if (k == 2) {
                sum += wab * dot(G(s[0] + a * e[0] + b * e[1]), cross(e[0], e[1]));
                continue;
            }
            for (int l = 0; l < n; ++l) {
                const double c = (1 - a - b) * node(l);
                sum += wab * weight(l) * (1 - a - b) *
                       rho(s[0] + a * e[0] + b * e[1] + c * e[2]) * dot(e[0], cross(e[1], e[2]));
            }
        }
    }
    return sum;
}

// split a simplex into m^k simplices of the same orientation
static std::vector<std::vector<V>> split(const std::vector<V>& s, int m) {
    const int k = static_cast<int>(s.size()) - 1;
    if (k == 0) return {s};
    // barycentric like coordinates 1 >= x >= y >= z >= 0 of the simplex
    auto at = [&](const std::array<double, 3>& x) {
        V p = s[0] + (x[0] / m) * (s[1] - s[0]);
        if (k > 1) p = p + (x[1] / m) * (s[2] - s[1]);
        if (k > 2) p = p + (x[2] / m) * (s[3] - s[2]);
        return p;
    };
    std::vector<std::vector<V>> out;
    const int perms[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    // Kuhn simplices of the k dimensional cubes which lie in the ordered region
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < (k > 1 ? m : 1); ++j)
            for (int l = 0; l < (k > 2 ? m : 1); ++l)
                for (const auto& p : perms) {
                    // in k < 3 dimensions keep the permutations fixing the unused axes
                    if ((k < 3 && p[2] != 2) || (k < 2 && p[0] != 0)) continue;
                    std::array<std::array<double, 3>, 4> c;
                    c[0] = {double(i), double(j), double(l)};
                    std::array<double, 3> mid = c[0];
                    for (int e = 0; e < k; ++e) {
                        c[e + 1] = c[e];
                        c[e + 1][p[e]] += 1;
                        for (int a = 0; a < 3; ++a) mid[a] += c[e + 1][a];
                    }
                    for (double& a : mid) a /= k + 1;
                    if ((k > 1 && !(mid[0] > mid[1])) || (k > 2 && !(mid[1] > mid[2]))) continue;
                    const bool odd = ((p[0] > p[1]) + (p[0] > p[2]) + (p[1] > p[2])) % 2;
                    if (odd) std::swap(c[k - 1], c[k]);
                    std::vector<V> t;
                    for (int v = 0; v <= k; ++v) t.push_back(at(c[v]));
                    out.push_back(t);
                }
    return out;
}

// a non uniform rectilinear grid of n^3 cells mapped by "map", with the exact
// degrees of freedom of the fields
struct Problem {
    mintz::Mesh mesh;
    std::vector<double> data[4];

    Problem(int n, V (*map)(const V&)) {
        std::vector<V> r;
        std::vector<double> xyz;
        std::vector<std::int64_t> conn;
        auto stretch = [n](int i) { return double(i) / n + 0.08 * std::sin(2 * pi * i / n); };
        for (int k = 0; k <= n; ++k)
            for (int j = 0; j <= n; ++j)
                for (int i = 0; i <= n; ++i) {
                    r.push_back({stretch(i), stretch(j), stretch(k)});
                    const V x = map(r.back());
                    xyz.insert(xyz.end(), x.begin(), x.end());
                }
        auto id = [n](int i, int j, int k) { return std::int64_t(i + (n + 1) * (j + (n + 1) * k)); };
        for (int k = 0; k < n; ++k)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i)
                    for (auto v : {id(i, j, k), id(i + 1, j, k), id(i + 1, j + 1, k), id(i, j + 1, k),
                                   id(i, j, k + 1), id(i + 1, j, k + 1), id(i + 1, j + 1, k + 1),
                                   id(i, j + 1, k + 1)})
                        conn.push_back(v);
        mesh.setPoints(r.size(), xyz.data());
        mesh.setConnectivity(conn.size() / 8, conn.data());
        mesh.setFaceSubdivisions(2);
        mesh.build();

        for (int k = 0; k < 4; ++k) data[k].resize(mesh.numberOf(k));
        for (std::size_t i = 0; i < data[0].size(); ++i) data[0][i] = phi(r[i]);
        for (std::size_t e = 0; e < data[1].size(); ++e) {
            std::int64_t v[2];
            mesh.entityVertices(1, e, v);
            data[1][e] = exactIntegral({r[v[0]], r[v[1]]}, 1);
        }
        // faces and cells are rectangles and boxes in r
        for (std::size_t f = 0; f < data[2].size(); ++f) {
            std::int64_t v[4];
            mesh.entityVertices(2, f, v);
            const V a = r[v[0]], s = r[v[1]] - a, t = r[v[3]] - a;
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    data[2][f] += gw[i] * gw[j] * dot(G(a + gx[i] * s + gx[j] * t), cross(s, t));
        }
        for (std::size_t c = 0; c < data[3].size(); ++c) {
            const V a = r[conn[8 * c]], h = r[conn[8 * c + 6]] - a;
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    for (int l = 0; l < 4; ++l)
                        data[3][c] += gw[i] * gw[j] * gw[l] * h[0] * h[1] * h[2] *
                                      rho({a[0] + gx[i] * h[0], a[1] + gx[j] * h[1],
                                           a[2] + gx[l] * h[2]});
        }
    }

    // sum of the pullbacks onto the pieces
    double integrate(const std::vector<std::vector<V>>& pieces, V (*map)(const V&)) const {
        const int k = static_cast<int>(pieces[0].size()) - 1;
        std::vector<double> v;
        for (const auto& piece : pieces)
            for (const V& r : piece) {
                const V x = map(r);
                v.insert(v.end(), x.begin(), x.end());
            }
        const auto w = mesh.computeWeights(k, pieces.size(), v.data());
        std::vector<double> values(pieces.size());
        w.pullback(data[k].data(), values.data());
        double sum = 0;
        for (double x : values) sum += x;
        return sum;
    }
};

int main(int argc, char** argv) {
    const int largest = argc > 1 ? std::atoi(argv[1]) : 16;
    constexpr int kTargets = 4;
    std::mt19937 gen(11);
    std::uniform_real_distribution<double> u(0.1, 0.9);

    // random, positively oriented targets well inside the domain
    std::vector<std::vector<V>> targets[4];
    std::vector<double> exact[4];
    for (int k = 0; k < 4; ++k)
        while (static_cast<int>(targets[k].size()) < kTargets) {
            std::vector<V> s(k + 1);
            for (V& p : s) p = {u(gen), u(gen), u(gen)};
            if (k == 3) {
                const double det = dot(s[1] - s[0], cross(s[2] - s[0], s[3] - s[0]));
                if (std::abs(det) < 0.02) continue;
                if (det < 0) std::swap(s[2], s[3]);
            }
            targets[k].push_back(s);
            exact[k].push_back(exactIntegral(s, 4));
        }

    double first[4] = {}, last[4] = {};
    int levels = 0;
    std::printf("root mean square differences\n");
    std::printf("  n  k   rectilinear-exact  warped-exact  warped-rectilinear  order\n");
    double previous[4] = {};
    for (int n = 4; n <= largest; n *= 2, ++levels) {
        const Problem rect(n, identity), warped(n, warp);
        for (int k = 0; k < 4; ++k) {
            double er = 0, ew = 0, diff = 0;
            for (int t = 0; t < kTargets; ++t) {
                const double a = rect.integrate({targets[k][t]}, identity);
                const double b = warped.integrate(split(targets[k][t], n / 2), warp);
                er += (a - exact[k][t]) * (a - exact[k][t]);
                ew += (b - exact[k][t]) * (b - exact[k][t]);
                diff += (b - a) * (b - a);
            }
            er = std::sqrt(er / kTargets);
            ew = std::sqrt(ew / kTargets);
            diff = std::sqrt(diff / kTargets);
            std::printf("%3d  %d   %17.2e  %12.2e  %18.2e", n, k, er, ew, diff);
            if (n > 4) std::printf("  %5.2f", std::log2(previous[k] / diff));
            std::printf("\n");
            if (n == 4) first[k] = diff;
            last[k] = previous[k] = diff;
        }
        std::fflush(stdout);
    }

    // at least order 1.5 on average between the coarsest and finest grids
    int failures = 0;
    for (int k = 0; k < 4; ++k) {
        const bool ok = levels > 1 && last[k] < first[k] * std::pow(2.0, -1.5 * (levels - 1));
        if (!ok) ++failures;
        std::printf("%-4s %d-form: warped and rectilinear results converge\n", ok ? "ok" : "FAIL", k);
    }
    return failures ? 1 : 0;
}
