// Accuracy tests of the pullback.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include <vector>

#include "mintz/Mesh.hpp"
#include "vec3.hpp"

// Vec3 is a std::array, so argument dependent lookup does not find these
using mintz::cross;
using mintz::dot;
using mintz::operator-;
using mintz::Layout;
using mintz::Mesh;
using V = mintz::Vec3;

static int failures = 0;

static void check(const char* name, double error, double tol) {
    const bool ok = error <= tol;
    if (!ok) ++failures;
    std::printf("%-4s %-52s error %.2e (tol %.1e)\n", ok ? "ok" : "FAIL", name, error, tol);
}

struct Grid {
    std::vector<double> xyz;
    std::vector<std::int64_t> conn;
    Mesh mesh;
    V point(std::int64_t i) const { return {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]}; }
};

// n^3 cells on the unit cube, nodes moved by "map". If "scramble" is set, cells
// are rotated so that their reference axes differ from one another.
static Grid makeGrid(int n, const std::function<V(V)>& map, bool scramble, int faceSub = 4,
                     int order = 6) {
    Grid g;
    for (int k = 0; k <= n; ++k)
        for (int j = 0; j <= n; ++j)
            for (int i = 0; i <= n; ++i) {
                const V p = map({double(i) / n, double(j) / n, double(k) / n});
                g.xyz.insert(g.xyz.end(), p.begin(), p.end());
            }
    auto id = [n](int i, int j, int k) { return std::int64_t(i + (n + 1) * (j + (n + 1) * k)); };
    // rotations about z and about the body diagonal, in VTK node numbering
    const int rotz[8] = {1, 2, 3, 0, 5, 6, 7, 4};
    const int rot3[8] = {0, 3, 7, 4, 1, 2, 6, 5};
    int count = 0;
    for (int k = 0; k < n; ++k)
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i, ++count) {
                std::array<std::int64_t, 8> c = {
                    id(i, j, k),     id(i + 1, j, k),     id(i + 1, j + 1, k),     id(i, j + 1, k),
                    id(i, j, k + 1), id(i + 1, j, k + 1), id(i + 1, j + 1, k + 1), id(i, j + 1, k + 1)};
                auto apply = [&c](const int (&perm)[8]) {
                    const auto old = c;
                    for (int v = 0; v < 8; ++v) c[v] = old[perm[v]];
                };
                if (scramble) {
                    for (int r = 0; r < count % 4; ++r) apply(rotz);
                    for (int r = 0; r < count % 3; ++r) apply(rot3);
                }
                g.conn.insert(g.conn.end(), c.begin(), c.end());
            }
    g.mesh.setPoints(g.xyz.size() / 3, g.xyz.data());
    g.mesh.setConnectivity(g.conn.size() / 8, g.conn.data());
    g.mesh.setFaceSubdivisions(faceSub);
    g.mesh.setQuadratureOrder(order);
    g.mesh.build();
    return g;
}

static double integrate(const Grid& g, int k, const std::vector<V>& s, const std::vector<double>& data,
                        double* coverage = nullptr, Layout layout = Layout::Unique) {
    std::vector<double> v;
    for (const V& p : s) v.insert(v.end(), p.begin(), p.end());
    const auto w = g.mesh.computeWeights(k, 1, v.data(), layout);
    double result = 0;
    w.pullback(data.data(), &result);
    if (coverage) *coverage = w.coverage[0];
    return result;
}

// gradient of a potential as edge data: exact DOFs of d(phi)
static std::vector<double> gradientData(const Grid& g, const std::function<double(V)>& phi) {
    std::vector<double> d(g.mesh.numberOf(1));
    for (std::size_t e = 0; e < d.size(); ++e) {
        std::int64_t v[2];
        g.mesh.entityVertices(1, e, v);
        d[e] = phi(g.point(v[1])) - phi(g.point(v[0]));
    }
    return d;
}

// exterior derivative on the mesh: circulation of edge data around each face
static std::vector<double> curlData(const Grid& g, const std::vector<double>& edge) {
    std::vector<std::vector<std::int64_t>> ev(g.mesh.numberOf(1), std::vector<std::int64_t>(2));
    for (std::size_t e = 0; e < ev.size(); ++e) g.mesh.entityVertices(1, e, ev[e].data());
    std::vector<double> d(g.mesh.numberOf(2), 0.0);
    for (std::size_t f = 0; f < d.size(); ++f) {
        std::int64_t v[4];
        g.mesh.entityVertices(2, f, v);
        for (int i = 0; i < 4; ++i) {
            const std::int64_t a = v[i], b = v[(i + 1) % 4];
            for (std::size_t e = 0; e < ev.size(); ++e) {
                if (ev[e][0] == a && ev[e][1] == b) d[f] += edge[e];
                if (ev[e][0] == b && ev[e][1] == a) d[f] -= edge[e];
            }
        }
    }
    return d;
}

// divergence of face data: outward flux of each cell (positive volume orientation)
static std::vector<double> divData(const Grid& g, const std::vector<double>& face) {
    std::vector<double> d(g.mesh.numberOf(3), 0.0);
    for (std::size_t c = 0; c < d.size(); ++c) {
        std::int64_t ids[6];
        int signs[6];
        g.mesh.cellDofs(2, c, ids, signs);
        // local faces have +xi normals: outward is - for faces 0, 2, 4
        for (int f = 0; f < 6; ++f) d[c] += (f % 2 ? 1 : -1) * signs[f] * face[ids[f]];
    }
    return d;
}

// max errors of the three Stokes theorems on random simplices inside the mesh
static void stokes(const Grid& g, const std::function<V(V)>& map, double (&err)[3], int trials) {
    std::mt19937 gen(1234);
    std::uniform_real_distribution<double> u(-1, 1), inside(0.15, 0.85);
    std::vector<double> edge(g.mesh.numberOf(1)), face(g.mesh.numberOf(2));
    for (double& x : edge) x = u(gen);
    for (double& x : face) x = u(gen);
    const auto curl = curlData(g, edge);
    const auto div = divData(g, face);
    std::vector<double> nodal(g.mesh.numberOf(0));
    for (double& x : nodal) x = u(gen);
    std::vector<double> grad(edge.size());
    for (std::size_t e = 0; e < grad.size(); ++e) {
        std::int64_t v[2];
        g.mesh.entityVertices(1, e, v);
        grad[e] = nodal[v[1]] - nodal[v[0]];
    }
    err[0] = err[1] = err[2] = 0;
    for (int t = 0; t < trials; ++t) {
        V p[4];
        for (V& q : p) q = map({inside(gen), inside(gen), inside(gen)});
        const double line = integrate(g, 1, {p[0], p[1]}, grad);
        err[0] = std::max(err[0], std::abs(line - integrate(g, 0, {p[1]}, nodal) +
                                           integrate(g, 0, {p[0]}, nodal)));
        const double circ = integrate(g, 1, {p[0], p[1]}, edge) + integrate(g, 1, {p[1], p[2]}, edge) +
                            integrate(g, 1, {p[2], p[0]}, edge);
        err[1] = std::max(err[1], std::abs(circ - integrate(g, 2, {p[0], p[1], p[2]}, curl)));
        const double flux = integrate(g, 2, {p[1], p[2], p[3]}, face) -
                            integrate(g, 2, {p[0], p[2], p[3]}, face) +
                            integrate(g, 2, {p[0], p[1], p[3]}, face) -
                            integrate(g, 2, {p[0], p[1], p[2]}, face);
        err[2] = std::max(err[2], std::abs(flux - integrate(g, 3, {p[0], p[1], p[2], p[3]}, div)));
    }
}

// Stokes' theorems for simplices whose vertices lie on the faces, edges and
// corners of a mesh of n^3 cells with planar faces, the image of the unit cube
// under "map" (which must map planes to planes). The domain is convex, so that
// every simplex must be fully covered, also on the boundary.
static void stokesOnSkeleton(const char* meshName, const Grid& g, int n,
                             const std::function<V(V)>& map, double tol) {
    std::mt19937 gen(2024);
    std::uniform_real_distribution<double> u(-1, 1), any(0, 1);
    std::uniform_int_distribution<int> grid(0, n), axis(0, 2);
    std::vector<double> nodal(g.mesh.numberOf(0)), edge(g.mesh.numberOf(1)),
        face(g.mesh.numberOf(2));
    for (std::vector<double>* d : {&nodal, &edge, &face})
        for (double& x : *d) x = u(gen);
    const auto curl = curlData(g, edge);
    const auto div = divData(g, face);
    std::vector<double> grad(edge.size());
    for (std::size_t e = 0; e < grad.size(); ++e) {
        std::int64_t v[2];
        g.mesh.entityVertices(1, e, v);
        grad[e] = nodal[v[1]] - nodal[v[0]];
    }

    // every mesh vertex and every segment between two of them is covered once
    {
        const std::int64_t np = g.mesh.numberOf(0);
        double worst = 0;
        for (std::int64_t i = 0; i < np; ++i)
            for (std::int64_t j = 0; j < np; ++j) {
                double cov = 0;
                if (i == j)
                    integrate(g, 0, {g.point(i)}, nodal, &cov);
                else
                    integrate(g, 1, {g.point(i), g.point(j)}, edge, &cov);
                worst = std::max(worst, std::abs(cov - 1));
            }
        char name[100];
        std::snprintf(name, sizeof(name), "coverage, all vertices and segments, %s", meshName);
        check(name, worst, tol);
    }

    const char* kinds[4] = {"in a face", "along an edge", "corner to corner", "mixed"};
    for (int kind = 0; kind < 4; ++kind) {
        double err[3] = {0, 0, 0}, worstCoverage = 0;
        // integral, checking the coverage of simplices that are not singular
        auto eval = [&](const std::vector<V>& s, const std::vector<double>& data) {
            const int k = static_cast<int>(s.size()) - 1;
            double cov = 0;
            const double value = integrate(g, k, s, data, &cov);
            bool regular = true;
            if (k > 0) {
                const V a = s[1] - s[0];
                double size = std::sqrt(dot(a, a));
                if (k == 2) {
                    const V area = cross(a, s[2] - s[0]);
                    size = std::sqrt(dot(area, area));
                }
                if (k == 3) size = std::abs(dot(a, cross(s[2] - s[0], s[3] - s[0])));
                regular = size > 1e-6;
            }
            if (regular) worstCoverage = std::max(worstCoverage, std::abs(cov - 1));
            return value;
        };
        for (int trial = 0; trial < 60; ++trial) {
            // the plane or line shared by the constrained vertices
            const int a0 = axis(gen), a1 = (a0 + 1) % 3;
            const double v0 = double(grid(gen)) / n, v1 = double(grid(gen)) / n;
            // the i-th vertex of a k-simplex
            auto point = [&](int k, int i) {
                V p{any(gen), any(gen), any(gen)};
                if (kind == 0 && (k < 3 || i < 3)) p[a0] = v0;
                if (kind == 1 && (i < 2 || k == 1)) p[a0] = v0, p[a1] = v1;
                for (int a = 0; a < 3; ++a) {
                    if (kind == 2 || (kind == 3 && any(gen) < 0.5)) p[a] = double(grid(gen)) / n;
                }
                return map(p);
            };

            const V a = point(1, 0), b = point(1, 1);
            err[0] = std::max(err[0], std::abs(eval({a, b}, grad) - eval({b}, nodal) +
                                               eval({a}, nodal)));

            V p[4];
            for (int i = 0; i < 3; ++i) p[i] = point(2, i);
            const double circulation = eval({p[0], p[1]}, edge) + eval({p[1], p[2]}, edge) +
                                       eval({p[2], p[0]}, edge);
            err[1] = std::max(err[1], std::abs(circulation - eval({p[0], p[1], p[2]}, curl)));

            for (int i = 0; i < 4; ++i) p[i] = point(3, i);
            const double flux = eval({p[1], p[2], p[3]}, face) - eval({p[0], p[2], p[3]}, face) +
                                eval({p[0], p[1], p[3]}, face) - eval({p[0], p[1], p[2]}, face);
            err[2] = std::max(err[2], std::abs(flux - eval({p[0], p[1], p[2], p[3]}, div)));
        }
        char name[100];
        for (int k = 1; k <= 3; ++k) {
            std::snprintf(name, sizeof(name), "Stokes %d, %s, %s", k, kinds[kind], meshName);
            check(name, err[k - 1], tol);
        }
        std::snprintf(name, sizeof(name), "coverage, %s, %s", kinds[kind], meshName);
        check(name, worstCoverage, tol);
    }
}

int main() {
    const auto identity = [](V p) { return p; };
    const auto affine = [](V p) {
        return V{2 * p[0] + 0.3 * p[1], p[1] + 0.2 * p[2], 1.5 * p[2] + 0.1 * p[0]};
    };
    // projective: non parallelepiped cells with planar faces
    const auto projective = [](V p) {
        const double w = 1 + 0.2 * p[0] + 0.1 * p[1] + 0.15 * p[2];
        return V{p[0] / w, p[1] / w, p[2] / w};
    };
    // non planar faces
    const auto warped = [](V p) {
        const double s = 0.15 * std::sin(3 * p[0]) * std::sin(3 * p[1]) * std::sin(3 * p[2]);
        return V{p[0] + s, p[1] - s + 0.1 * p[0] * p[2], p[2] + 0.5 * s};
    };

    {   // constant forms are reproduced on affine cells
        const Grid g = makeGrid(3, affine, true);
        const V c{0.7, -1.3, 0.4};
        const auto edge = gradientData(g, [&](V x) { return dot(c, x); });
        std::vector<double> face(g.mesh.numberOf(2)), cell(g.mesh.numberOf(3));
        for (std::size_t f = 0; f < face.size(); ++f) {
            std::int64_t v[4];
            g.mesh.entityVertices(2, f, v);
            const V d1 = g.point(v[2]) - g.point(v[0]);
            const V d2 = g.point(v[3]) - g.point(v[1]);
            face[f] = 0.5 * dot(c, cross(d1, d2));
        }
        const double det = 2 * (1 * 1.5) + 0.3 * (0.2 * 0.1);
        for (double& x : cell) x = det / 27;
        const V p[4] = {affine({0.1, 0.2, 0.15}), affine({0.9, 0.35, 0.3}),
                        affine({0.3, 0.85, 0.4}), affine({0.5, 0.45, 0.95})};
        const V a = p[1] - p[0], b = p[2] - p[0], d = p[3] - p[0];
        check("constant 1-form", std::abs(integrate(g, 1, {p[0], p[1]}, edge) - dot(c, a)), 1e-12);
        check("constant 2-form",
              std::abs(integrate(g, 2, {p[0], p[1], p[2]}, face) - 0.5 * dot(c, cross(a, b))), 1e-12);
        double cov = 0;
        const double vol = integrate(g, 3, {p[0], p[1], p[2], p[3]}, cell, &cov);
        check("constant 3-form", std::abs(vol - dot(a, cross(b, d)) / 6), 1e-12);
        check("coverage of an interior tetrahedron", std::abs(cov - 1), 1e-12);
    }

    {   // simplices lying on faces, edges and the domain boundary: counted once
        const Grid g = makeGrid(2, identity, true);
        const auto edge = gradientData(g, [](V x) { return x[0] + 2 * x[1] + 3 * x[2]; });
        double cov = 0, worstValue = 0, worstCov = 0;
        const std::vector<std::vector<V>> lines = {
            {{0, 0.5, 0.5}, {1, 0.5, 0.5}},       // shared by four cells
            {{0, 0, 0}, {1, 0, 0}},               // domain edge
            {{0, 0.5, 0}, {1, 0.5, 0}},           // boundary face, between two cells
            {{0.5, 0.5, 0}, {0.5, 0.5, 1}},       // interior grid line
            {{0, 0, 0}, {1, 1, 1}},               // through the grid's centre
            {{0.25, 0, 0.5}, {0.25, 1, 0.5}}};    // in an interior face
        for (const auto& l : lines) {
            const double exact = (l[1][0] - l[0][0]) + 2 * (l[1][1] - l[0][1]) + 3 * (l[1][2] - l[0][2]);
            worstValue = std::max(worstValue, std::abs(integrate(g, 1, l, edge, &cov) - exact));
            worstCov = std::max(worstCov, std::abs(cov - 1));
        }
        check("lines on faces and edges: value", worstValue, 1e-12);
        check("lines on faces and edges: coverage", worstCov, 1e-12);

        std::vector<double> nodal(g.mesh.numberOf(0), 1.0);
        worstValue = 0;
        for (const V p : {V{0, 0, 0}, V{1, 1, 1}, V{0.5, 0.5, 0.5}, V{0.5, 0, 0.5}, V{0.5, 0.5, 0}})
            worstValue = std::max(worstValue, std::abs(integrate(g, 0, {p}, nodal) - 1));
        check("points on corners, edges and faces", worstValue, 1e-12);

        for (double z : {0.0, 0.5, 1.0}) {
            std::vector<double> face(g.mesh.numberOf(2), 0.0);
            for (std::size_t f = 0; f < face.size(); ++f) {
                std::int64_t v[4];
                g.mesh.entityVertices(2, f, v);
                const V d1 = g.point(v[2]) - g.point(v[0]);
                const V d2 = g.point(v[3]) - g.point(v[1]);
                face[f] = 0.5 * cross(d1, d2)[2];  // the 2-form dx^dy
            }
            const double flux = integrate(g, 2, {{0, 0, z}, {1, 0, z}, {0, 1, z}}, face, &cov);
            check("triangle in a face plane: value", std::abs(flux - 0.5), 1e-12);
            check("triangle in a face plane: coverage", std::abs(cov - 1), 1e-12);
        }

        integrate(g, 1, {{-0.5, 0.3, 0.3}, {0.5, 0.3, 0.3}}, edge, &cov);
        check("half outside line: coverage", std::abs(cov - 0.5), 1e-12);
        integrate(g, 0, {{2, 2, 2}}, nodal, &cov);
        check("outside point: coverage", cov, 0);
    }

    {   // the two layouts agree
        const Grid g = makeGrid(2, projective, true);
        std::mt19937 gen(7);
        std::uniform_real_distribution<double> u(-1, 1);
        const std::vector<V> s = {projective({0.1, 0.2, 0.3}), projective({0.8, 0.7, 0.2}),
                                  projective({0.3, 0.9, 0.8}), projective({0.6, 0.1, 0.9})};
        double worst = 0;
        for (int k = 0; k < 4; ++k) {
            std::vector<double> unique(g.mesh.numberOfDofs(k, Layout::Unique));
            for (double& x : unique) x = u(gen);
            std::vector<double> local(g.mesh.numberOfDofs(k, Layout::CellByCell));
            const int n = Mesh::dofsPerCell(k);
            for (std::int64_t c = 0; c < g.mesh.numberOf(3); ++c) {
                std::int64_t ids[12];
                int signs[12];
                g.mesh.cellDofs(k, c, ids, signs);
                for (int i = 0; i < n; ++i) local[c * n + i] = signs[i] * unique[ids[i]];
            }
            const std::vector<V> t(s.begin(), s.begin() + k + 1);
            worst = std::max(worst, std::abs(integrate(g, k, t, unique) -
                                             integrate(g, k, t, local, nullptr, Layout::CellByCell)));
        }
        check("unique and cell-by-cell layouts agree", worst, 1e-12);
    }

    {   // a collection gives the same numbers as one simplex at a time
        const Grid g = makeGrid(2, projective, true);
        const auto edge = gradientData(g, [](V x) { return x[0] * x[1] + x[2]; });
        const std::vector<V> pts = {projective({0.1, 0.2, 0.3}), projective({0.8, 0.7, 0.2}),
                                    projective({0.3, 0.9, 0.8}), projective({0.3, 0.9, 0.8})};
        std::vector<double> v;  // the second segment is degenerate
        for (const V& q : pts) v.insert(v.end(), q.begin(), q.end());
        const auto w = g.mesh.computeWeights(1, 2, v.data());
        double both[2];
        w.pullback(edge.data(), both);
        check("collection: first segment",
              std::abs(both[0] - integrate(g, 1, {pts[0], pts[1]}, edge)), 0);
        check("collection: degenerate segment", std::abs(both[1]) + w.coverage[1], 0);
    }

    {   // singular simplices have no weights, thin but regular ones do
        const Grid g = makeGrid(2, identity, true);
        auto entries = [&g](int k, const std::vector<V>& s) {
            std::vector<double> v;
            for (const V& p : s) v.insert(v.end(), p.begin(), p.end());
            return double(g.mesh.computeWeights(k, 1, v.data()).ids.size());
        };
        // points on a line or in a plane, up to rounding
        const V a{0.1, 0.2, 0.3}, u{0.7, 0.3, 0.1}, w{0.1, 0.6, 0.5};
        auto at = [&](double s, double t) {
            return V{a[0] + s * u[0] + t * w[0], a[1] + s * u[1] + t * w[1],
                     a[2] + s * u[2] + t * w[2]};
        };
        check("singular segment", entries(1, {a, {0.1 + 1e-17, 0.2, 0.3}}), 0);
        check("singular triangle: aligned points", entries(2, {a, at(1.0 / 3, 0), at(1, 0)}), 0);
        check("singular triangle: repeated point", entries(2, {a, at(1, 0), at(1, 0)}), 0);
        check("singular tetrahedron: coplanar points",
              entries(3, {a, at(1, 0), at(0, 1), at(1.0 / 3, 1.0 / 7)}), 0);
        check("singular tetrahedron: aligned points",
              entries(3, {a, at(0.3, 0), at(0.7, 0), at(1, 0)}), 0);
        check("thin triangle is kept", entries(2, {a, at(1, 0), at(0.5, 1e-6)}) > 0 ? 0 : 1, 0);
        check("small triangle is kept",
              entries(2, {a, at(1e-6, 0), at(0, 1e-6)}) > 0 ? 0 : 1, 0);
    }

    {   // orientation: an odd permutation of the vertices flips the sign
        for (const bool planarAffine : {true, false}) {
            const std::function<V(V)> map =
                planarAffine ? std::function<V(V)>(affine) : std::function<V(V)>(projective);
            const Grid g = makeGrid(3, map, true, 4, 8);
            std::mt19937 gen(99);
            std::uniform_real_distribution<double> u(-1, 1);
            const std::vector<V> pts = {map({0.1, 0.2, 0.3}), map({0.8, 0.3, 0.2}),
                                        map({0.3, 0.9, 0.4}), map({0.4, 0.5, 0.9})};
            double worst = 0, smallest = 1e300;
            for (int k = 1; k <= 3; ++k) {
                std::vector<double> data(g.mesh.numberOf(k));
                for (double& x : data) x = u(gen);
                std::vector<int> perm(k + 1);
                for (int i = 0; i <= k; ++i) perm[i] = i;
                const double ref =
                    integrate(g, k, std::vector<V>(pts.begin(), pts.begin() + k + 1), data);
                smallest = std::min(smallest, std::abs(ref));
                do {
                    int inversions = 0;
                    for (int i = 0; i <= k; ++i)
                        for (int j = i + 1; j <= k; ++j) inversions += perm[i] > perm[j];
                    std::vector<V> s;
                    for (int i : perm) s.push_back(pts[i]);
                    const double sign = inversions % 2 ? -1 : 1;
                    worst = std::max(worst, std::abs(integrate(g, k, s, data) - sign * ref));
                } while (std::next_permutation(perm.begin(), perm.end()));
            }
            check(planarAffine ? "orientation, affine" : "orientation, planar faces", worst,
                  planarAffine ? 1e-12 : 1e-9);
            check("orientation: reference values are not zero", smallest > 1e-3 ? 0 : 1, 0);
        }

        // a triangle lying in a mesh face
        const Grid g = makeGrid(2, identity, true);
        std::vector<double> face(g.mesh.numberOf(2));
        for (std::size_t f = 0; f < face.size(); ++f) face[f] = 0.1 * (f + 1);
        const V a{0.1, 0.1, 0.5}, b{0.9, 0.2, 0.5}, c{0.2, 0.8, 0.5};
        const double flux = integrate(g, 2, {a, b, c}, face);
        check("orientation, triangle in a face",
              std::abs(flux + integrate(g, 2, {b, a, c}, face)), 1e-12);
        check("orientation: face flux is not zero", std::abs(flux) > 1e-3 ? 0 : 1, 0);
    }

    {   // targets partly or completely outside the domain, the unit cube
        const Grid g = makeGrid(2, identity, true);
        const V c{2, 3, 4};
        std::vector<std::vector<double>> data(4);
        data[0].assign(g.mesh.numberOf(0), 1.0);
        data[1] = gradientData(g, [&](V x) { return dot(c, x); });
        data[2].resize(g.mesh.numberOf(2));  // flux of the constant vector c
        for (std::size_t f = 0; f < data[2].size(); ++f) {
            std::int64_t v[4];
            g.mesh.entityVertices(2, f, v);
            const V d1 = g.point(v[2]) - g.point(v[0]);
            const V d2 = g.point(v[3]) - g.point(v[1]);
            data[2][f] = 0.5 * dot(c, cross(d1, d2));
        }
        data[3].assign(g.mesh.numberOf(3), 0.125);  // unit density

        // errors of the value and of the coverage
        auto expect = [&](const char* name, const std::vector<V>& s, double value,
                          double coverage) {
            const int k = static_cast<int>(s.size()) - 1;
            double cov = -1;
            const double got = integrate(g, k, s, data[k], &cov);
            check(name, std::max(std::abs(got - value), std::abs(cov - coverage)), 1e-12);
        };

        // completely outside
        expect("outside: point", {{2, 2, 2}}, 0, 0);
        expect("outside: point close to a face", {{-1e-6, 0.3, 0.4}}, 0, 0);
        expect("outside: segment", {{1.5, 0.2, 0.3}, {2.5, 0.7, 0.4}}, 0, 0);
        expect("outside: triangle", {{1.5, 0, 0}, {2, 0, 0}, {1.5, 1, 1}}, 0, 0);
        expect("outside: tetrahedron", {{1.5, 0, 0}, {2, 0, 0}, {1.5, 1, 0}, {1.5, 0, 1}}, 0, 0);

        // partly outside
        expect("partly: segment", {{-0.5, 0.3, 0.3}, {0.5, 0.3, 0.3}}, 0.5 * c[0], 0.5);
        expect("partly: segment through the domain", {{-1, 0.3, 0.6}, {2, 0.3, 0.6}}, c[0],
               1.0 / 3);
        expect("partly: segment along a domain edge", {{-0.5, 0, 0}, {0.5, 0, 0}}, 0.5 * c[0],
               0.5);
        // the part with x >= 0 has area 0.225 out of 0.3
        expect("partly: triangle", {{-0.5, 0.2, 0.3}, {0.5, 0.2, 0.3}, {0.5, 0.8, 0.3}},
               0.225 * c[2], 0.75);
        // the part with x >= 0 is a tetrahedron of half the size
        expect("partly: tetrahedron",
               {{-0.4, 0.1, 0.1}, {0.4, 0.1, 0.1}, {-0.4, 0.9, 0.1}, {-0.4, 0.1, 0.9}},
               0.4 * 0.4 * 0.4 / 6, 0.125);

        // larger than the domain
        expect("larger: triangle", {{-5, -5, 0.3}, {10, -5, 0.3}, {-5, 10, 0.3}}, c[2],
               1 / 112.5);
        expect("larger: tetrahedron", {{-1, -1, -1}, {9, -1, -1}, {-1, 9, -1}, {-1, -1, 9}}, 1,
               6.0 / 1000);

        // outside, touching the boundary
        expect("touching: segment at a corner", {{-1, -1, -1}, {0, 0, 0}}, 0, 0);
        expect("touching: triangle by an edge", {{0, 0.2, 0.2}, {0, 0.8, 0.2}, {-0.5, 0.5, 0.5}},
               0, 0);
        expect("touching: tetrahedron by a face",
               {{0, 0.1, 0.1}, {0, 0.1, 0.9}, {0, 0.9, 0.1}, {-0.5, 0.3, 0.3}}, 0, 0);
        // lying on the boundary counts in full
        expect("on the boundary: triangle", {{0, 0.1, 0.1}, {0, 0.9, 0.1}, {0, 0.1, 0.9}},
               0.32 * c[0], 1);

        // a sheared mesh: inside its bounding box but outside the domain
        const Grid sheared = makeGrid(2, affine, true);
        const std::vector<double> ones(sheared.mesh.numberOf(3), 1.0);
        double cov = -1;
        const double got = integrate(sheared, 3,
                                     {affine({-0.05, 0.9, 0.5}), affine({-0.3, 0.9, 0.5}),
                                      affine({-0.05, 0.6, 0.5}), affine({-0.05, 0.9, 0.8})},
                                     ones, &cov);
        check("outside a sheared domain: tetrahedron", std::abs(got) + cov, 0);
    }

    stokesOnSkeleton("uniform", makeGrid(3, identity, true), 3, identity, 1e-11);
    stokesOnSkeleton("affine", makeGrid(3, affine, true), 3, affine, 1e-11);
    stokesOnSkeleton("planar", makeGrid(3, projective, true, 4, 8), 3, projective, 1e-9);

    {   // vertices very close to, but not exactly on, mesh faces, edges and corners
        const Grid g = makeGrid(3, identity, true);
        std::mt19937 gen(3);
        std::uniform_real_distribution<double> u(-1, 1), any(0, 1);
        std::uniform_int_distribution<int> grid(0, 3);
        std::vector<std::vector<double>> data(4);
        for (int k = 0; k < 4; ++k) data[k].assign(g.mesh.numberOf(k), 0.0);
        double worst[4] = {0, 0, 0, 0};
        for (const double offset : {1e-15, 1e-12, 1e-11, 2e-11, 5e-11, 1e-10, 3e-10, 1e-9, 3e-9,
                                    1e-8, 1e-6})
            for (int it = 0; it < 600; ++it) {
                // vertices offset from a shared grid line, plane or point
                const int k = it % 4, a = it / 4 % 3, b = (a + 1) % 3, shared = it / 12 % 3 + 1;
                const double va = grid(gen) / 3.0, vb = grid(gen) / 3.0;
                std::vector<V> s(k + 1);
                for (int i = 0; i <= k; ++i) {
                    V p{any(gen), any(gen), any(gen)};
                    if (i < 2 || (shared == 1 && i < 3)) {
                        p[a] = va;
                        if (shared >= 2) p[b] = vb;
                        if (shared == 3) p[(a + 2) % 3] = grid(gen) / 3.0;
                    }
                    for (int d = 0; d < 3; ++d)
                        s[i][d] = std::min(1.0, std::max(0.0, p[d] + offset * u(gen)));
                }
                double size = 1;
                if (k == 1) size = std::sqrt(dot(s[1] - s[0], s[1] - s[0]));
                if (k == 2) size = std::sqrt(dot(cross(s[1] - s[0], s[2] - s[0]),
                                                 cross(s[1] - s[0], s[2] - s[0])));
                if (k == 3) size = std::abs(dot(s[1] - s[0], cross(s[2] - s[0], s[3] - s[0])));
                if (size < 1e-4) continue;  // (nearly) singular
                double cov = 0;
                integrate(g, k, s, data[k], &cov);
                worst[k] = std::max(worst[k], std::abs(cov - 1));
            }
        check("near faces and edges: points", worst[0], 1e-5);
        check("near faces and edges: segments", worst[1], 1e-5);
        check("near faces and edges: triangles", worst[2], 1e-5);
        check("near faces and edges: tetrahedra", worst[3], 1e-5);

        // far from the origin, where rounding errors are larger
        const auto shifted = [](V p) { return V{p[0] + 1e6, p[1] + 1e6, p[2] + 1e6}; };
        const Grid far = makeGrid(3, shifted, true);
        const std::vector<double> none(far.mesh.numberOf(1), 0.0);
        double farWorst = 0;
        for (const double offset : {0.0, 1e-9, 1e-8, 1e-7})
            for (int it = 0; it < 300; ++it) {
                const int a = it % 3, b = (a + 1) % 3;
                const double va = grid(gen) / 3.0, vb = grid(gen) / 3.0;
                V s[2];
                for (V& q : s) {
                    V p{any(gen), any(gen), any(gen)};
                    p[a] = va;
                    p[b] = vb;
                    for (int d = 0; d < 3; ++d) p[d] = std::min(1.0, std::max(0.0, p[d] + offset * u(gen)));
                    q = shifted(p);
                }
                if (std::sqrt(dot(s[1] - s[0], s[1] - s[0])) < 1e-3) continue;
                double cov = 0;
                integrate(far, 1, {s[0], s[1]}, none, &cov);
                farWorst = std::max(farWorst, std::abs(cov - 1));
            }
        check("near edges, mesh far from the origin: segments", farWorst, 1e-5);

        // parts of the (straight) edges of a warped mesh
        const Grid w = makeGrid(3, warped, true);
        std::vector<double> edge(w.mesh.numberOf(1));
        for (double& x : edge) x = u(gen);
        double coverage = 0, value = 0;
        for (std::size_t e = 0; e < edge.size(); ++e) {
            std::int64_t v[2];
            w.mesh.entityVertices(1, e, v);
            const V x0 = w.point(v[0]), x1 = w.point(v[1]);
            for (int it = 0; it < 5; ++it) {
                const double t0 = any(gen), t1 = any(gen);
                V p, q;
                for (int d = 0; d < 3; ++d) {
                    p[d] = x0[d] + t0 * (x1[d] - x0[d]);
                    q[d] = x0[d] + t1 * (x1[d] - x0[d]);
                }
                double cov = 0;
                const double got = integrate(w, 1, {p, q}, edge, &cov);
                coverage = std::max(coverage, std::abs(cov - 1));
                value = std::max(value, std::abs(got - (t1 - t0) * edge[e]));
            }
        }
        check("parts of warped mesh edges: coverage", coverage, 1e-8);
        check("parts of warped mesh edges: value", value, 1e-8);
    }

    double err[3];
    {
        const Grid g = makeGrid(3, affine, true);
        stokes(g, affine, err, 20);
        check("Stokes 0-1, affine", err[0], 1e-11);
        check("Stokes 1-2, affine", err[1], 1e-11);
        check("Stokes 2-3, affine", err[2], 1e-11);
    }
    {
        const Grid g = makeGrid(3, projective, true, 4, 8);
        stokes(g, projective, err, 10);
        check("Stokes 0-1, planar faces", err[0], 1e-9);
        check("Stokes 1-2, planar faces", err[1], 1e-9);
        check("Stokes 2-3, planar faces", err[2], 1e-9);
    }
    {
        std::printf("warped mesh, Stokes error vs face subdivisions:\n");
        double first[3] = {}, last[3] = {};
        for (int sub : {1, 2, 4, 8}) {
            const Grid g = makeGrid(2, warped, true, sub, 5);
            stokes(g, warped, err, 6);
            std::printf("     n=%d  0-1 %.2e  1-2 %.2e  2-3 %.2e\n", sub, err[0], err[1], err[2]);
            for (int i = 0; i < 3; ++i) {
                if (sub == 1) first[i] = err[i];
                last[i] = err[i];
            }
        }
        check("warped: 0-1 converges", last[0] / first[0], 0.25);
        check("warped: 1-2 converges", last[1] / first[1], 0.25);
        check("warped: 2-3 converges", last[2] / first[2], 0.25);
    }

    std::printf("%d failure(s)\n", failures);
    return failures ? 1 : 0;
}
