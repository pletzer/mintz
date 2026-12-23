#include "mintz/Mesh.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>

#include "bvh.hpp"
#include "clip.hpp"
#include "overlap.hpp"
#include "quadrature.hpp"
#include "reference_cell.hpp"
#include "vtk_reader.hpp"
#include "vtk_writer.hpp"

namespace mintz {

namespace {

constexpr int kDofs[4] = {8, 12, 6, 1};

bool lexLess(const Vec3& a, const Vec3& b) { return a < b; }

// Plane through three points. The result depends on the set of points only, so
// that two tetrahedra sharing a triangle use bitwise identical planes (up to
// the sign of the normal). The normal points towards "inner".
Plane makePlane(std::array<Vec3, 3> t, const Vec3& inner) {
    std::sort(t.begin(), t.end(), lexLess);
    Vec3 n = cross(t[1] - t[0], t[2] - t[0]);
    const double len = norm(n);
    if (len > 0) n = (1.0 / len) * n;
    if (dot(n, inner - t[0]) < 0) n = -1.0 * n;
    return {n, t[0]};
}

// is the smallest height of the simplex within the tolerance, e.g. three aligned
// points for a triangle?
bool isSingular(const Simplex& s, double tol) {
    if (s.dim == 0) return false;
    Vec3 e[3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (int i = 0; i < s.dim; ++i) e[i] = s.v[i + 1] - s.v[0];
    double length = 0;  // longest edge
    for (int i = 0; i <= s.dim; ++i)
        for (int j = 0; j < i; ++j) length = std::max(length, norm(s.v[i] - s.v[j]));
    // guard against rounding when the simplex is much larger than the tolerance
    const double eps = std::max(tol, 1e-12 * length);
    if (s.dim == 1) return length <= eps;
    if (s.dim == 2) return norm(cross(e[0], e[1])) <= eps * length;
    const double area = std::max({norm(cross(e[0], e[1])), norm(cross(e[1], e[2])),
                                  norm(cross(e[2], e[0])), norm(cross(e[1] - e[0], e[2] - e[0]))});
    if (area <= eps * length) return true;  // aligned points
    return std::abs(dot(e[0], cross(e[1], e[2]))) <= eps * area;
}

// the 8 symmetries of a quadrilateral put into the canonical order
void canonicalFace(const std::int64_t (&cycle)[4], std::int64_t (&out)[4], int& sign) {
    int i0 = 0;
    for (int i = 1; i < 4; ++i)
        if (cycle[i] < cycle[i0]) i0 = i;
    sign = cycle[(i0 + 1) % 4] < cycle[(i0 + 3) % 4] ? 1 : -1;
    for (int i = 0; i < 4; ++i) out[i] = cycle[(i0 + 4 + sign * i) % 4];
}

struct Face {
    std::int64_t v[4];                        // canonical cycle
    int numCells = 0;
    std::vector<std::array<Vec3, 3>> tris;    // fan triangulation
};

} // namespace

struct Mesh::Impl {
    std::vector<Vec3> points;
    std::vector<std::int64_t> conn;
    int quadOrder = 4;
    int faceSub = 4;
    bool built = false;

    std::vector<std::array<std::int64_t, 2>> edges;
    std::vector<Face> faces;
    std::vector<std::int64_t> cellEdge, cellFace;
    std::vector<int> cellEdgeSign, cellFaceSign, cellSign;
    Bvh bvh;
    double tol = 0;      // faces flatter than this are planar, simplices thinner are singular
    double snapTol = 0;  // vertices this close to a tetrahedron face are moved onto it
    double clipTol = 0;  // rounding level used when clipping
    Quadrature quad[4];

    std::int64_t numCells() const { return static_cast<std::int64_t>(conn.size() / 8); }
    void requireBuilt() const {
        if (!built) throw std::runtime_error("mintz: build() has not been called");
    }
    void nodesOf(std::int64_t cell, Vec3 (&nodes)[8]) const {
        for (int i = 0; i < 8; ++i) nodes[i] = points[conn[8 * cell + i]];
    }
    void triangulate(Face& f) const;
    Vec3 invert(const Vec3 (&nodes)[8], const Vec3& x) const;
    Vec3 snap(const Vec3& x) const;
    Vec3 inwardShift(const Simplex& target, const SimplexShape& shape,
                     const std::vector<std::int64_t>& cells) const;
    void integrate(std::int64_t cell, const Vec3 (&nodes)[8], const Simplex& s,
                   double* local) const;
};

void Mesh::Impl::triangulate(Face& f) const {
    const Vec3 p[4] = {points[f.v[0]], points[f.v[1]], points[f.v[2]], points[f.v[3]]};
    const Vec3 n = cross(p[2] - p[0], p[3] - p[1]);
    const double len = norm(n);
    const Vec3 c = 0.25 * (p[0] + p[1] + p[2] + p[3]);
    bool planar = true;
    for (const Vec3& q : p)
        if (len > 0 && std::abs(dot(n, q - c)) / len > tol) planar = false;
    const int m = planar ? 1 : faceSub;
    auto at = [&](double s, double t) {
        return (1 - s) * (1 - t) * p[0] + s * (1 - t) * p[1] + s * t * p[2] + (1 - s) * t * p[3];
    };
    f.tris.clear();
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m; ++j) {
            const double s0 = double(i) / m, s1 = double(i + 1) / m;
            const double t0 = double(j) / m, t1 = double(j + 1) / m;
            const Vec3 q[4] = {at(s0, t0), at(s1, t0), at(s1, t1), at(s0, t1)};
            const Vec3 mid = at(0.5 * (s0 + s1), 0.5 * (t0 + t1));
            for (int k = 0; k < 4; ++k) f.tris.push_back({q[k], q[(k + 1) % 4], mid});
        }
    }
}

Vec3 Mesh::Impl::invert(const Vec3 (&nodes)[8], const Vec3& x) const {
    Vec3 xi{0.5, 0.5, 0.5};
    for (int it = 0; it < 50; ++it) {
        const Jacobian j = evaluateMap(nodes, xi);
        Vec3 rows[3];
        inverseRows(j, rows);
        const Vec3 r = x - j.x;
        Vec3 step{dot(rows[0], r), dot(rows[1], r), dot(rows[2], r)};
        xi = xi + step;
        if (norm(step) < 1e-14) break;
    }
    return xi;
}

// Move x onto all the tetrahedron faces which are within snapTol of it, so that
// all of them agree that it lies on them (and on their common edges and
// corners). Without this, planes through the same edge can disagree about a
// vertex close to it. The result depends on x and the mesh only, hence the same
// vertex is moved identically in every simplex.
Vec3 Mesh::Impl::snap(const Vec3& x) const {
    Box box;
    box.add(x);
    std::vector<std::int64_t> cells;
    bvh.query([&](const Box& b) { return b.overlaps(box, snapTol); },
              [&](std::int64_t c) { cells.push_back(c); });
    std::sort(cells.begin(), cells.end());

    std::vector<std::pair<double, Vec3>> near;  // signed distance, normal
    for (std::int64_t c : cells) {
        Vec3 centre{0, 0, 0};
        for (int i = 0; i < 8; ++i) centre = centre + 0.125 * points[conn[8 * c + i]];
        for (int f = 0; f < 6; ++f) {
            for (const auto& tri : faces[cellFace[6 * c + f]].tris) {
                Box tb;
                tb.add(centre);
                for (const Vec3& p : tri) tb.add(p);
                if (!tb.overlaps(box, snapTol)) continue;
                const Vec3 inner = 0.25 * (centre + tri[0] + tri[1] + tri[2]);
                const std::array<Vec3, 3> sides[4] = {{tri[0], tri[1], tri[2]},
                                                      {centre, tri[0], tri[1]},
                                                      {centre, tri[1], tri[2]},
                                                      {centre, tri[2], tri[0]}};
                for (const auto& side : sides) {
                    const Plane plane = makePlane(side, inner);
                    const double distance = dot(plane.n, x - plane.p);
                    if (std::abs(distance) <= snapTol) near.push_back({distance, plane.n});
                }
            }
        }
    }
    std::stable_sort(near.begin(), near.end(), [](const auto& a, const auto& b) {
        return std::abs(a.first) < std::abs(b.first);
    });

    // smallest displacement satisfying up to three independent planes
    // (Gram-Schmidt on the constraints n.delta = -distance)
    Vec3 q[3];
    double c[3];
    int m = 0;
    for (const auto& [distance, normal] : near) {
        if (m == 3) break;
        Vec3 r = normal;
        double rhs = -distance;
        for (int j = 0; j < m; ++j) {
            const double a = dot(r, q[j]);
            r = r - a * q[j];
            rhs -= a * c[j];
        }
        const double len = norm(r);
        if (len < 1e-6) continue;  // (nearly) a combination of the previous ones
        q[m] = (1.0 / len) * r;
        c[m] = rhs / len;
        ++m;
    }
    Vec3 delta{0, 0, 0};
    for (int j = 0; j < m; ++j) delta = delta + c[j] * q[j];
    return norm(delta) <= 10 * snapTol ? x + delta : x;
}

// The sum of the distinct inward normals of the boundary triangles in whose
// planes the target lies, zero if there are none. Shifting a simplex on the
// boundary in this direction moves it into the domain.
Vec3 Mesh::Impl::inwardShift(const Simplex& target, const SimplexShape& shape,
                             const std::vector<std::int64_t>& cells) const {
    std::vector<Vec3> normals;
    for (std::int64_t c : cells) {
        Vec3 centre{0, 0, 0};
        for (int i = 0; i < 8; ++i) centre = centre + 0.125 * points[conn[8 * c + i]];
        for (int f = 0; f < 6; ++f) {
            const Face& face = faces[cellFace[6 * c + f]];
            if (face.numCells != 1) continue;
            for (const auto& tri : face.tris) {
                Box tb;
                for (const Vec3& p : tri) tb.add(p);
                if (!shape.overlaps(tb)) continue;
                const Plane plane = makePlane({tri[0], tri[1], tri[2]}, centre);
                if (!liesIn(target, plane, tol)) continue;
                bool isNew = true;
                for (const Vec3& n : normals)
                    if (norm(n - plane.n) < 1e-6) isNew = false;
                if (isNew) normals.push_back(plane.n);
            }
        }
    }
    Vec3 sum{0, 0, 0};
    for (const Vec3& n : normals) sum = sum + n;
    return sum;
}

// add the integrals of the cell's basis forms over the simplex s
void Mesh::Impl::integrate(std::int64_t cell, const Vec3 (&nodes)[8], const Simplex& s,
                           double* local) const {
    const int k = s.dim;
    Vec3 u[3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (int i = 0; i < k; ++i) u[i] = s.v[i + 1] - s.v[0];
    const Quadrature& q = quad[k];
    for (std::size_t iq = 0; iq < q.w.size(); ++iq) {
        Vec3 x = s.v[0];
        for (int i = 0; i < k; ++i) x = x + q.x[iq][i] * u[i];
        const Vec3 xi = invert(nodes, x);
        const double w = q.w[iq];
        if (k == 0) {
            for (int v = 0; v < 8; ++v)
                local[v] += w * lin(kNode[v][0], xi[0]) * lin(kNode[v][1], xi[1]) *
                            lin(kNode[v][2], xi[2]);
            continue;
        }
        Vec3 rows[3];
        inverseRows(evaluateMap(nodes, xi), rows);
        // tangent vectors of the simplex in reference coordinates
        Vec3 t[3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
        for (int i = 0; i < k; ++i) t[i] = {dot(rows[0], u[i]), dot(rows[1], u[i]), dot(rows[2], u[i])};
        if (k == 1) {
            for (int e = 0; e < 12; ++e) {
                const int* a = kNode[kEdge[e][0]];
                const int* b = kNode[kEdge[e][1]];
                double val = 1;
                int axis = 0;
                for (int d = 0; d < 3; ++d) {
                    if (a[d] != b[d]) axis = d;
                    else val *= lin(a[d], xi[d]);
                }
                local[e] += w * val * t[0][axis];
            }
        } else if (k == 2) {
            const Vec3 area = cross(t[0], t[1]);
            for (int f = 0; f < 6; ++f) {
                const int axis = f / 2;
                local[f] += w * lin(f % 2, xi[axis]) * area[axis];
            }
        } else {
            local[0] += w * cellSign[cell] * dot(t[0], cross(t[1], t[2]));
        }
    }
}

Mesh::Mesh() : impl_(std::make_unique<Impl>()) {}
Mesh::~Mesh() = default;
Mesh::Mesh(Mesh&&) noexcept = default;
Mesh& Mesh::operator=(Mesh&&) noexcept = default;

void Mesh::setPoints(std::size_t numPoints, const double* xyz) {
    impl_->points.resize(numPoints);
    for (std::size_t i = 0; i < numPoints; ++i)
        impl_->points[i] = {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]};
    impl_->built = false;
}

void Mesh::setConnectivity(std::size_t numCells, const std::int64_t* conn) {
    impl_->conn.assign(conn, conn + 8 * numCells);
    impl_->built = false;
}

void Mesh::readVtk(const std::string& filename) {
    std::vector<double> xyz;
    std::vector<std::int64_t> conn;
    mintz::readVtk(filename, xyz, conn);  // the mesh is unchanged if this throws
    setPoints(xyz.size() / 3, xyz.data());
    setConnectivity(conn.size() / 8, conn.data());
}

void Mesh::writeVtk(const std::string& filename) const {
    std::vector<double> xyz;
    xyz.reserve(3 * impl_->points.size());
    for (const Vec3& p : impl_->points) xyz.insert(xyz.end(), p.begin(), p.end());
    writeHexahedra(filename, xyz, impl_->conn);
}

void Mesh::point(std::int64_t id, double* xyz) const {
    if (id < 0 || id >= static_cast<std::int64_t>(impl_->points.size()))
        throw std::out_of_range("mintz: point id out of range");
    std::copy(impl_->points[id].begin(), impl_->points[id].end(), xyz);
}

void Mesh::setQuadratureOrder(int n) {
    if (n < 1 || n > 20) throw std::invalid_argument("mintz: quadrature order must be 1..20");
    impl_->quadOrder = n;
    impl_->built = false;
}

void Mesh::setFaceSubdivisions(int n) {
    if (n < 1 || n > 64) throw std::invalid_argument("mintz: face subdivisions must be 1..64");
    impl_->faceSub = n;
    impl_->built = false;
}

void Mesh::build() {
    Impl& m = *impl_;
    m.built = false;
    const auto np = static_cast<std::int64_t>(m.points.size());
    const std::int64_t nc = m.numCells();
    for (std::int64_t id : m.conn)
        if (id < 0 || id >= np) throw std::runtime_error("mintz: vertex id out of range");

    Box all;
    for (const Vec3& p : m.points) all.add(p);
    const double diagonal = m.points.empty() ? 0 : norm(all.hi - all.lo);
    double largest = 0;  // largest coordinate, which sets the rounding error
    for (const Vec3& p : m.points)
        for (double x : p) largest = std::max(largest, std::abs(x));
    m.tol = 1e-11 * diagonal;
    m.clipTol = std::max(1e-14 * diagonal, 8 * std::numeric_limits<double>::epsilon() * largest);
    m.snapTol = std::max(1e-9 * diagonal, 100 * m.clipTol);
    // faces which are flat up to rounding must not be subdivided
    m.tol = std::max(m.tol, 4 * m.clipTol);

    m.edges.clear();
    m.faces.clear();
    m.cellEdge.assign(12 * nc, 0);
    m.cellEdgeSign.assign(12 * nc, 1);
    m.cellFace.assign(6 * nc, 0);
    m.cellFaceSign.assign(6 * nc, 1);
    m.cellSign.assign(nc, 1);
    std::map<std::array<std::int64_t, 2>, std::int64_t> edgeIds;
    std::map<std::array<std::int64_t, 4>, std::int64_t> faceIds;
    std::vector<Box> boxes(nc);

    for (std::int64_t c = 0; c < nc; ++c) {
        const std::int64_t* v = &m.conn[8 * c];
        const std::string name = "mintz: cell " + std::to_string(c);
        Vec3 nodes[8];
        m.nodesOf(c, nodes);
        for (int i = 0; i < 8; ++i) boxes[c].add(nodes[i]);

        // the Jacobian must be non zero and of one sign at all corners
        for (int i = 0; i < 8; ++i) {
            const Vec3 xi{double(kNode[i][0]), double(kNode[i][1]), double(kNode[i][2])};
            const double det = determinant(evaluateMap(nodes, xi));
            const int sign = det > 0 ? 1 : -1;
            if (det == 0 || (i > 0 && sign != m.cellSign[c]))
                throw std::runtime_error(name + " is collapsed or inverted");
            m.cellSign[c] = sign;
        }

        for (int e = 0; e < 12; ++e) {
            std::array<std::int64_t, 2> key{v[kEdge[e][0]], v[kEdge[e][1]]};
            const int sign = key[0] < key[1] ? 1 : -1;
            if (sign < 0) std::swap(key[0], key[1]);
            auto [it, isNew] = edgeIds.try_emplace(key, static_cast<std::int64_t>(m.edges.size()));
            if (isNew) m.edges.push_back(key);
            m.cellEdge[12 * c + e] = it->second;
            m.cellEdgeSign[12 * c + e] = sign;
        }

        for (int f = 0; f < 6; ++f) {
            std::int64_t cycle[4], canon[4];
            for (int i = 0; i < 4; ++i) cycle[i] = v[kFace[f][i]];
            int sign = 1;
            canonicalFace(cycle, canon, sign);
            const std::array<std::int64_t, 4> key{canon[0], canon[1], canon[2], canon[3]};
            auto [it, isNew] = faceIds.try_emplace(key, static_cast<std::int64_t>(m.faces.size()));
            if (isNew) {
                Face face;
                std::copy(canon, canon + 4, face.v);
                m.triangulate(face);
                m.faces.push_back(std::move(face));
            }
            if (++m.faces[it->second].numCells > 2)
                throw std::runtime_error(name + " has a face shared by more than two cells");
            m.cellFace[6 * c + f] = it->second;
            m.cellFaceSign[6 * c + f] = sign;
        }
    }
    // boxes of the vertices bound the face triangles and the cell centre
    m.bvh.build(std::move(boxes));
    for (int k = 0; k < 4; ++k) m.quad[k] = simplexQuadrature(k, m.quadOrder);
    m.built = true;
}

std::int64_t Mesh::numberOf(int degree) const {
    impl_->requireBuilt();
    switch (degree) {
        case 0: return static_cast<std::int64_t>(impl_->points.size());
        case 1: return static_cast<std::int64_t>(impl_->edges.size());
        case 2: return static_cast<std::int64_t>(impl_->faces.size());
        case 3: return impl_->numCells();
        default: throw std::invalid_argument("mintz: degree must be 0..3");
    }
}

std::int64_t Mesh::numberOfDofs(int degree, Layout layout) const {
    const std::int64_t n = numberOf(degree);
    return layout == Layout::Unique ? n : impl_->numCells() * kDofs[degree];
}

int Mesh::dofsPerCell(int degree) {
    if (degree < 0 || degree > 3) throw std::invalid_argument("mintz: degree must be 0..3");
    return kDofs[degree];
}

void Mesh::cellDofs(int degree, std::int64_t cell, std::int64_t* ids, int* signs) const {
    const Impl& m = *impl_;
    m.requireBuilt();
    const int n = dofsPerCell(degree);
    if (cell < 0 || cell >= m.numCells()) throw std::out_of_range("mintz: cell out of range");
    for (int i = 0; i < n; ++i) {
        const std::int64_t j = n * cell + i;
        std::int64_t id = cell;
        int sign = 1;
        if (degree == 0) id = m.conn[j];
        if (degree == 1) id = m.cellEdge[j], sign = m.cellEdgeSign[j];
        if (degree == 2) id = m.cellFace[j], sign = m.cellFaceSign[j];
        if (ids) ids[i] = id;
        if (signs) signs[i] = sign;
    }
}

void Mesh::entityVertices(int degree, std::int64_t id, std::int64_t* vertices) const {
    const Impl& m = *impl_;
    if (id < 0 || id >= numberOf(degree)) throw std::out_of_range("mintz: id out of range");
    if (degree == 0) vertices[0] = id;
    if (degree == 1) std::copy(m.edges[id].begin(), m.edges[id].end(), vertices);
    if (degree == 2) std::copy(m.faces[id].v, m.faces[id].v + 4, vertices);
    if (degree == 3) std::copy(&m.conn[8 * id], &m.conn[8 * id] + 8, vertices);
}

Weights Mesh::computeWeights(int degree, std::size_t numSimplices, const double* vertices,
                             Layout layout) const {
    impl_->requireBuilt();
    dofsPerCell(degree);  // checks the degree
    Weights result;
    result.offsets.reserve(numSimplices + 1);
    result.coverage.reserve(numSimplices);
    for (std::size_t i = 0; i < numSimplices; ++i)
        addSimplex(degree, vertices + 3 * (degree + 1) * i, layout, result);
    return result;
}

void Mesh::addSimplex(int degree, const double* vertices, Layout layout, Weights& result) const {
    const Impl& m = *impl_;
    const int ndofs = dofsPerCell(degree);

    Simplex target{degree, {}};
    for (int i = 0; i <= degree; ++i)
        target.v[i] = m.snap({vertices[3 * i], vertices[3 * i + 1], vertices[3 * i + 2]});
    // measure (up to the factor 1/k!)
    auto measure = [degree](const Simplex& s) {
        if (degree == 0) return 1.0;
        const Vec3 a = s.v[1] - s.v[0];
        if (degree == 1) return norm(a);
        const Vec3 n = cross(a, s.v[2] - s.v[0]);
        if (degree == 2) return norm(n);
        return std::abs(dot(n, s.v[3] - s.v[0]));
    };
    const double total = measure(target);
    if (isSingular(target, m.tol)) {  // no weights: the integral is zero
        result.offsets.push_back(result.ids.size());
        result.coverage.push_back(0);
        return;
    }

    std::map<std::int64_t, double> sum;
    double covered = 0;
    std::vector<std::int64_t> cells;
    // only the cells and tetrahedra which the simplex itself reaches, not all
    // those in its bounding box
    const SimplexShape shape(target, m.tol);
    m.bvh.query([&](const Box& b) { return shape.overlaps(b); },
                [&](std::int64_t c) { cells.push_back(c); });
    std::sort(cells.begin(), cells.end());
    const Vec3 shift = m.inwardShift(target, shape, cells);

    std::vector<Simplex> pieces, next;
    for (std::int64_t c : cells) {
        Vec3 nodes[8];
        m.nodesOf(c, nodes);
        Vec3 centre{0, 0, 0};
        for (int i = 0; i < 8; ++i) centre = centre + 0.125 * nodes[i];
        double local[12] = {};
        bool hit = false;

        for (int f = 0; f < 6; ++f) {
            const Face& face = m.faces[m.cellFace[6 * c + f]];
            for (const auto& tri : face.tris) {
                Box tb;
                tb.add(centre);
                for (const Vec3& p : tri) tb.add(p);
                if (!shape.overlaps(tb)) continue;

                // the four planes of the tetrahedron (centre, triangle)
                const Vec3 inner = 0.25 * (centre + tri[0] + tri[1] + tri[2]);
                const Plane planes[4] = {
                    makePlane({tri[0], tri[1], tri[2]}, inner),
                    makePlane({centre, tri[0], tri[1]}, inner),
                    makePlane({centre, tri[1], tri[2]}, inner),
                    makePlane({centre, tri[2], tri[0]}, inner)};
                pieces.assign(1, target);
                for (const Plane& plane : planes) {
                    next.clear();
                    for (const Simplex& s : pieces) clip(s, plane, m.clipTol, shift, next);
                    pieces.swap(next);
                    if (pieces.empty()) break;
                }
                for (const Simplex& s : pieces) {
                    const double size = measure(s);
                    if (!(size > 1e-14 * total)) continue;
                    covered += size;
                    hit = true;
                    m.integrate(c, nodes, s, local);
                }
            }
        }
        if (!hit) continue;
        for (int i = 0; i < ndofs; ++i) {
            const std::int64_t j = ndofs * c + i;
            std::int64_t id = j;
            double sign = 1;
            if (layout == Layout::Unique) {
                if (degree == 0) id = m.conn[j];
                if (degree == 1) id = m.cellEdge[j], sign = m.cellEdgeSign[j];
                if (degree == 2) id = m.cellFace[j], sign = m.cellFaceSign[j];
                if (degree == 3) id = c;
            }
            sum[id] += sign * local[i];
        }
    }
    for (const auto& [id, value] : sum) {
        result.ids.push_back(id);
        result.values.push_back(value);
    }
    result.offsets.push_back(result.ids.size());
    result.coverage.push_back(covered / total);
}

} // namespace mintz
