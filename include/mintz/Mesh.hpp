// C++ interface of mintz. See docs/design.md for the conventions.
#pragma once
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace mintz {

enum class Layout { Unique, CellByCell };

struct Weights {
    std::vector<std::int64_t> ids;
    std::vector<double> values;
    double coverage = 0;  // fraction of the simplex that lies inside the mesh
};

class Mesh {
public:
    Mesh();
    ~Mesh();
    Mesh(Mesh&&) noexcept;
    Mesh& operator=(Mesh&&) noexcept;

    // xyz has 3*numPoints values, in any coordinate system
    void setPoints(std::size_t numPoints, const double* xyz);
    // conn has 8*numCells vertex ids, VTK_HEXAHEDRON order
    void setConnectivity(std::size_t numCells, const std::int64_t* conn);
    void setQuadratureOrder(int n);    // Gauss points per direction, default 4
    void setFaceSubdivisions(int n);   // for non-planar faces, default 4
    // must be called after the setters and before the queries below.
    // Throws std::runtime_error if the mesh is invalid.
    void build();

    // number of points, edges, faces or cells for degree = 0..3
    std::int64_t numberOf(int degree) const;
    // length of a data array for the given layout
    std::int64_t numberOfDofs(int degree, Layout layout) const;
    // number of DOFs of one cell: 8, 12, 6, 1
    static int dofsPerCell(int degree);
    // unique ids and orientation signs (local = sign * unique) of a cell's DOFs
    void cellDofs(int degree, std::int64_t cell, std::int64_t* ids, int* signs) const;
    // vertex ids of a unique entity (1, 2, 4 or 8 values), in its orientation
    void entityVertices(int degree, std::int64_t id, std::int64_t* vertices) const;

    // weights of the integral of the interpolated k-form over the k-simplex
    // whose degree+1 vertices are given in "vertices" (3 values each)
    Weights pullback(int degree, const double* vertices, Layout layout = Layout::Unique) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace mintz
