// C++ interface of mintz. See docs/design.md for the conventions.
#pragma once
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

namespace mintz {

enum class Layout { Unique, CellByCell };

// Sparse weights of a collection of simplices, one row per simplex. Row i holds
// the entries offsets[i] <= j < offsets[i+1], and the pullback of a field onto
// simplex i is the sum of values[j] * data[ids[j]].
struct Weights {
    std::vector<std::size_t> offsets{0};
    std::vector<std::int64_t> ids;
    std::vector<double> values;
    std::vector<double> coverage;  // fraction of each simplex inside the mesh

    std::size_t numberOfSimplices() const { return coverage.size(); }
    // apply to a field of type float or double; "result" receives one number per
    // simplex, of the same type. The sums are accumulated in double precision.
    template <class T>
    void pullback(const T* data, T* result) const {
        static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>,
                      "the field must be float or double");
        for (std::size_t i = 0; i < coverage.size(); ++i) {
            double sum = 0;
            for (std::size_t j = offsets[i]; j < offsets[i + 1]; ++j)
                sum += values[j] * data[ids[j]];
            result[i] = static_cast<T>(sum);
        }
    }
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
    // set the points and connectivity from a .vtu or legacy .vtk unstructured
    // grid of hexahedra (or voxels); data arrays are ignored.
    // Throws std::runtime_error.
    void readVtk(const std::string& filename);
    // write the points and cells to a legacy .vtk file
    void writeVtk(const std::string& filename) const;
    void setQuadratureOrder(int n);    // Gauss points per direction, default 4
    void setFaceSubdivisions(int n);   // for non-planar faces, default 4
    // must be called after the setters and before the queries below.
    // Throws std::runtime_error if the mesh is invalid.
    void build();

    // number of points, edges, faces or cells for degree = 0..3
    std::int64_t numberOf(int degree) const;
    // length of a data array for the given layout
    std::int64_t numberOfDofs(int degree, Layout layout) const;
    // coordinates of a vertex
    void point(std::int64_t id, double* xyz) const;
    // number of DOFs of one cell: 8, 12, 6, 1
    static int dofsPerCell(int degree);
    // unique ids and orientation signs (local = sign * unique) of a cell's DOFs
    void cellDofs(int degree, std::int64_t cell, std::int64_t* ids, int* signs) const;
    // vertex ids of a unique entity (1, 2, 4 or 8 values), in its orientation
    void entityVertices(int degree, std::int64_t id, std::int64_t* vertices) const;

    // weights of the integrals of the interpolated k-form over k-simplices;
    // "vertices" holds numSimplices * (degree+1) * 3 values
    Weights computeWeights(int degree, std::size_t numSimplices, const double* vertices,
                           Layout layout = Layout::Unique) const;

private:
    // append the row of one simplex
    void addSimplex(int degree, const double* vertices, Layout layout, Weights& weights) const;

    struct Impl;
    std::unique_ptr<Impl> impl_;
};

// Write k-simplices, numSimplices * (degree+1) * 3 values in "vertices", to a
// legacy .vtk file with the cell data "pullback" (from values) and "coverage";
// either array may be null. Throws std::runtime_error.
void writeSimplicesVtk(const std::string& filename, int degree, std::size_t numSimplices,
                       const double* vertices, const double* values, const double* coverage);

} // namespace mintz
