#include "vtk_writer.hpp"

#include <cstdio>
#include <memory>
#include <stdexcept>

#include "mintz/Mesh.hpp"

namespace mintz {
namespace {

using File = std::unique_ptr<std::FILE, int (*)(std::FILE*)>;

File open(const std::string& filename) {
    File f(std::fopen(filename.c_str(), "w"), &std::fclose);
    if (!f) throw std::runtime_error("mintz: cannot write " + filename);
    std::fprintf(f.get(),
                 "# vtk DataFile Version 4.2\nmintz\nASCII\nDATASET UNSTRUCTURED_GRID\n");
    return f;
}

void close(File f, const std::string& filename) {
    const bool failed = std::ferror(f.get()) != 0;
    if (std::fclose(f.release()) != 0 || failed)
        throw std::runtime_error("mintz: error while writing " + filename);
}

void points(std::FILE* f, std::size_t n, const double* xyz) {
    std::fprintf(f, "POINTS %zu double\n", n);
    for (std::size_t i = 0; i < n; ++i)
        std::fprintf(f, "%.17g %.17g %.17g\n", xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]);
}

void cellTypes(std::FILE* f, std::size_t n, int type) {
    std::fprintf(f, "CELL_TYPES %zu\n", n);
    for (std::size_t c = 0; c < n; ++c) std::fprintf(f, "%d\n", type);
}

} // namespace

void writeHexahedra(const std::string& filename, const std::vector<double>& xyz,
                    const std::vector<std::int64_t>& conn) {
    const std::size_t np = xyz.size() / 3, nc = conn.size() / 8;
    for (std::int64_t id : conn)
        if (id < 0 || static_cast<std::size_t>(id) >= np)
            throw std::runtime_error("mintz: vertex id out of range");
    File f = open(filename);
    points(f.get(), np, xyz.data());
    std::fprintf(f.get(), "CELLS %zu %zu\n", nc, 9 * nc);
    for (std::size_t c = 0; c < nc; ++c) {
        std::fprintf(f.get(), "8");
        for (int i = 0; i < 8; ++i)
            std::fprintf(f.get(), " %lld", static_cast<long long>(conn[8 * c + i]));
        std::fprintf(f.get(), "\n");
    }
    cellTypes(f.get(), nc, 12);  // VTK_HEXAHEDRON
    close(std::move(f), filename);
}

void writeSimplicesVtk(const std::string& filename, int degree, std::size_t numSimplices,
                       const double* vertices, const double* values, const double* coverage) {
    Mesh::dofsPerCell(degree);  // checks the degree
    constexpr int kType[4] = {1, 3, 5, 10};  // vertex, line, triangle, tetrahedron
    const std::size_t m = static_cast<std::size_t>(degree) + 1;
    File f = open(filename);
    points(f.get(), m * numSimplices, vertices);  // each simplex has its own points
    std::fprintf(f.get(), "CELLS %zu %zu\n", numSimplices, (m + 1) * numSimplices);
    for (std::size_t c = 0; c < numSimplices; ++c) {
        std::fprintf(f.get(), "%zu", m);
        for (std::size_t i = 0; i < m; ++i) std::fprintf(f.get(), " %zu", m * c + i);
        std::fprintf(f.get(), "\n");
    }
    cellTypes(f.get(), numSimplices, kType[degree]);
    if (values || coverage) std::fprintf(f.get(), "CELL_DATA %zu\n", numSimplices);
    auto scalars = [&](const char* name, const double* a) {
        if (!a) return;
        std::fprintf(f.get(), "SCALARS %s double 1\nLOOKUP_TABLE default\n", name);
        for (std::size_t c = 0; c < numSimplices; ++c) std::fprintf(f.get(), "%.17g\n", a[c]);
    };
    scalars("pullback", values);
    scalars("coverage", coverage);
    close(std::move(f), filename);
}

} // namespace mintz
