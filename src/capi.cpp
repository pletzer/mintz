#include "mintz.h"

#include <new>
#include <stdexcept>
#include <string>
#include <utility>

#include "mintz/Mesh.hpp"

struct mintz_mesh {
    mintz::Mesh mesh;
};

struct mintz_weights {
    mintz::Weights weights;
};

namespace {

thread_local std::string lastError;

int fail(int code, const char* message) {
    lastError = message;
    return code;
}

// no exception may cross the C boundary
template <class F>
int guard(F&& f) {
    try {
        return f();
    } catch (const std::invalid_argument& e) {
        return fail(MINTZ_ERROR_ARGUMENT, e.what());
    } catch (const std::out_of_range& e) {
        return fail(MINTZ_ERROR_ARGUMENT, e.what());
    } catch (const std::exception& e) {
        return fail(MINTZ_ERROR_MESH, e.what());
    } catch (...) {
        return fail(MINTZ_ERROR_MESH, "mintz: unknown error");
    }
}

mintz::Layout toLayout(int layout) {
    if (layout == MINTZ_LAYOUT_UNIQUE) return mintz::Layout::Unique;
    if (layout == MINTZ_LAYOUT_CELL_BY_CELL) return mintz::Layout::CellByCell;
    throw std::invalid_argument("mintz: unknown layout");
}

void require(bool ok) {
    if (!ok) throw std::invalid_argument("mintz: null pointer argument");
}

template <class T>
int pullback(const mintz_weights* weights, const T* data, T* values, size_t num_values) {
    return guard([&] {
        require(weights);
        const mintz::Weights& w = weights->weights;
        if (num_values != w.numberOfSimplices())
            throw std::invalid_argument("mintz: num_values must equal the number of simplices");
        require((data || w.ids.empty()) && (values || num_values == 0));
        w.pullback(data, values);
        return MINTZ_SUCCESS;
    });
}

} // namespace

extern "C" {

const char* mintz_last_error(void) { return lastError.c_str(); }

int mintz_mesh_new(mintz_mesh** mesh) {
    return guard([&] {
        require(mesh);
        *mesh = new mintz_mesh;
        return MINTZ_SUCCESS;
    });
}

void mintz_mesh_del(mintz_mesh* mesh) { delete mesh; }

int mintz_mesh_set_points(mintz_mesh* mesh, size_t num_points, const double* xyz) {
    return guard([&] {
        require(mesh && (xyz || num_points == 0));
        mesh->mesh.setPoints(num_points, xyz);
        return MINTZ_SUCCESS;
    });
}

int mintz_mesh_set_connectivity(mintz_mesh* mesh, size_t num_cells, const int64_t* conn) {
    return guard([&] {
        require(mesh && (conn || num_cells == 0));
        mesh->mesh.setConnectivity(num_cells, conn);
        return MINTZ_SUCCESS;
    });
}

int mintz_mesh_read_vtk(mintz_mesh* mesh, const char* filename) {
    return guard([&] {
        require(mesh && filename);
        mesh->mesh.readVtk(filename);
        return MINTZ_SUCCESS;
    });
}

int mintz_mesh_get_point(const mintz_mesh* mesh, int64_t id, double* xyz) {
    return guard([&] {
        require(mesh && xyz);
        mesh->mesh.point(id, xyz);
        return MINTZ_SUCCESS;
    });
}

int mintz_mesh_write_vtk(const mintz_mesh* mesh, const char* filename) {
    return guard([&] {
        require(mesh && filename);
        mesh->mesh.writeVtk(filename);
        return MINTZ_SUCCESS;
    });
}

int mintz_write_simplices_vtk(const char* filename, int degree, size_t num_simplices,
                              const double* vertices, const double* values,
                              const double* coverage) {
    return guard([&] {
        require(filename && (vertices || num_simplices == 0));
        mintz::writeSimplicesVtk(filename, degree, num_simplices, vertices, values, coverage);
        return MINTZ_SUCCESS;
    });
}

int mintz_mesh_set_quadrature_order(mintz_mesh* mesh, int order) {
    return guard([&] {
        require(mesh);
        mesh->mesh.setQuadratureOrder(order);
        return MINTZ_SUCCESS;
    });
}

int mintz_mesh_set_face_subdivisions(mintz_mesh* mesh, int n) {
    return guard([&] {
        require(mesh);
        mesh->mesh.setFaceSubdivisions(n);
        return MINTZ_SUCCESS;
    });
}

int mintz_mesh_build(mintz_mesh* mesh) {
    return guard([&] {
        require(mesh);
        mesh->mesh.build();
        return MINTZ_SUCCESS;
    });
}

int mintz_mesh_get_number_of_dofs(const mintz_mesh* mesh, int degree, int layout,
                                  int64_t* n) {
    return guard([&] {
        require(mesh && n);
        *n = mesh->mesh.numberOfDofs(degree, toLayout(layout));
        return MINTZ_SUCCESS;
    });
}

int mintz_mesh_get_cell_dofs(const mintz_mesh* mesh, int degree, int64_t cell,
                             int64_t* ids, int* signs) {
    return guard([&] {
        require(mesh);
        mesh->mesh.cellDofs(degree, cell, ids, signs);
        return MINTZ_SUCCESS;
    });
}

int mintz_mesh_get_entity_vertices(const mintz_mesh* mesh, int degree, int64_t id,
                                   int64_t* vertices) {
    return guard([&] {
        require(mesh && vertices);
        mesh->mesh.entityVertices(degree, id, vertices);
        return MINTZ_SUCCESS;
    });
}

int mintz_mesh_compute_weights(const mintz_mesh* mesh, int degree, int layout,
                               size_t num_simplices, const double* vertices,
                               mintz_weights** weights) {
    return guard([&] {
        require(weights);
        *weights = nullptr;
        require(mesh && (vertices || num_simplices == 0));
        auto w = mesh->mesh.computeWeights(degree, num_simplices, vertices, toLayout(layout));
        *weights = new mintz_weights{std::move(w)};
        return MINTZ_SUCCESS;
    });
}

int mintz_mesh_pullback(const mintz_weights* weights, const double* data, double* values,
                        size_t num_values) {
    return pullback(weights, data, values, num_values);
}

int mintz_mesh_pullback_float(const mintz_weights* weights, const float* data, float* values,
                              size_t num_values) {
    return pullback(weights, data, values, num_values);
}

void mintz_weights_del(mintz_weights* weights) { delete weights; }

int mintz_weights_get_sizes(const mintz_weights* weights, size_t* num_simplices,
                            size_t* num_entries) {
    return guard([&] {
        require(weights);
        if (num_simplices) *num_simplices = weights->weights.numberOfSimplices();
        if (num_entries) *num_entries = weights->weights.ids.size();
        return MINTZ_SUCCESS;
    });
}

int mintz_weights_get_arrays(const mintz_weights* weights, const size_t** offsets,
                             const int64_t** ids, const double** values,
                             const double** coverage) {
    return guard([&] {
        require(weights);
        const mintz::Weights& w = weights->weights;
        if (offsets) *offsets = w.offsets.data();
        if (ids) *ids = w.ids.data();
        if (values) *values = w.values.data();
        if (coverage) *coverage = w.coverage.data();
        return MINTZ_SUCCESS;
    });
}

} /* extern "C" */
