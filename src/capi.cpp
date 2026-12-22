#include "mintz.h"

#include <algorithm>
#include <new>
#include <stdexcept>
#include <string>

#include "mintz/Mesh.hpp"

struct mintz_mesh {
    mintz::Mesh mesh;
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

int mintz_mesh_pullback(const mintz_mesh* mesh, int degree, int layout,
                        const double* vertices, size_t capacity, int64_t* ids,
                        double* weights, size_t* num, double* coverage) {
    return guard([&] {
        require(mesh && vertices && num && (capacity == 0 || (ids && weights)));
        const mintz::Weights w = mesh->mesh.pullback(degree, vertices, toLayout(layout));
        *num = w.ids.size();
        if (coverage) *coverage = w.coverage;
        if (w.ids.size() > capacity)
            return fail(MINTZ_ERROR_CAPACITY, "mintz: weight arrays are too small");
        std::copy(w.ids.begin(), w.ids.end(), ids);
        std::copy(w.values.begin(), w.values.end(), weights);
        return int(MINTZ_SUCCESS);
    });
}

int mintz_mesh_integrate(const mintz_mesh* mesh, int degree, int layout,
                         const double* vertices, const double* data, double* value,
                         double* coverage) {
    return guard([&] {
        require(mesh && vertices && data && value);
        const mintz::Weights w = mesh->mesh.pullback(degree, vertices, toLayout(layout));
        double sum = 0;
        for (size_t i = 0; i < w.ids.size(); ++i) sum += w.values[i] * data[w.ids[i]];
        *value = sum;
        if (coverage) *coverage = w.coverage;
        return MINTZ_SUCCESS;
    });
}

} /* extern "C" */
