/* C interface of mintz. See docs/design.md for the conventions.
 *
 * Every function returns MINTZ_SUCCESS or an error code; the message of the
 * last error of the calling thread is returned by mintz_last_error().
 * Queries on a built mesh are thread safe.
 */
#ifndef MINTZ_H
#define MINTZ_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct mintz_mesh mintz_mesh;

enum {
    MINTZ_SUCCESS = 0,
    MINTZ_ERROR_ARGUMENT = 1,
    MINTZ_ERROR_MESH = 2,
    MINTZ_ERROR_CAPACITY = 3
};

enum {
    MINTZ_LAYOUT_UNIQUE = 0,       /* one DOF per mesh entity */
    MINTZ_LAYOUT_CELL_BY_CELL = 1  /* data[cell*n + local], n = 8, 12, 6, 1 */
};

const char* mintz_last_error(void);

int mintz_mesh_new(mintz_mesh** mesh);
void mintz_mesh_del(mintz_mesh* mesh);

/* the arrays are copied */
int mintz_mesh_set_points(mintz_mesh* mesh, size_t num_points, const double* xyz);
int mintz_mesh_set_connectivity(mintz_mesh* mesh, size_t num_cells, const int64_t* conn);
int mintz_mesh_set_quadrature_order(mintz_mesh* mesh, int order);
int mintz_mesh_set_face_subdivisions(mintz_mesh* mesh, int n);
int mintz_mesh_build(mintz_mesh* mesh);

/* length of a data array of a k-form, degree = 0..3 */
int mintz_mesh_get_number_of_dofs(const mintz_mesh* mesh, int degree, int layout,
                                  int64_t* n);
/* unique ids and orientation signs of a cell's 8, 12, 6 or 1 DOFs;
 * ids or signs may be NULL */
int mintz_mesh_get_cell_dofs(const mintz_mesh* mesh, int degree, int64_t cell,
                             int64_t* ids, int* signs);
/* 1, 2, 4 or 8 vertex ids of a unique entity, in its orientation */
int mintz_mesh_get_entity_vertices(const mintz_mesh* mesh, int degree, int64_t id,
                                   int64_t* vertices);

/* Weights of the integral of the interpolated k-form over a k-simplex with
 * vertices[3*(degree+1)]. On input "capacity" is the length of ids and weights;
 * *num is set to the number of weights. If that exceeds the capacity, nothing is
 * copied and MINTZ_ERROR_CAPACITY is returned. coverage (may be NULL) is the
 * fraction of the simplex inside the mesh. */
int mintz_mesh_pullback(const mintz_mesh* mesh, int degree, int layout,
                        const double* vertices, size_t capacity, int64_t* ids,
                        double* weights, size_t* num, double* coverage);

/* pullback applied to a field: *value = sum of weight * data[id] */
int mintz_mesh_integrate(const mintz_mesh* mesh, int degree, int layout,
                         const double* vertices, const double* data, double* value,
                         double* coverage);

#ifdef __cplusplus
}
#endif

#endif /* MINTZ_H */
