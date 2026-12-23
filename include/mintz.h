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
typedef struct mintz_weights mintz_weights;

enum {
    MINTZ_SUCCESS = 0,
    MINTZ_ERROR_ARGUMENT = 1,
    MINTZ_ERROR_MESH = 2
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
/* Set the points and connectivity from an unstructured grid of hexahedra or
 * voxels, in an XML .vtu or legacy .vtk file. Data arrays are ignored.
 * Call mintz_mesh_build afterwards. */
int mintz_mesh_read_vtk(mintz_mesh* mesh, const char* filename);
/* write the points and cells to a legacy .vtk file */
int mintz_mesh_write_vtk(const mintz_mesh* mesh, const char* filename);
int mintz_mesh_set_quadrature_order(mintz_mesh* mesh, int order);
int mintz_mesh_set_face_subdivisions(mintz_mesh* mesh, int n);
int mintz_mesh_build(mintz_mesh* mesh);

/* length of a data array of a k-form, degree = 0..3 */
int mintz_mesh_get_number_of_dofs(const mintz_mesh* mesh, int degree, int layout,
                                  int64_t* n);
/* the 3 coordinates of a vertex */
int mintz_mesh_get_point(const mintz_mesh* mesh, int64_t id, double* xyz);
/* unique ids and orientation signs of a cell's 8, 12, 6 or 1 DOFs;
 * ids or signs may be NULL */
int mintz_mesh_get_cell_dofs(const mintz_mesh* mesh, int degree, int64_t cell,
                             int64_t* ids, int* signs);
/* 1, 2, 4 or 8 vertex ids of a unique entity, in its orientation */
int mintz_mesh_get_entity_vertices(const mintz_mesh* mesh, int degree, int64_t id,
                                   int64_t* vertices);

/* Compute the weights of the integrals of the interpolated k-form over
 * num_simplices k-simplices; vertices holds num_simplices*(degree+1)*3 values.
 * A singular simplex (e.g. three aligned points for a triangle) gets no
 * weights, hence a zero pullback, and zero coverage.
 * Free the result with mintz_weights_del. */
int mintz_mesh_compute_weights(const mintz_mesh* mesh, int degree, int layout,
                               size_t num_simplices, const double* vertices,
                               mintz_weights** weights);

/* Apply the weights to a field: values[i] is the integral over simplex i.
 * num_values must equal the number of simplices. */
int mintz_mesh_pullback(const mintz_weights* weights, const double* data,
                        double* values, size_t num_values);
/* the same for a field in single precision; sums are accumulated in double */
int mintz_mesh_pullback_float(const mintz_weights* weights, const float* data,
                              float* values, size_t num_values);

void mintz_weights_del(mintz_weights* weights);

/* number of simplices and total number of non-zero entries; either may be NULL */
int mintz_weights_get_sizes(const mintz_weights* weights, size_t* num_simplices,
                            size_t* num_entries);

/* Read-only arrays owned by "weights", any of which may be NULL. Simplex i has
 * the entries offsets[i] <= j < offsets[i+1] (offsets has num_simplices+1
 * values); ids and values have num_entries values; coverage[i] is the fraction
 * of simplex i inside the mesh. */
int mintz_weights_get_arrays(const mintz_weights* weights, const size_t** offsets,
                             const int64_t** ids, const double** values,
                             const double** coverage);

/* For visualisation: write k-simplices, vertices[num_simplices*(degree+1)*3],
 * to a legacy .vtk file with the cell data "pullback" (from values) and
 * "coverage"; values or coverage may be NULL. */
int mintz_write_simplices_vtk(const char* filename, int degree, size_t num_simplices,
                              const double* vertices, const double* values,
                              const double* coverage);

#ifdef __cplusplus
}
#endif

#endif /* MINTZ_H */
