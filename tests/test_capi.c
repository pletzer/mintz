/* a single unit cube driven through the C API */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "mintz.h"

#define CHECK(cond)                                                               \
    do {                                                                          \
        if (!(cond)) {                                                            \
            printf("FAIL line %d: %s (%s)\n", __LINE__, #cond, mintz_last_error()); \
            exit(1);                                                              \
        }                                                                         \
    } while (0)

int main(void) {
    const double xyz[] = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0,
                          0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1};
    const int64_t conn[] = {0, 1, 2, 3, 4, 5, 6, 7};
    /* two segments: one inside, one half outside */
    const double lines[] = {0.1, 0.2, 0.3, 0.9, 0.7, 0.4, -0.5, 0.5, 0.5, 0.5, 0.5, 0.5};
    double data[12], values[2];
    float float_data[12], float_values[2];
    int64_t ids[12], n, v[2];
    int signs[12], i;
    size_t num_simplices, num_entries;
    const size_t* offsets;
    const int64_t* weight_ids;
    const double* weights;
    const double* coverage;
    mintz_weights* w = NULL;
    mintz_mesh* mesh = NULL;

    CHECK(mintz_mesh_new(&mesh) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_build(NULL) == MINTZ_ERROR_ARGUMENT);
    CHECK(mintz_mesh_set_points(mesh, 8, xyz) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_set_connectivity(mesh, 1, conn) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_get_number_of_dofs(mesh, 1, MINTZ_LAYOUT_UNIQUE, &n) != MINTZ_SUCCESS);
    CHECK(mintz_mesh_build(mesh) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_get_number_of_dofs(mesh, 1, MINTZ_LAYOUT_UNIQUE, &n) == MINTZ_SUCCESS);
    CHECK(n == 12);

    /* edge data of the 1-form dx: difference of x between the edge's ends */
    CHECK(mintz_mesh_get_cell_dofs(mesh, 1, 0, ids, signs) == MINTZ_SUCCESS);
    for (i = 0; i < 12; ++i) {
        CHECK(mintz_mesh_get_entity_vertices(mesh, 1, ids[i], v) == MINTZ_SUCCESS);
        data[ids[i]] = xyz[3 * v[1]] - xyz[3 * v[0]];
    }
    CHECK(mintz_mesh_compute_weights(mesh, 1, MINTZ_LAYOUT_UNIQUE, 2, lines, &w) ==
          MINTZ_SUCCESS);
    CHECK(mintz_weights_get_sizes(w, &num_simplices, &num_entries) == MINTZ_SUCCESS);
    CHECK(num_simplices == 2);
    CHECK(mintz_weights_get_arrays(w, &offsets, &weight_ids, &weights, &coverage) ==
          MINTZ_SUCCESS);
    CHECK(offsets[0] == 0 && offsets[2] == num_entries);
    CHECK(fabs(coverage[0] - 1) < 1e-12 && fabs(coverage[1] - 0.5) < 1e-12);
    CHECK(mintz_mesh_pullback(w, data, values, 1) == MINTZ_ERROR_ARGUMENT);
    CHECK(mintz_mesh_pullback(w, data, values, 2) == MINTZ_SUCCESS);
    CHECK(fabs(values[0] - 0.8) < 1e-12 && fabs(values[1] - 0.5) < 1e-12);

    /* the same field in single precision */
    for (i = 0; i < 12; ++i) float_data[i] = (float)data[i];
    CHECK(mintz_mesh_pullback_float(w, float_data, float_values, 1) == MINTZ_ERROR_ARGUMENT);
    CHECK(mintz_mesh_pullback_float(w, NULL, float_values, 2) == MINTZ_ERROR_ARGUMENT);
    CHECK(mintz_mesh_pullback_float(w, float_data, float_values, 2) == MINTZ_SUCCESS);
    CHECK(fabs(float_values[0] - 0.8) < 1e-6 && fabs(float_values[1] - 0.5) < 1e-6);
    mintz_weights_del(w);

    CHECK(mintz_mesh_compute_weights(mesh, 4, MINTZ_LAYOUT_UNIQUE, 1, lines, &w) ==
          MINTZ_ERROR_ARGUMENT);
    CHECK(w == NULL);
    mintz_mesh_del(mesh);
    printf("C API OK\n");
    return 0;
}
