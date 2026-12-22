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
    const double line[] = {0.1, 0.2, 0.3, 0.9, 0.7, 0.4};
    double data[12], value, coverage, weights[12];
    int64_t ids[12], n, v[2];
    int signs[12], i;
    size_t num;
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
    CHECK(mintz_mesh_integrate(mesh, 1, MINTZ_LAYOUT_UNIQUE, line, data, &value, &coverage) ==
          MINTZ_SUCCESS);
    CHECK(fabs(value - 0.8) < 1e-12);
    CHECK(fabs(coverage - 1) < 1e-12);

    CHECK(mintz_mesh_pullback(mesh, 1, MINTZ_LAYOUT_UNIQUE, line, 0, NULL, NULL, &num, NULL) ==
          MINTZ_ERROR_CAPACITY);
    CHECK(num == 12);
    CHECK(mintz_mesh_pullback(mesh, 1, MINTZ_LAYOUT_UNIQUE, line, 12, ids, weights, &num,
                              &coverage) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_pullback(mesh, 4, MINTZ_LAYOUT_UNIQUE, line, 12, ids, weights, &num,
                              NULL) == MINTZ_ERROR_ARGUMENT);
    mintz_mesh_del(mesh);
    printf("C API OK\n");
    return 0;
}
