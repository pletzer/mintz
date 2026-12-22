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

void test0(void) {
    mintz_mesh* mesh = NULL;
    mintz_weights* w = NULL;

    // one cell, 8 vertices, 12 edges, 6 faces, 1 cell
    const double xyz[] = {0, 0, 0, 
                          1, 0, 0, 
                          1, 1, 0, 
                          0, 1, 0,
                          0, 0, 1, 
                          1, 0, 1, 
                          1, 1, 1, 
                          0, 1, 1};
    const int64_t cell2node[] = {0, 1, 2, 3, 4, 5, 6, 7};
    // two segments of two points each
    const double lines[] = {0.1, 0.2, 0.3, 0.9, 0.7, 0.4,   // inside
                            -0.5, 0.5, 0.5, 0.5, 0.5, 0.5}; // half inside
    CHECK(mintz_mesh_new(&mesh) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_set_points(mesh, sizeof(xyz) / sizeof(double) / 3, xyz) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_set_connectivity(mesh, sizeof(cell2node) / sizeof(int64_t) / 8, cell2node) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_build(mesh) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_compute_weights(mesh,
                                     /*degree=*/1,
                                     /*layout=*/MINTZ_LAYOUT_UNIQUE,
                                     /*num_simplices=*/2,
                                     lines,
                                     &w) == MINTZ_SUCCESS);
    mintz_weights_del(w);
    mintz_mesh_del(mesh);
}

int main(void) {
    test0();
    return 0;
}