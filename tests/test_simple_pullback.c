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

// number of k-simplices in an array of vertex coordinates
#define NUM_SIMPLICES(a, k) (sizeof(a) / sizeof(double) / (3 * ((k) + 1)))

// The fields are the 0-form phi = 1 + 2x + 3y + 4z, its gradient (1-form),
// the flux of the same constant vector c = (2, 3, 4) (2-form) and a constant
// density (3-form). The Whitney elements reproduce all four on a cube.
static const double c[3] = {2, 3, 4};
static const double density = 5;

static double dot(const double* a, const double* b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static double phi(const double* x) { return 1 + dot(c, x); }

static void diff(const double* a, const double* b, double* a_minus_b) {
    for (int i = 0; i < 3; ++i) a_minus_b[i] = a[i] - b[i];
}

static void cross(const double* a, const double* b, double* a_cross_b) {
    a_cross_b[0] = a[1] * b[2] - a[2] * b[1];
    a_cross_b[1] = a[2] * b[0] - a[0] * b[2];
    a_cross_b[2] = a[0] * b[1] - a[1] * b[0];
}

// apply the weights to the field and compare with the exact integrals
static void check_values(const mintz_weights* w, const double* data, const double* exact,
                         size_t n) {
    double values[8];
    const double* coverage;
    CHECK(n <= 8);
    CHECK(mintz_mesh_pullback(w, data, values, n) == MINTZ_SUCCESS);
    CHECK(mintz_weights_get_arrays(w, NULL, NULL, NULL, &coverage) == MINTZ_SUCCESS);
    for (size_t i = 0; i < n; ++i) {
        printf("simplex %zu: value %g exact %g coverage %g\n", i, values[i], exact[i],
               coverage[i]);
        CHECK(fabs(values[i] - exact[i]) < 1e-12);
    }
}

void test0(void) {
    mintz_mesh* mesh = NULL;
    // weights for degrees 0, 1, 2, 3
    mintz_weights* w0 = NULL,  *w1 = NULL, *w2 = NULL, *w3 = NULL;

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
    CHECK(mintz_mesh_new(&mesh) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_set_points(mesh, sizeof(xyz) / sizeof(double) / 3, xyz) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_set_connectivity(mesh, sizeof(cell2node) / sizeof(int64_t) / 8, cell2node) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_build(mesh) == MINTZ_SUCCESS);

    const double target_points[] = {0.1, 0.2, 0.3,
                                    0.9, 0.7, 0.4,
                                    0.6, 0.5, 0.5}; // inside
    CHECK(mintz_mesh_compute_weights(mesh,
                                     /*degree=*/0,
                                     /*layout=*/MINTZ_LAYOUT_UNIQUE,
                                     NUM_SIMPLICES(target_points, 0),
                                     target_points,
                                     &w0) == MINTZ_SUCCESS);
    double data0[8];
    for (int i = 0; i < 8; ++i) data0[i] = phi(&xyz[3 * i]);
    double exact0[3];
    for (int i = 0; i < 3; ++i) exact0[i] = phi(&target_points[3 * i]);
    check_values(w0, data0, exact0, 3);
    mintz_weights_del(w0);

    // 1-form
    // target: two segments of two points each
    const double target_lines[] = {0.1, 0.2, 0.3, 0.9, 0.7, 0.4,   // inside
                                   -0.5, 0.5, 0.5, 0.5, 0.5, 0.5}; // half inside
    CHECK(mintz_mesh_compute_weights(mesh,
                                     /*degree=*/1,
                                     /*layout=*/MINTZ_LAYOUT_UNIQUE,
                                     NUM_SIMPLICES(target_lines, 1),
                                     target_lines,
                                     &w1) == MINTZ_SUCCESS);
    double data1[12];
    for (int64_t e = 0; e < 12; ++e) {
        int64_t v[2];
        CHECK(mintz_mesh_get_entity_vertices(mesh, 1, e, v) == MINTZ_SUCCESS);
        data1[e] = phi(&xyz[3 * v[1]]) - phi(&xyz[3 * v[0]]);
    }
    double exact1[2];
    exact1[0] = phi(&target_lines[3]) - phi(&target_lines[0]);
    exact1[1] = c[0] * 0.5;  // only 0 <= x <= 0.5 is inside
    check_values(w1, data1, exact1, 2);
    mintz_weights_del(w1);

    // 2-form
    const double target_triangles[] = {0.1, 0.2, 0.3, 0.9, 0.2, 0.3, 0.1, 0.8, 0.3,
                                       0.2, 0.2, 0.2, 0.8, 0.3, 0.4, 0.4, 0.7, 0.9};
    CHECK(mintz_mesh_compute_weights(mesh,
                                     /*degree=*/2,
                                     /*layout=*/MINTZ_LAYOUT_UNIQUE,
                                     NUM_SIMPLICES(target_triangles, 2),
                                     target_triangles,
                                     &w2) == MINTZ_SUCCESS);
    double data2[6];
    for (int64_t f = 0; f < 6; ++f) {
        int64_t v[4];
        double d1[3], d2[3], area2[3];  // cross product of the face diagonals
        CHECK(mintz_mesh_get_entity_vertices(mesh, 2, f, v) == MINTZ_SUCCESS);
        diff(&xyz[3 * v[2]], &xyz[3 * v[0]], d1);
        diff(&xyz[3 * v[3]], &xyz[3 * v[1]], d2);
        cross(d1, d2, area2);
        data2[f] = 0.5 * dot(c, area2);
    }
    double exact2[2];
    for (int i = 0; i < 2; ++i) {
        const double* p = &target_triangles[9 * i];
        double a[3], b[3], area2[3];
        diff(&p[3], p, a);
        diff(&p[6], p, b);
        cross(a, b, area2);
        exact2[i] = 0.5 * dot(c, area2);
    }
    check_values(w2, data2, exact2, 2);
    mintz_weights_del(w2);

    // 3-form
    const double target_tetrahedra[] = {
        0.1, 0.1, 0.1, 0.9, 0.2, 0.2, 0.2, 0.8, 0.3, 0.3, 0.3, 0.9,
        0.5, 0.5, 0.5, 0.9, 0.5, 0.5, 0.5, 0.9, 0.5, 0.5, 0.5, 0.9};
    CHECK(mintz_mesh_compute_weights(mesh,
                                     /*degree=*/3,
                                     /*layout=*/MINTZ_LAYOUT_UNIQUE,
                                     NUM_SIMPLICES(target_tetrahedra, 3),
                                     target_tetrahedra,
                                     &w3) == MINTZ_SUCCESS);
    const double data3[1] = {density};  // integral over the unit cube
    double exact3[2];
    for (int i = 0; i < 2; ++i) {
        const double* p = &target_tetrahedra[12 * i];
        double a[3], b[3], d[3], bxd[3];
        diff(&p[3], p, a);
        diff(&p[6], p, b);
        diff(&p[9], p, d);
        cross(b, d, bxd);
        exact3[i] = density * dot(a, bxd) / 6;  // signed volume
    }
    check_values(w3, data3, exact3, 2);
    mintz_weights_del(w3);

    mintz_mesh_del(mesh);
}

int main(void) {
    test0();
    return 0;
}