/* read the files of tests/data, written by VTK, and check the mesh */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "mintz.h"

#define CHECK(cond)                                                               \
    do {                                                                          \
        if (!(cond)) {                                                            \
            printf("FAIL line %d: %s (%s)\n", __LINE__, #cond, mintz_last_error()); \
            exit(1);                                                              \
        }                                                                         \
    } while (0)

/* all files hold 2 cells on [0,2]x[0,1]x[0,1] */
static void check_mesh(const char* filename) {
    const double tet[] = {0.1, 0.1, 0.1, 1.9, 0.2, 0.2, 0.3, 0.9, 0.3, 0.4, 0.3, 0.9};
    const double line[] = {0.1, 0.2, 0.3, 1.9, 0.7, 0.4};
    int64_t n, i, v[2];
    double data[20], value, a[3], b[3];
    mintz_mesh* mesh = NULL;
    mintz_weights* w = NULL;

    printf("%s\n", filename);
    CHECK(mintz_mesh_new(&mesh) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_read_vtk(mesh, filename) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_build(mesh) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_get_number_of_dofs(mesh, 0, MINTZ_LAYOUT_UNIQUE, &n) == MINTZ_SUCCESS);
    CHECK(n == 12);
    CHECK(mintz_mesh_get_number_of_dofs(mesh, 3, MINTZ_LAYOUT_UNIQUE, &n) == MINTZ_SUCCESS);
    CHECK(n == 2);
    CHECK(mintz_mesh_get_point(mesh, 11, a) == MINTZ_SUCCESS);
    CHECK(a[0] == 2 && a[1] == 1 && a[2] == 1);
    CHECK(mintz_mesh_get_point(mesh, 12, a) == MINTZ_ERROR_ARGUMENT);

    /* the line integral of dx */
    CHECK(mintz_mesh_get_number_of_dofs(mesh, 1, MINTZ_LAYOUT_UNIQUE, &n) == MINTZ_SUCCESS);
    CHECK(n == 20);
    for (i = 0; i < n; ++i) {
        CHECK(mintz_mesh_get_entity_vertices(mesh, 1, i, v) == MINTZ_SUCCESS);
        CHECK(mintz_mesh_get_point(mesh, v[0], a) == MINTZ_SUCCESS);
        CHECK(mintz_mesh_get_point(mesh, v[1], b) == MINTZ_SUCCESS);
        data[i] = b[0] - a[0];
    }
    CHECK(mintz_mesh_compute_weights(mesh, 1, MINTZ_LAYOUT_UNIQUE, 1, line, &w) ==
          MINTZ_SUCCESS);
    CHECK(mintz_mesh_pullback(w, data, &value, 1) == MINTZ_SUCCESS);
    CHECK(fabs(value - 1.8) < 1e-12);
    mintz_weights_del(w);

    /* a tetrahedron across both cells, unit density */
    data[0] = data[1] = 1;
    CHECK(mintz_mesh_compute_weights(mesh, 3, MINTZ_LAYOUT_UNIQUE, 1, tet, &w) ==
          MINTZ_SUCCESS);
    CHECK(mintz_mesh_pullback(w, data, &value, 1) == MINTZ_SUCCESS);
    {
        const double e[3][3] = {{1.8, 0.1, 0.1}, {0.2, 0.8, 0.2}, {0.3, 0.2, 0.8}};
        const double det = e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1]) -
                           e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0]) +
                           e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0]);
        CHECK(fabs(value - det / 6) < 1e-12);
    }
    mintz_weights_del(w);
    mintz_mesh_del(mesh);
}

static void check_error(const char* filename, const char* message) {
    mintz_mesh* mesh = NULL;
    CHECK(mintz_mesh_new(&mesh) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_read_vtk(mesh, filename) == MINTZ_ERROR_MESH);
    CHECK(strstr(mintz_last_error(), message) != NULL);
    mintz_mesh_del(mesh);
}

/* write "content" to a file in the working directory and expect a failure */
static void check_bad_content(const char* content, const char* message) {
    FILE* f = fopen("bad.vtk", "wb");
    CHECK(f != NULL);
    fputs(content, f);
    fclose(f);
    check_error("bad.vtk", message);
    remove("bad.vtk");
}

int main(int argc, char** argv) {
    const char* names[] = {"hex_v42_ascii", "hex_v42_binary", "hex_v51_ascii",
                           "hex_v51_binary", "voxel"};
    char filename[4096];
    int i;
    CHECK(argc == 2);
    for (i = 0; i < 5; ++i) {
        snprintf(filename, sizeof(filename), "%s/%s.vtk", argv[1], names[i]);
        check_mesh(filename);
    }
    snprintf(filename, sizeof(filename), "%s/tetra.vtk", argv[1]);
    check_error(filename, "only hexahedra");
    check_error("no_such_file.vtk", "cannot open");

#define HEADER "# vtk DataFile Version 4.2\ntitle\n"
    check_bad_content("hello\n", "not a legacy VTK file");
    check_bad_content(HEADER "ASCII\nDATASET POLYDATA\n", "expected an UNSTRUCTURED_GRID");
    check_bad_content(HEADER "ASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS 8 double\n0 0 0\n",
                      "expected a number");
    check_bad_content(HEADER "BINARY\nDATASET UNSTRUCTURED_GRID\nPOINTS 8 double\nxx",
                      "unexpected end of file");
    check_bad_content(HEADER "ASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS 1e30 double\n",
                      "impossible array size");
    check_bad_content(HEADER "ASCII\nDATASET UNSTRUCTURED_GRID\nCELLS 1 2\n9 0\n",
                      "inconsistent CELLS");
    printf("read_vtk OK\n");
    return 0;
}
