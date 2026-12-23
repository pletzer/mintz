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

    /* write and read back */
    {
        mintz_mesh* copy = NULL;
        double p[3], q[3];
        int64_t ids[8], ids2[8];
        int c, k;
        CHECK(mintz_mesh_write_vtk(mesh, "copy.vtk") == MINTZ_SUCCESS);
        CHECK(mintz_mesh_new(&copy) == MINTZ_SUCCESS);
        CHECK(mintz_mesh_read_vtk(copy, "copy.vtk") == MINTZ_SUCCESS);
        CHECK(mintz_mesh_build(copy) == MINTZ_SUCCESS);
        for (c = 0; c < 12; ++c) {
            CHECK(mintz_mesh_get_point(mesh, c, p) == MINTZ_SUCCESS);
            CHECK(mintz_mesh_get_point(copy, c, q) == MINTZ_SUCCESS);
            CHECK(p[0] == q[0] && p[1] == q[1] && p[2] == q[2]);
        }
        for (c = 0; c < 2; ++c) {
            CHECK(mintz_mesh_get_cell_dofs(mesh, 0, c, ids, NULL) == MINTZ_SUCCESS);
            CHECK(mintz_mesh_get_cell_dofs(copy, 0, c, ids2, NULL) == MINTZ_SUCCESS);
            for (k = 0; k < 8; ++k) CHECK(ids[k] == ids2[k]);
        }
        mintz_mesh_del(copy);
        remove("copy.vtk");
    }
    mintz_mesh_del(mesh);
}

/* two pieces, one cell each, with their own point numbering */
static void check_two_pieces(void) {
    const char* piece =
        "<Piece NumberOfPoints='8' NumberOfCells='1'><Points>"
        "<DataArray type='Float32' NumberOfComponents='3' format='ascii'>"
        "0 0 %d 1 0 %d 1 1 %d 0 1 %d 0 0 %d 1 0 %d 1 1 %d 0 1 %d</DataArray></Points><Cells>"
        "<DataArray type='Int32' Name='connectivity' format='ascii'>0 1 2 3 4 5 6 7</DataArray>"
        "<DataArray type='Int32' Name='offsets' format='ascii'>8</DataArray>"
        "<DataArray type='UInt8' Name='types' format='ascii'>12</DataArray></Cells></Piece>";
    mintz_mesh* mesh = NULL;
    int64_t n, ids[8];
    int z;
    FILE* f = fopen("pieces.vtu", "wb");
    CHECK(f != NULL);
    fputs("<?xml version='1.0'?>\n<!-- two pieces -->\n"
          "<VTKFile type='UnstructuredGrid'><UnstructuredGrid>", f);
    for (z = 0; z < 2; ++z)
        fprintf(f, piece, z, z, z, z, z + 1, z + 1, z + 1, z + 1);
    fputs("</UnstructuredGrid></VTKFile>\n", f);
    fclose(f);
    CHECK(mintz_mesh_new(&mesh) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_read_vtk(mesh, "pieces.vtu") == MINTZ_SUCCESS);
    CHECK(mintz_mesh_build(mesh) == MINTZ_SUCCESS);
    CHECK(mintz_mesh_get_number_of_dofs(mesh, 0, MINTZ_LAYOUT_UNIQUE, &n) == MINTZ_SUCCESS);
    CHECK(n == 16);
    CHECK(mintz_mesh_get_cell_dofs(mesh, 0, 1, ids, NULL) == MINTZ_SUCCESS);
    CHECK(ids[0] == 8 && ids[7] == 15);
    mintz_mesh_del(mesh);
    remove("pieces.vtu");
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
    const char* names[] = {"hex_v42_ascii.vtk",       "hex_v42_binary.vtk",
                           "hex_v51_ascii.vtk",       "hex_v51_binary.vtk",
                           "voxel.vtk",               "ascii.vtu",
                           "binary.vtu",              "appended_base64.vtu",
                           "appended_raw.vtu",        "appended_raw_bigendian.vtu"};
    const char* compressed[] = {"binary_zlib.vtu", "appended_base64_zlib.vtu",
                                "appended_raw_zlib_blocks.vtu", "voxel.vtu"};
    char filename[4096];
    int i, zlib;
    CHECK(argc == 3);
    zlib = strcmp(argv[2], "zlib") == 0;
    for (i = 0; i < 10; ++i) {
        snprintf(filename, sizeof(filename), "%s/%s", argv[1], names[i]);
        check_mesh(filename);
    }
    for (i = 0; i < 4; ++i) {
        snprintf(filename, sizeof(filename), "%s/%s", argv[1], compressed[i]);
        if (zlib)
            check_mesh(filename);
        else
            check_error(filename, "built without zlib");
    }
    snprintf(filename, sizeof(filename), "%s/lz4.vtu", argv[1]);
    check_error(filename, "unsupported compressor");
    snprintf(filename, sizeof(filename), "%s/tetra.vtu", argv[1]);
    check_error(filename, "only hexahedra");
    check_two_pieces();
    snprintf(filename, sizeof(filename), "%s/tetra.vtk", argv[1]);
    check_error(filename, "only hexahedra");
    check_error("no_such_file.vtk", "cannot open");

#define HEADER "# vtk DataFile Version 4.2\ntitle\n"
    check_bad_content("hello\n", "not a legacy VTK file");
    check_bad_content("<VTKFile type='PolyData'></VTKFile>", "expected an UnstructuredGrid");
    check_bad_content("<VTKFile type='UnstructuredGrid'><UnstructuredGrid>", "no piece");
    check_bad_content("<VTKFile type='UnstructuredGrid'><Piece NumberOfPoints='1' "
                      "NumberOfCells='1'></Piece></VTKFile>", "missing");
    check_bad_content("<VTKFile type='UnstructuredGrid'><Piece NumberOfPoints='1' "
                      "NumberOfCells='0'><Points><DataArray type='Float64' format='binary'>"
                      "AAAA</DataArray></Points></Piece></VTKFile>", "end of base64");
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
