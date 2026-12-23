/* Pull fields back onto points, segments, triangles and tetrahedra, and write
 * the mesh and the coloured targets to VTK files.
 *
 *     visualize_pullback [mesh.vtu|mesh.vtk] [output directory]
 *
 * Without a mesh file (or with "-"), a warped grid on the unit cube is used.
 * View the output with ParaView or with render_pullback.py.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "mintz.h"

#define CHECK(call)                                                                 \
    do {                                                                            \
        if ((call) != MINTZ_SUCCESS) {                                              \
            fprintf(stderr, "line %d: %s\n", __LINE__, mintz_last_error());         \
            exit(1);                                                                \
        }                                                                           \
    } while (0)

static const double pi = 3.14159265358979323846;

/* bounding box of the mesh; targets and fields are defined relative to it */
static double lo[3], len[3];

static void to_mesh(double s0, double s1, double s2, double* x) {
    x[0] = lo[0] + s0 * len[0];
    x[1] = lo[1] + s1 * len[1];
    x[2] = lo[2] + s2 * len[2];
}

static void to_unit(const double* x, double* s) {
    int i;
    for (i = 0; i < 3; ++i) s[i] = (x[i] - lo[i]) / len[i];
}

static double dot(const double* a, const double* b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static void cross(const double* a, const double* b, double* c) {
    c[0] = a[1] * b[2] - a[2] * b[1];
    c[1] = a[2] * b[0] - a[0] * b[2];
    c[2] = a[0] * b[1] - a[1] * b[0];
}

/* a warped grid of n^3 cells */
static void make_grid(mintz_mesh* mesh, int n) {
    const int m = n + 1;
    double* xyz = malloc(sizeof(double) * 3 * m * m * m);
    int64_t* conn = malloc(sizeof(int64_t) * 8 * n * n * n);
    int i, j, k, c = 0;
    for (k = 0; k < m; ++k)
        for (j = 0; j < m; ++j)
            for (i = 0; i < m; ++i) {
                const double x = (double)i / n, y = (double)j / n, z = (double)k / n;
                const double w = 0.08 * sin(pi * x) * sin(pi * y) * sin(pi * z);
                double* p = &xyz[3 * (i + m * (j + m * k))];
                p[0] = x + w;
                p[1] = y - w;
                p[2] = z + w;
            }
    for (k = 0; k < n; ++k)
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i, c += 8) {
                const int64_t a = i + m * (j + m * k), dy = m, dz = (int64_t)m * m;
                const int64_t ids[8] = {a,      a + 1,      a + 1 + dy,      a + dy,
                                        a + dz, a + 1 + dz, a + 1 + dy + dz, a + dy + dz};
                memcpy(&conn[c], ids, sizeof(ids));
            }
    CHECK(mintz_mesh_set_points(mesh, (size_t)m * m * m, xyz));
    CHECK(mintz_mesh_set_connectivity(mesh, (size_t)n * n * n, conn));
    free(xyz);
    free(conn);
}

/* ---- the source fields, as degrees of freedom on the mesh ---- */

/* 0-form */
static double potential(const double* x) {
    double s[3];
    to_unit(x, s);
    return sin(2 * pi * s[0]) * cos(pi * s[1]) + s[2] - 0.5;
}

/* 1-form F.dx: a swirl about the vertical axis, reversing at mid height */
static void velocity(const double* x, double* f) {
    double s[3];
    to_unit(x, s);
    f[0] = -(s[2] - 0.5) * (s[1] - 0.5);
    f[1] = (s[2] - 0.5) * (s[0] - 0.5);
    f[2] = 0;
}

/* 3-form */
static double density(const double* x) {
    double s[3];
    to_unit(x, s);
    return sin(2 * pi * s[0]) + s[2] - 0.5;
}

static double* make_data(const mintz_mesh* mesh, int degree) {
    static const int tets[6][4] = {{0, 1, 2, 6}, {0, 2, 3, 6}, {0, 3, 7, 6},
                                   {0, 7, 4, 6}, {0, 4, 5, 6}, {0, 5, 1, 6}};
    const double flow[3] = {1, 0.5, 0.25}; /* 2-form: flux of a uniform flow */
    int64_t n, i, v[8];
    double p[8][3];
    double* data;
    int j, k;
    CHECK(mintz_mesh_get_number_of_dofs(mesh, degree, MINTZ_LAYOUT_UNIQUE, &n));
    data = malloc(sizeof(double) * (size_t)n);
    for (i = 0; i < n; ++i) {
        CHECK(mintz_mesh_get_entity_vertices(mesh, degree, i, v));
        for (j = 0; j < (degree == 3 ? 8 : 1 << degree); ++j)
            CHECK(mintz_mesh_get_point(mesh, v[j], p[j]));
        if (degree == 0) {
            data[i] = potential(p[0]);
        } else if (degree == 1) { /* midpoint rule */
            double mid[3], f[3], d[3];
            for (k = 0; k < 3; ++k) {
                mid[k] = 0.5 * (p[0][k] + p[1][k]);
                d[k] = p[1][k] - p[0][k];
            }
            velocity(mid, f);
            data[i] = dot(f, d);
        } else if (degree == 2) {
            double d1[3], d2[3], area2[3];
            for (k = 0; k < 3; ++k) {
                d1[k] = p[2][k] - p[0][k];
                d2[k] = p[3][k] - p[1][k];
            }
            cross(d1, d2, area2);
            data[i] = 0.5 * dot(flow, area2);
        } else { /* density at the centre times the volume */
            double centre[3] = {0, 0, 0}, volume = 0;
            for (j = 0; j < 8; ++j)
                for (k = 0; k < 3; ++k) centre[k] += p[j][k] / 8;
            for (j = 0; j < 6; ++j) {
                double e[3][3], c[3];
                int l;
                for (l = 0; l < 3; ++l)
                    for (k = 0; k < 3; ++k)
                        e[l][k] = p[tets[j][l + 1]][k] - p[tets[j][0]][k];
                cross(e[1], e[2], c);
                volume += dot(e[0], c) / 6;
            }
            data[i] = density(centre) * fabs(volume);
        }
    }
    return data;
}

/* ---- the targets; each returns the number of simplices ---- */

/* points on a tilted plane */
static size_t make_points(double* v) {
    const int n = 15;
    int i, j;
    size_t c = 0;
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i, ++c) {
            const double a = 0.05 + 0.9 * i / (n - 1), b = 0.05 + 0.9 * j / (n - 1);
            to_mesh(a, b, 0.25 + 0.5 * a, &v[3 * c]);
        }
    return c;
}

/* segments of a helix */
static size_t make_segments(double* v) {
    const int n = 90;
    int i, e;
    for (i = 0; i < n; ++i)
        for (e = 0; e < 2; ++e) {
            const double t = (double)(i + e) / n, a = 6 * pi * t;
            to_mesh(0.5 + 0.35 * cos(a), 0.5 + 0.35 * sin(a), 0.08 + 0.84 * t,
                    &v[3 * (2 * i + e)]);
        }
    return (size_t)n;
}

/* a sphere, with outward normals */
static size_t make_triangles(double* v) {
    const int nt = 16, np = 32;
    int i, j, k, t;
    size_t c = 0;
    for (j = 0; j < nt; ++j)
        for (i = 0; i < np; ++i) {
            /* corners of a latitude-longitude quad */
            const int corner[2][3][2] = {{{0, 0}, {0, 1}, {1, 1}}, {{0, 0}, {1, 1}, {1, 0}}};
            for (t = 0; t < 2; ++t) {
                /* the triangles at the poles that have no area are skipped */
                if ((j == 0 && t == 1) || (j == nt - 1 && t == 0)) continue;
                for (k = 0; k < 3; ++k) {
                    const double phi = 2 * pi * (i + corner[t][k][0]) / np;
                    const double theta = pi * (j + corner[t][k][1]) / nt;
                    to_mesh(0.5 + 0.35 * sin(theta) * cos(phi), 0.5 + 0.35 * sin(theta) * sin(phi),
                            0.5 + 0.35 * cos(theta), &v[9 * c + 3 * k]);
                }
                ++c;
            }
        }
    return c;
}

/* separate, positively oriented tetrahedra */
static size_t make_tetrahedra(double* v) {
    const double shape[4][3] = {{-1, -1, -1}, {1, 1, -1}, {1, -1, 1}, {-1, 1, 1}};
    const int n = 4;
    int i, j, k, l;
    size_t c = 0;
    for (k = 0; k < n; ++k)
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i, ++c)
                for (l = 0; l < 4; ++l) {
                    /* swap two vertices to make the volume positive */
                    const int m = l == 2 ? 3 : (l == 3 ? 2 : l);
                    to_mesh((i + 0.5) / n + 0.07 * shape[m][0], (j + 0.5) / n + 0.07 * shape[m][1],
                            (k + 0.5) / n + 0.07 * shape[m][2], &v[12 * c + 3 * l]);
                }
    return c;
}

int main(int argc, char** argv) {
    size_t (*const make[4])(double*) = {make_points, make_segments, make_triangles,
                                        make_tetrahedra};
    const char* dir = argc > 2 ? argv[2] : ".";
    mintz_mesh* mesh = NULL;
    char filename[4096];
    double p[3], hi[3];
    double* vertices = malloc(sizeof(double) * 3 * 4 * 2048);
    int64_t np, i;
    int k, d;

    CHECK(mintz_mesh_new(&mesh));
    if (argc > 1 && strcmp(argv[1], "-") != 0)
        CHECK(mintz_mesh_read_vtk(mesh, argv[1]));
    else
        make_grid(mesh, 4);
    CHECK(mintz_mesh_build(mesh));

    CHECK(mintz_mesh_get_number_of_dofs(mesh, 0, MINTZ_LAYOUT_UNIQUE, &np));
    for (i = 0; i < np; ++i) {
        CHECK(mintz_mesh_get_point(mesh, i, p));
        for (k = 0; k < 3; ++k) {
            if (i == 0 || p[k] < lo[k]) lo[k] = p[k];
            if (i == 0 || p[k] > hi[k]) hi[k] = p[k];
        }
    }
    for (k = 0; k < 3; ++k) len[k] = hi[k] - lo[k];

    snprintf(filename, sizeof(filename), "%s/mesh.vtk", dir);
    CHECK(mintz_mesh_write_vtk(mesh, filename));

    for (d = 0; d <= 3; ++d) {
        const size_t n = make[d](vertices);
        double* data = make_data(mesh, d);
        double* values = malloc(sizeof(double) * n);
        const double* coverage;
        double smallest, largest;
        mintz_weights* weights = NULL;
        size_t c;

        CHECK(mintz_mesh_compute_weights(mesh, d, MINTZ_LAYOUT_UNIQUE, n, vertices, &weights));
        CHECK(mintz_mesh_pullback(weights, data, values, n));
        CHECK(mintz_weights_get_arrays(weights, NULL, NULL, NULL, &coverage));
        snprintf(filename, sizeof(filename), "%s/targets_%d.vtk", dir, d);
        CHECK(mintz_write_simplices_vtk(filename, d, n, vertices, values, coverage));

        smallest = largest = values[0];
        for (c = 1; c < n; ++c) {
            if (values[c] < smallest) smallest = values[c];
            if (values[c] > largest) largest = values[c];
        }
        printf("%d-form: %zu targets, pullback from %g to %g -> %s\n", d, n, smallest, largest,
               filename);
        mintz_weights_del(weights);
        free(values);
        free(data);
    }
    free(vertices);
    mintz_mesh_del(mesh);
    return 0;
}
