# mintz

[![CI](https://github.com/pletzer/mintz/actions/workflows/ci.yml/badge.svg)](https://github.com/pletzer/mintz/actions/workflows/ci.yml)

mimetic interpolation in 3d

Integrates discrete 0, 1, 2 and 3-forms, defined on an unstructured mesh of
hexahedra, over points, line segments, triangles and tetrahedra. Lowest order
Whitney elements. C++17 with a C API. The only dependency, zlib, is optional.

## Build and test

```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

## Use

```c
#include "mintz.h"

mintz_mesh* mesh;
mintz_mesh_new(&mesh);
mintz_mesh_set_points(mesh, num_points, xyz);        /* 3 values per point */
mintz_mesh_set_connectivity(mesh, num_cells, conn);  /* 8 ids per cell, VTK order */
mintz_mesh_build(mesh);

/* geometry: weights for the flux of a 2-form through two triangles */
double triangles[18] = {0.1, 0.1, 0.1,  0.9, 0.1, 0.1,  0.1, 0.9, 0.5,
                        0.9, 0.1, 0.1,  0.9, 0.9, 0.5,  0.1, 0.9, 0.5};
mintz_weights* weights;
mintz_mesh_compute_weights(mesh, 2, MINTZ_LAYOUT_UNIQUE, 2, triangles, &weights);

/* arithmetic, for every field: data has one value per mesh face */
double flux[2];
mintz_mesh_pullback(weights, data, flux, 2);
/* or mintz_mesh_pullback_float for a field and results in single precision */

mintz_weights_del(weights);
mintz_mesh_del(mesh);
```

A mesh can also be read from a file, instead of setting points and connectivity:

```c
mintz_mesh_read_vtk(mesh, "grid.vtu");  /* .vtu or legacy .vtk unstructured grid */
mintz_mesh_build(mesh);
```

Cells must be hexahedra or voxels, and data arrays in the file are ignored.
Compressed `.vtu` files need zlib (found by CMake if present); only zlib
compression is supported, not LZ4 or LZMA. Parallel `.pvtu` files are not read.

`mintz_weights_get_arrays` gives access to the weights in compressed row form, e.g.
to assemble a regridding matrix, and to the fraction of each simplex that lies
inside the mesh. Parts outside contribute nothing. Check the return codes; `mintz_last_error()` describes the last failure.

## Visualise

`visualize_pullback` pulls fields back onto points, segments, triangles and
tetrahedra, and writes the mesh and the targets, with their pullback values, to
VTK files. Open them in ParaView, or use the script (needs `pip install vtk`):

```bash
./build/visualize_pullback - build
python examples/render_pullback.py build
```

Replace `-` by a `.vtu` or `.vtk` file to use your own mesh.

![pullback of 0, 1, 2 and 3-forms](docs/pullback.png)

To look at your own targets, write them with `mintz_write_simplices_vtk` and the
mesh with `mintz_mesh_write_vtk`.

## Conventions and accuracy

See [docs/design.md](docs/design.md). In short, simplices are straight in the
coordinates of the mesh points, and results are accurate to round-off on meshes
with planar faces. With non-planar faces there is a geometric error, controlled
by `mintz_mesh_set_face_subdivisions`.
