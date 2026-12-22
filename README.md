# mintz
mimetic interpolation in 3d

Integrates discrete 0, 1, 2 and 3-forms, defined on an unstructured mesh of
hexahedra, over points, line segments, triangles and tetrahedra. Lowest order
Whitney elements. C++17 with a C API, no dependencies.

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

/* flux of a 2-form through a triangle; data has one value per mesh face */
double value, coverage;
double triangle[9] = {0.1, 0.1, 0.1,  0.9, 0.1, 0.1,  0.1, 0.9, 0.5};
mintz_mesh_integrate(mesh, 2, MINTZ_LAYOUT_UNIQUE, triangle, data, &value, &coverage);

mintz_mesh_del(mesh);
```

`mintz_mesh_pullback` returns the weights instead, e.g. to assemble a regridding
matrix. Check the return codes; `mintz_last_error()` describes the last failure.

## Conventions and accuracy

See [docs/design.md](docs/design.md). In short, simplices are straight in the
coordinates of the mesh points, and results are accurate to round-off on meshes
with planar faces. With non-planar faces there is a geometric error, controlled
by `mintz_mesh_set_face_subdivisions`.
