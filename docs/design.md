# mintz design

## What is computed

Given a k-form known by its degrees of freedom (DOFs) on an unstructured
hexahedral mesh, and a k-dimensional simplex (point, segment, triangle,
tetrahedron), mintz computes the integral of the interpolated form over the
simplex. This is done in two steps:

1. `compute_weights` takes a collection of simplices and returns sparse weights,
   one row per simplex. This is the geometric, expensive part.
2. `pullback` applies the weights to a field and returns one number per simplex:
   `value = sum_i weight[i] * data[id[i]]`. The field, and the result, can be in
   double or single precision (sums are accumulated in double). Mesh points,
   simplices and weights are always double.

The simplex is straight in the coordinate system the mesh points are given in.
Any coordinate system can be used; periodicity and folding are not handled.
Integrals of forms need no metric.

## Cells

VTK_HEXAHEDRON node order. Each cell is the trilinear image of the reference
cube [0,1]^3, node 0 at (0,0,0), node 1 at (1,0,0), node 3 at (0,1,0), node 4
at (0,0,1). The mesh must be conforming (no hanging nodes), with non-collapsed,
non-inverted cells. Poles and degenerate hexahedra are out of scope for now.

## Degrees of freedom (lowest order Whitney)

| k | DOF is                        | per cell |
|---|-------------------------------|----------|
| 0 | value at a vertex             | 8        |
| 1 | line integral along an edge   | 12       |
| 2 | flux through a face           | 6        |
| 3 | integral over a cell          | 1        |

### Local (cell) conventions

Edges use the vtkHexahedron numbering. Each is oriented along the increasing
reference coordinate:

    (0,1) (1,2) (3,2) (0,3) (4,5) (5,6) (7,6) (4,7) (0,4) (1,5) (3,7) (2,6)

Faces use the vtkHexahedron numbering: x-, x+, y-, y+, z-, z+. The positive
normal is +xi, +eta or +zeta (NOT outward).

### Unique (mesh) conventions

* Edge: oriented from the lower to the higher vertex id.
* Face: the vertex cycle starts at the lowest vertex id and proceeds to the
  smaller of its two neighbours; the normal follows the right hand rule.
* Cell (3-form): positive volume in the coordinate system.

Edges and faces are numbered in order of first appearance when looping over
cells and local indices.

### Two data layouts

* `UNIQUE`: one value per mesh edge/face, in the unique orientation.
* `CELL_BY_CELL`: `data[cell * n + local]`, n = 8, 12, 6, 1, in the local
  orientation. Shared DOFs are duplicated, as in mint. No global edge or face
  numbering is needed by the caller. (For 3-forms the value has the positive
  volume orientation.)

## Geometry

Each face is replaced by a fan of triangles around its centre (4 triangles for a
planar face; 4 n^2 for a non-planar face, n = `face_subdivisions`). A cell is the
union of the tetrahedra joining its centre to those triangles. Neighbouring
cells share the face triangles, so there are no gaps or overlaps.
This assumes each cell is star shaped with respect to its centre, which is not
checked.

The target simplex is clipped against every candidate tetrahedron (found with a
bounding volume hierarchy searched with the simplex itself, not its bounding
box). Each piece is integrated by Gauss quadrature, with
the point mapped back to reference coordinates by Newton's method.

First, each vertex of the simplex within 1e-9 (of the mesh's bounding box
diagonal) of a tetrahedron face is moved onto it, and onto the edge or corner
where such faces meet. Clipping then uses a tolerance at the rounding level.
This way all faces through an edge agree about a vertex which is very close to
it. Values can change by a relative amount of about 1e-9 as a consequence.

A piece lying exactly in a face shared by two tetrahedra is assigned to one of
them by symbolic perturbation: the simplex is imagined shifted by an
infinitesimal vector. If the simplex lies on the domain boundary, the shift
points inwards (the sum of the inward normals of the boundary faces it lies in),
otherwise in a generic direction. Since one shift is used for all tetrahedra,
nothing is counted twice. On a non-convex domain, a simplex lying in boundary
faces which face opposite ways can be only partly covered.

A singular simplex (smallest height within the tolerance, e.g. coincident,
aligned or coplanar points) gets no weights, so its pullback is zero. Its
coverage is also reported as zero.

The library also returns the *coverage*, the fraction of the simplex's measure
lying inside the mesh.

## Accuracy

* Planar faces: the clipping is exact. The only error is quadrature, which is
  exact for parallelepiped cells and converges quickly with `quadrature_order`
  otherwise.
* Non-planar faces: there is also a geometric error which decreases as
  `face_subdivisions` increases. It limits how well Stokes' theorem holds.

* The tolerances are absolute, set from the diagonal of the mesh's bounding box. Coordinates whose units differ by many
  orders of magnitude should be rescaled.

`tests/test_coordinates.cpp` checks coordinate independence: the same fields and
targets give results on a rectilinear grid and in warped coordinates which
converge to each other at about second order.

## Later

* MPI: partition cells; DOF ids become global ids; a pullback is the sum of the
  local contributions, with ghost cells needed for the tie-breaking rule.
* Higher order elements.
* Python bindings on top of the C API.
