// Reader of the legacy VTK format, DATASET UNSTRUCTURED_GRID.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace mintz {

// Read the points and the cells of a legacy .vtk file (ASCII or binary, file
// versions with and without OFFSETS/CONNECTIVITY). All cells must be
// VTK_HEXAHEDRON or VTK_VOXEL; voxels are renumbered as hexahedra. "conn" gets
// 8 vertex ids per cell. Point, cell and field data are ignored.
// Throws std::runtime_error.
void readVtk(const std::string& filename, std::vector<double>& xyz,
             std::vector<std::int64_t>& conn);

} // namespace mintz
