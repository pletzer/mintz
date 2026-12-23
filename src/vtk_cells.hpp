// Shared by the readers of the two VTK file formats.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace mintz {

// Convert VTK cells to 8 vertex ids per hexahedron, appending to "conn". The
// vertices of cell c are ids[offsets[c] .. offsets[c+1]); types[c] must be
// VTK_HEXAHEDRON or VTK_VOXEL. "firstPoint" is added to the ids, which must lie
// in [0, numPoints). Throws std::runtime_error, mentioning "name".
void appendHexahedra(const std::string& name, const std::vector<std::int64_t>& types,
                     const std::vector<std::int64_t>& offsets,
                     const std::vector<std::int64_t>& ids, std::int64_t firstPoint,
                     std::int64_t numPoints, std::vector<std::int64_t>& conn);

// legacy .vtk and XML .vtu readers of the content of a file
void parseLegacyVtk(std::string text, const std::string& name, std::vector<double>& xyz,
                    std::vector<std::int64_t>& conn);
void parseVtu(const std::string& text, const std::string& name, std::vector<double>& xyz,
              std::vector<std::int64_t>& conn);

} // namespace mintz
