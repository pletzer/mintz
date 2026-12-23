// Writers of legacy VTK files, for visualisation.
#pragma once
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace mintz {

// write an unstructured grid of hexahedra
void writeHexahedra(const std::string& filename, const std::vector<double>& xyz,
                    const std::vector<std::int64_t>& conn);

} // namespace mintz
