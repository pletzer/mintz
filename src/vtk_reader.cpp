#include "vtk_reader.hpp"
#include "vtk_cells.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <utility>

namespace mintz {
namespace {

class Parser {
public:
    Parser(std::string text, std::string name) : text_(std::move(text)), name_(std::move(name)) {}

    [[noreturn]] void fail(const std::string& what) const {
        throw std::runtime_error("mintz: " + name_ + ": " + what);
    }

    // rest of the current line, without the end of line characters
    std::string line() {
        const std::size_t end = std::min(text_.find('\n', pos_), text_.size());
        std::string s = text_.substr(pos_, end - pos_);
        pos_ = std::min(end + 1, text_.size());
        if (!s.empty() && s.back() == '\r') s.pop_back();
        return s;
    }

    // next white space delimited word, empty at the end of the file
    std::string word() {
        while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_]))) ++pos_;
        const std::size_t begin = pos_;
        while (pos_ < text_.size() && !std::isspace(static_cast<unsigned char>(text_[pos_]))) ++pos_;
        return text_.substr(begin, pos_ - begin);
    }

    std::string keyword() {
        std::string s = word();
        for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        return s;
    }

    double number() {
        const std::string s = word();
        char* end = nullptr;
        const double x = std::strtod(s.c_str(), &end);
        if (s.empty() || *end != '\0') fail("expected a number, got \"" + s + "\"");
        return x;
    }

    std::size_t tell() const { return pos_; }
    void seek(std::size_t pos) { pos_ = pos; }

    // a number of items; each item takes at least one byte of the file
    std::size_t count() {
        const double x = number();
        if (!(x >= 0 && x <= static_cast<double>(text_.size()))) fail("impossible array size");
        return static_cast<std::size_t>(x);
    }

    // read n values of the VTK type "type"
    template <class T>
    std::vector<T> array(std::size_t n, const std::string& type, bool binary) {
        std::vector<T> a(n);
        if (!binary) {
            for (T& x : a) x = static_cast<T>(number());
            return a;
        }
        line();  // the data start after the header line
        if (type == "FLOAT") get<float, std::uint32_t>(a);
        else if (type == "DOUBLE") get<double, std::uint64_t>(a);
        else if (type == "INT" || type == "VTKTYPEINT32" || type == "VTKIDTYPE")
            get<std::int32_t, std::uint32_t>(a);
        else if (type == "UNSIGNED_INT" || type == "VTKTYPEUINT32") get<std::uint32_t, std::uint32_t>(a);
        else if (type == "LONG" || type == "VTKTYPEINT64") get<std::int64_t, std::uint64_t>(a);
        else if (type == "UNSIGNED_LONG" || type == "VTKTYPEUINT64") get<std::uint64_t, std::uint64_t>(a);
        else fail("unsupported data type " + type);
        return a;
    }

private:
    // big endian values of type S, U is the unsigned integer of the same size
    template <class S, class U, class T>
    void get(std::vector<T>& a) {
        static_assert(sizeof(S) == sizeof(U), "size mismatch");
        if (a.size() > (text_.size() - pos_) / sizeof(S)) fail("unexpected end of file");
        for (T& x : a) {
            U bits = 0;
            for (std::size_t i = 0; i < sizeof(U); ++i)
                bits = static_cast<U>((bits << 8) | static_cast<unsigned char>(text_[pos_++]));
            S value;
            std::memcpy(&value, &bits, sizeof(S));
            x = static_cast<T>(value);
        }
    }

    std::string text_, name_;
    std::size_t pos_ = 0;
};

} // namespace

void parseLegacyVtk(std::string text, const std::string& name, std::vector<double>& xyz,
                    std::vector<std::int64_t>& conn) {
    Parser p(std::move(text), name);

    if (p.line().rfind("# vtk DataFile", 0) != 0) p.fail("not a legacy VTK file");
    p.line();  // title
    const std::string format = p.keyword();
    if (format != "ASCII" && format != "BINARY") p.fail("expected ASCII or BINARY");
    const bool binary = format == "BINARY";
    if (p.keyword() != "DATASET") p.fail("expected DATASET");
    const std::string dataset = p.keyword();
    if (dataset != "UNSTRUCTURED_GRID")
        p.fail("expected an UNSTRUCTURED_GRID, got " + dataset);

    std::vector<double> points;
    std::vector<std::int64_t> offsets, ids, types;
    bool hasPoints = false, hasCells = false, hasTypes = false;

    while (!(hasPoints && hasCells && hasTypes)) {
        const std::string key = p.keyword();
        if (key.empty()) p.fail("missing POINTS, CELLS or CELL_TYPES");
        if (key == "POINTS") {
            const std::size_t n = p.count();
            const std::string type = p.keyword();
            points = p.array<double>(3 * n, type, binary);
            hasPoints = true;
        } else if (key == "CELLS") {
            const std::size_t n = p.count(), size = p.count();
            const std::size_t mark = p.tell();
            if (p.keyword() == "OFFSETS") {  // n offsets and "size" vertex ids
                const std::string type = p.keyword();
                offsets = p.array<std::int64_t>(n, type, binary);
                if (p.keyword() != "CONNECTIVITY") p.fail("expected CONNECTIVITY");
                const std::string type2 = p.keyword();
                ids = p.array<std::int64_t>(size, type2, binary);
            } else {  // n cells, each preceded by its number of vertices
                p.seek(mark);  // back to the end of the header line
                const auto raw = p.array<std::int64_t>(size, "INT", binary);
                offsets.assign(1, 0);
                ids.clear();
                std::size_t j = 0;
                for (std::size_t c = 0; c < n; ++c) {
                    if (j >= raw.size() || raw[j] < 0 ||
                        static_cast<std::size_t>(raw[j]) > raw.size() - j - 1)
                        p.fail("inconsistent CELLS");
                    const std::size_t m = static_cast<std::size_t>(raw[j]);
                    ids.insert(ids.end(), raw.begin() + j + 1, raw.begin() + j + 1 + m);
                    offsets.push_back(static_cast<std::int64_t>(ids.size()));
                    j += m + 1;
                }
            }
            hasCells = true;
        } else if (key == "CELL_TYPES") {
            const std::size_t n = p.count();
            types = p.array<std::int64_t>(n, "INT", binary);
            hasTypes = true;
        } else if (key == "METADATA") {  // ends with an empty line
            p.line();
            while (!p.line().empty()) {
            }
        } else if (key == "FIELD") {
            p.word();  // name
            const std::size_t numArrays = p.count();
            for (std::size_t a = 0; a < numArrays; ++a) {
                p.word();  // name
                const std::size_t ncomp = p.count(), ntuples = p.count();
                const std::string type = p.keyword();
                p.array<double>(ncomp * ntuples, type, binary);
            }
        } else {
            p.fail("unexpected keyword " + key);
        }
    }

    if (offsets.size() != types.size() + 1) p.fail("CELLS and CELL_TYPES differ in length");
    conn.clear();
    appendHexahedra(name, types, offsets, ids, 0, static_cast<std::int64_t>(points.size() / 3),
                    conn);
    xyz = std::move(points);
}

void appendHexahedra(const std::string& name, const std::vector<std::int64_t>& types,
                     const std::vector<std::int64_t>& offsets,
                     const std::vector<std::int64_t>& ids, std::int64_t firstPoint,
                     std::int64_t numPoints, std::vector<std::int64_t>& conn) {
    auto fail = [&name](std::size_t c, const std::string& what) {
        throw std::runtime_error("mintz: " + name + ": cell " + std::to_string(c) + what);
    };
    conn.reserve(conn.size() + 8 * types.size());
    for (std::size_t c = 0; c < types.size(); ++c) {
        constexpr std::int64_t kVoxel = 11, kHexahedron = 12;
        if (types[c] != kVoxel && types[c] != kHexahedron)
            fail(c, " has type " + std::to_string(types[c]) +
                        ", only hexahedra and voxels are supported");
        const std::int64_t begin = offsets[c], end = offsets[c + 1];
        if (begin < 0 || end - begin != 8 || end > static_cast<std::int64_t>(ids.size()))
            fail(c, " does not have 8 vertices");
        std::int64_t v[8];
        std::copy(ids.begin() + begin, ids.begin() + end, v);
        for (std::int64_t& i : v) {
            if (i < 0 || i >= numPoints) fail(c, " has a vertex id out of range");
            i += firstPoint;
        }
        if (types[c] == kVoxel) {  // x varies fastest in a voxel
            std::swap(v[2], v[3]);
            std::swap(v[6], v[7]);
        }
        conn.insert(conn.end(), v, v + 8);
    }
}

void readVtk(const std::string& filename, std::vector<double>& xyz,
             std::vector<std::int64_t>& conn) {
    std::ifstream file(filename, std::ios::binary);
    if (!file) throw std::runtime_error("mintz: cannot open " + filename);
    std::string text(std::istreambuf_iterator<char>(file), {});
    const std::size_t first = text.find_first_not_of(" \t\r\n");
    if (first != std::string::npos && text[first] == '<') parseVtu(text, filename, xyz, conn);
    else parseLegacyVtk(std::move(text), filename, xyz, conn);
}

} // namespace mintz
