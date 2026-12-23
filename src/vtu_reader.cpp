// Reader of the XML format of VTK unstructured grids (.vtu).
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <map>
#include <stdexcept>
#include <utility>

#ifdef MINTZ_HAVE_ZLIB
#include <zlib.h>
#endif

#include "vtk_cells.hpp"

namespace mintz {
namespace {

using Attributes = std::map<std::string, std::string>;

struct DataArray {
    Attributes attributes;
    std::string text;  // inline data
};

struct Piece {
    Attributes attributes;
    std::map<std::string, DataArray> arrays;  // "points", "connectivity", ...
};

struct Document {
    Attributes file;           // attributes of VTKFile
    std::vector<Piece> pieces;
    std::string encoding;      // of the appended data
    std::size_t appended = std::string::npos;  // position after the '_'
};

std::string get(const Attributes& a, const std::string& key) {
    const auto it = a.find(key);
    return it == a.end() ? std::string() : it->second;
}

bool isSpace(char c) { return std::isspace(static_cast<unsigned char>(c)) != 0; }

class Reader {
public:
    Reader(const std::string& text, const std::string& name) : text_(text), name_(name) {}

    [[noreturn]] void fail(const std::string& what) const {
        throw std::runtime_error("mintz: " + name_ + ": " + what);
    }

    Document scan() const;

    // the values of a data array, "count" of them
    template <class T>
    std::vector<T> values(const Document& doc, const DataArray& array, std::size_t count) const;

    std::size_t size(const Attributes& a, const std::string& key) const {
        const std::string s = get(a, key);
        char* end = nullptr;
        const unsigned long long n = std::strtoull(s.c_str(), &end, 10);
        // deflate cannot expand by more than about 1032
        if (s.empty() || s[0] == '-' || *end != '\0' || n / 1100 > text_.size())
            fail("bad or missing " + key);
        return static_cast<std::size_t>(n);
    }

private:
    Attributes parseAttributes(const std::string& tag, std::size_t pos) const;
    std::vector<unsigned char> decodeBase64(const std::string& s, std::size_t& pos,
                                            std::size_t wanted) const;
    std::vector<unsigned char> bytes(const Document& doc, const DataArray& array,
                                     std::size_t expected) const;

    const std::string& text_;
    const std::string& name_;
};

Attributes Reader::parseAttributes(const std::string& tag, std::size_t pos) const {
    Attributes a;
    while (true) {
        while (pos < tag.size() && (isSpace(tag[pos]) || tag[pos] == '/')) ++pos;
        const std::size_t equal = tag.find('=', pos);
        if (equal == std::string::npos) return a;
        std::size_t end = equal;
        while (end > pos && isSpace(tag[end - 1])) --end;
        const std::string key = tag.substr(pos, end - pos);
        pos = equal + 1;
        while (pos < tag.size() && isSpace(tag[pos])) ++pos;
        if (pos >= tag.size() || (tag[pos] != '"' && tag[pos] != '\'')) fail("bad XML attribute");
        const std::size_t close = tag.find(tag[pos], pos + 1);
        if (close == std::string::npos) fail("bad XML attribute");
        a[key] = tag.substr(pos + 1, close - pos - 1);
        pos = close + 1;
    }
}

Document Reader::scan() const {
    Document doc;
    // the appended data may contain '<', so the XML ends where they start
    const std::size_t appendedTag = text_.find("<AppendedData");
    const std::size_t end = std::min(appendedTag, text_.size());
    if (appendedTag != std::string::npos) {
        const std::size_t close = text_.find('>', appendedTag);
        const std::size_t mark = close == std::string::npos ? close : text_.find('_', close);
        if (mark == std::string::npos) fail("bad AppendedData");
        const std::string tag = text_.substr(appendedTag, close - appendedTag);
        doc.encoding = get(parseAttributes(tag, std::strlen("<AppendedData")), "encoding");
        doc.appended = mark + 1;
    }

    std::vector<std::string> stack;
    DataArray* current = nullptr;  // the data array being read
    std::size_t pos = 0;
    while (pos < end) {
        const std::size_t open = std::min(text_.find('<', pos), end);
        if (current && !stack.empty() && stack.back() == "DataArray")
            current->text.append(text_, pos, open - pos).push_back(' ');
        if (open == end) break;
        if (text_.compare(open, 4, "<!--") == 0) {
            const std::size_t close = text_.find("-->", open);
            if (close == std::string::npos) fail("unterminated comment");
            pos = close + 3;
            continue;
        }
        const std::size_t close = text_.find('>', open);
        if (close == std::string::npos) fail("unterminated XML tag");
        const std::string tag = text_.substr(open + 1, close - open - 1);
        pos = close + 1;
        if (tag.empty() || tag[0] == '?' || tag[0] == '!') continue;
        if (tag[0] == '/') {
            if (!stack.empty()) stack.pop_back();
            continue;
        }
        std::size_t n = 0;
        while (n < tag.size() && !isSpace(tag[n]) && tag[n] != '/') ++n;
        const std::string element = tag.substr(0, n);
        const Attributes attributes = parseAttributes(tag, n);

        const std::string parent = stack.empty() ? std::string() : stack.back();
        if (element == "VTKFile") doc.file = attributes;
        if (element == "Piece") {
            doc.pieces.push_back({attributes, {}});
            current = nullptr;
        }
        if (element == "DataArray") {
            current = nullptr;
            std::string key;
            if (parent == "Points") key = "points";
            if (parent == "Cells") key = get(attributes, "Name");
            if (!key.empty() && !doc.pieces.empty()) {
                current = &doc.pieces.back().arrays[key];
                current->attributes = attributes;
            }
        }
        if (tag.back() != '/') stack.push_back(element);
    }
    return doc;
}

// Decode from s[pos] until at least "wanted" bytes are available. Padding ends
// a group of four characters but not the decoding, so that separately encoded
// header and data can be read in one call.
std::vector<unsigned char> Reader::decodeBase64(const std::string& s, std::size_t& pos,
                                                std::size_t wanted) const {
    std::vector<unsigned char> out;
    while (out.size() < wanted) {
        unsigned bits = 0;
        int chars = 0, padding = 0;
        while (chars < 4) {
            if (pos >= s.size()) fail("unexpected end of base64 data");
            const char c = s[pos++];
            if (isSpace(c)) continue;
            unsigned v = 0;
            if (c >= 'A' && c <= 'Z') v = static_cast<unsigned>(c - 'A');
            else if (c >= 'a' && c <= 'z') v = static_cast<unsigned>(c - 'a') + 26;
            else if (c >= '0' && c <= '9') v = static_cast<unsigned>(c - '0') + 52;
            else if (c == '+') v = 62;
            else if (c == '/') v = 63;
            else if (c == '=') ++padding;
            else fail("invalid base64 data");
            bits = (bits << 6) | v;
            ++chars;
        }
        if (padding > 2) fail("invalid base64 data");
        for (int i = 0; i < 3 - padding; ++i)
            out.push_back(static_cast<unsigned char>(bits >> (16 - 8 * i)));
    }
    return out;
}

// the "expected" bytes of a binary or appended data array
std::vector<unsigned char> Reader::bytes(const Document& doc, const DataArray& array,
                                         std::size_t expected) const {
    const std::string format = get(array.attributes, "format");
    const std::string headerType = get(doc.file, "header_type");
    if (!headerType.empty() && headerType != "UInt32" && headerType != "UInt64")
        fail("unsupported header_type " + headerType);
    const std::size_t h = headerType == "UInt64" ? 8 : 4;
    const bool bigEndian = get(doc.file, "byte_order") == "BigEndian";
    const std::string compressor = get(doc.file, "compressor");

    const std::string* source = &array.text;
    std::size_t pos = 0;
    bool base64 = true;
    if (format == "appended") {
        if (doc.appended == std::string::npos) fail("missing AppendedData");
        const std::size_t offset = size(array.attributes, "offset");
        if (offset > text_.size() - doc.appended) fail("offset out of range");
        source = &text_;
        pos = doc.appended + offset;
        base64 = doc.encoding == "base64";
        if (!base64 && doc.encoding != "raw") fail("unsupported encoding " + doc.encoding);
    } else if (format != "binary") {
        fail("unsupported format " + format);
    }

    // the next n bytes of raw data
    auto raw = [&](std::size_t n) {
        if (n > source->size() - pos) fail("unexpected end of file");
        const std::vector<unsigned char> out(source->begin() + pos, source->begin() + pos + n);
        pos += n;
        return out;
    };
    auto word = [&](const std::vector<unsigned char>& b, std::size_t i) {
        std::uint64_t w = 0;
        for (std::size_t j = 0; j < h; ++j)
            w = (w << 8) | b[i * h + (bigEndian ? j : h - 1 - j)];
        return w;
    };

    if (compressor.empty()) {
        // header (the number of bytes) and data form one stream
        std::vector<unsigned char> b;
        if (base64) {
            std::size_t p = pos;
            if (word(decodeBase64(*source, p, h), 0) != expected) fail("unexpected array size");
            b = decodeBase64(*source, pos, h + expected);
        } else {
            b = raw(h);
            if (word(b, 0) != expected) fail("unexpected array size");
            const auto data = raw(expected);
            b.insert(b.end(), data.begin(), data.end());
        }
        if (b.size() < h + expected) fail("unexpected end of data");
        return {b.begin() + h, b.begin() + h + expected};
    }

    if (compressor != "vtkZLibDataCompressor") fail("unsupported compressor " + compressor);
#ifndef MINTZ_HAVE_ZLIB
    fail("compressed data, but mintz was built without zlib");
#else
    // header: number of blocks, block size, last block size, compressed sizes
    std::size_t p = pos;
    const std::uint64_t numBlocks =
        word(base64 ? decodeBase64(*source, p, 3 * h) : raw(3 * h), 0);
    if (numBlocks > text_.size()) fail("bad compression header");
    const std::size_t headerSize = (3 + static_cast<std::size_t>(numBlocks)) * h;
    if (!base64) pos -= 3 * h;
    const auto header = base64 ? decodeBase64(*source, pos, headerSize) : raw(headerSize);
    const std::uint64_t blockSize = word(header, 1), lastSize = word(header, 2);

    std::uint64_t total = 0;
    std::size_t compressedSize = 0;
    for (std::size_t i = 0; i < numBlocks; ++i) {
        const std::uint64_t n = (i + 1 == numBlocks && lastSize != 0) ? lastSize : blockSize;
        const std::uint64_t c = word(header, 3 + i);
        if (n > expected - total || c > text_.size() - compressedSize) fail("bad compression header");
        total += n;
        compressedSize += static_cast<std::size_t>(c);
    }
    if (total != expected) fail("unexpected array size");

    const auto in = base64 ? decodeBase64(*source, pos, compressedSize) : raw(compressedSize);
    if (in.size() < compressedSize) fail("unexpected end of data");
    std::vector<unsigned char> out(expected);
    std::size_t from = 0, to = 0;
    for (std::size_t i = 0; i < numBlocks; ++i) {
        const std::uint64_t n = (i + 1 == numBlocks && lastSize != 0) ? lastSize : blockSize;
        const std::size_t c = static_cast<std::size_t>(word(header, 3 + i));
        uLongf length = static_cast<uLongf>(n);
        if (uncompress(out.data() + to, &length, in.data() + from, static_cast<uLong>(c)) != Z_OK ||
            length != n)
            fail("corrupt compressed data");
        from += c;
        to += static_cast<std::size_t>(n);
    }
    return out;
#endif
}

// reinterpret the low bytes of "bits" as S
template <class S, class T>
T convert(std::uint64_t bits) {
    S s;
    if (sizeof(S) == 8) {
        std::memcpy(&s, &bits, sizeof(S));
    } else if (sizeof(S) == 4) {
        const auto u = static_cast<std::uint32_t>(bits);
        std::memcpy(&s, &u, sizeof(S));
    } else if (sizeof(S) == 2) {
        const auto u = static_cast<std::uint16_t>(bits);
        std::memcpy(&s, &u, sizeof(S));
    } else {
        const auto u = static_cast<std::uint8_t>(bits);
        std::memcpy(&s, &u, sizeof(S));
    }
    return static_cast<T>(s);
}

template <class T>
std::vector<T> Reader::values(const Document& doc, const DataArray& array,
                              std::size_t count) const {
    const std::string type = get(array.attributes, "type");
    struct Type {
        std::size_t size;
        T (*convert)(std::uint64_t);
    };
    static const std::map<std::string, Type> types = {
        {"Float32", {4, convert<float, T>}},        {"Float64", {8, convert<double, T>}},
        {"Int8", {1, convert<std::int8_t, T>}},     {"UInt8", {1, convert<std::uint8_t, T>}},
        {"Int16", {2, convert<std::int16_t, T>}},   {"UInt16", {2, convert<std::uint16_t, T>}},
        {"Int32", {4, convert<std::int32_t, T>}},   {"UInt32", {4, convert<std::uint32_t, T>}},
        {"Int64", {8, convert<std::int64_t, T>}},   {"UInt64", {8, convert<std::uint64_t, T>}}};
    const auto it = types.find(type);
    if (it == types.end()) fail("unsupported data type " + type);

    if (get(array.attributes, "format") == "ascii") {
        std::vector<T> out;
        const char* p = array.text.c_str();
        const bool isFloat = type[0] == 'F';
        while (true) {
            while (isSpace(*p)) ++p;
            if (*p == '\0') break;
            char* end = nullptr;
            // integers are not converted via double, which would lose digits
            const T x = isFloat ? static_cast<T>(std::strtod(p, &end))
                                : static_cast<T>(std::strtoll(p, &end, 10));
            if (end == p) fail("expected a number");
            out.push_back(x);
            p = end;
        }
        if (out.size() != count) fail("unexpected array size");
        return out;
    }

    const std::size_t n = it->second.size;
    const bool bigEndian = get(doc.file, "byte_order") == "BigEndian";
    const auto b = bytes(doc, array, count * n);
    std::vector<T> out(count);
    for (std::size_t i = 0; i < count; ++i) {
        std::uint64_t bits = 0;
        for (std::size_t j = 0; j < n; ++j)
            bits = (bits << 8) | b[i * n + (bigEndian ? j : n - 1 - j)];
        out[i] = it->second.convert(bits);
    }
    return out;
}

} // namespace

void parseVtu(const std::string& text, const std::string& name, std::vector<double>& xyz,
              std::vector<std::int64_t>& conn) {
    const Reader reader(text, name);
    const Document doc = reader.scan();
    if (get(doc.file, "type") != "UnstructuredGrid") reader.fail("expected an UnstructuredGrid");
    if (doc.pieces.empty()) reader.fail("no piece in the file");

    std::vector<double> points;
    std::vector<std::int64_t> cells;
    for (const Piece& piece : doc.pieces) {
        const std::size_t np = reader.size(piece.attributes, "NumberOfPoints");
        const std::size_t nc = reader.size(piece.attributes, "NumberOfCells");
        auto array = [&](const char* key) -> const DataArray& {
            const auto it = piece.arrays.find(key);
            if (it == piece.arrays.end()) reader.fail(std::string("missing array ") + key);
            return it->second;
        };
        if (np == 0 && nc == 0) continue;
        const auto xyzPiece = reader.values<double>(doc, array("points"), 3 * np);
        const auto types = reader.values<std::int64_t>(doc, array("types"), nc);
        // VTK stores the end of each cell
        auto offsets = reader.values<std::int64_t>(doc, array("offsets"), nc);
        offsets.insert(offsets.begin(), 0);
        for (std::size_t c = 0; c < nc; ++c)
            if (offsets[c + 1] < offsets[c]) reader.fail("decreasing offsets");
        const std::size_t length = static_cast<std::size_t>(offsets.back());
        if (length / 1100 > text.size()) reader.fail("bad offsets");
        const auto ids = reader.values<std::int64_t>(doc, array("connectivity"), length);
        appendHexahedra(name, types, offsets, ids, static_cast<std::int64_t>(points.size() / 3),
                        static_cast<std::int64_t>(np), cells);
        points.insert(points.end(), xyzPiece.begin(), xyzPiece.end());
    }
    xyz = std::move(points);
    conn = std::move(cells);
}

} // namespace mintz
