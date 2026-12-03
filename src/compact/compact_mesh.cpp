#include "sdf/compact_mesh.hpp"
#include "compact_exact.hpp"
#include "compact_layout.hpp"
#include <algorithm>
#include <chrono>
#include <cstring>
#include <fstream>
#include <functional>
#include <limits>
#include <numeric>
#include <sstream>

namespace sdf {
namespace {
using namespace compact_detail;
using Buffer = std::vector<unsigned char>;
constexpr std::size_t header = 80;

void put(Buffer& b, std::size_t offset, std::uint64_t value, std::size_t bytes) {
    for (std::size_t i = 0; i < bytes; ++i) {
        b.at(offset + i) = static_cast<unsigned char>(value >> (8 * i));
    }
}

void append(Buffer& b, std::uint64_t value, std::size_t bytes) {
    auto offset = b.size();
    b.resize(offset + bytes);
    put(b, offset, value, bytes);
}

float read_float_le(const unsigned char* p) {
    auto v = static_cast<std::uint32_t>(read_uint_le(p, 4));
    float f;
    std::memcpy(&f, &v, 4);
    return f;
}

void append_double(Buffer& b, double value) {
    append(b, double_bits(value), 8);
}

void append_single(Buffer& b, double value) {
    float f = static_cast<float>(value);
    std::uint32_t v;
    std::memcpy(&v, &f, 4);
    append(b, v, 4);
}

void align(Buffer& b, std::size_t alignment) {
    while (b.size() % alignment) {
        b.push_back(0);
    }
}

void bit_write(Buffer& b, std::size_t start, std::size_t& cursor, std::uint64_t value,
               unsigned width) {
    for (unsigned j = 0; j < width; ++j, ++cursor) {
        if ((value >> j) & 1) {
            b.at(start + cursor / 8) |= static_cast<unsigned char>(1u << (cursor % 8));
        }
    }
}

std::uint64_t bit_read(const unsigned char* p, std::size_t& cursor, unsigned width) {
    std::uint64_t v = 0;
    unsigned written = 0;
    while (written < width) {
        unsigned offset = unsigned(cursor % 8), take = std::min(8 - offset, width - written);
        auto chunk = (p[cursor / 8] >> offset) & ((1u << take) - 1);
        v |= std::uint64_t(chunk) << written;
        cursor += take;
        written += take;
    }
    return v;
}

unsigned bit_width(std::uint64_t value) {
    unsigned w = 0;
    while (value) {
        ++w;
        value >>= 1;
    }
    return w;
}

Vec3 decode_vertex(const unsigned char* p, std::uint32_t index) {
    auto codec = MeshCodec(p[6]);
    auto v = header_count(p, 0);
    if (index >= v) {
        throw std::invalid_argument("Vertex index out of range");
    }
    auto start = section_offset(p, 0);
    Vec3 result;
    if (codec == MeshCodec::f64 || codec == MeshCodec::f32) {
        auto stride = codec == MeshCodec::f64 ? 24 : 12;
        for (unsigned a = 0; a < 3; ++a) {
            result[a] = stride == 24 ? read_double_le(p + start + stride * index + 8 * a)
                                     : read_float_le(p + start + stride * index + 4 * a);
        }
    } else if (codec == MeshCodec::q24 || codec == MeshCodec::q28) {
        unsigned width = codec == MeshCodec::q24 ? 24 : 28;
        std::size_t cursor = std::size_t(index) * 3 * width;
        for (unsigned a = 0; a < 3; ++a) {
            result[a] = read_double_le(p + start + 8 * a) +
                        read_double_le(p + start + 24 + 8 * a) *
                            double(bit_read(p + start + 48, cursor, width));
        }
    } else if (codec == MeshCodec::xor32) {
        auto block = index / 32, local = index % 32;
        auto offset = read_uint_le(p + start + 4 * block, 4);
        auto q = p + start + offset;
        auto mode = q[0], n = q[1];
        if (local >= n) {
            throw std::invalid_argument("Invalid XOR block count");
        }
        if (mode == 0) {
            for (unsigned a = 0; a < 3; ++a) {
                result[a] = read_double_le(q + 2 + 24 * local + 8 * a);
            }
        } else {
            std::array<std::uint64_t, 3> base{read_uint_le(q + 2, 8), read_uint_le(q + 10, 8),
                                              read_uint_le(q + 18, 8)};
            std::size_t cursor = local ? (local - 1) * std::size_t(q[26] + q[27] + q[28]) : 0;
            if (local) {
                for (unsigned a = 0; a < 3; ++a) {
                    auto residual = bit_read(q + 29, cursor, q[26 + a]);
                    auto value = base[a] ^ residual;
                    std::memcpy(&result[a], &value, 8);
                }
            }
            if (local == 0) {
                for (unsigned a = 0; a < 3; ++a) {
                    std::memcpy(&result[a], &base[a], 8);
                }
            }
        }
    } else {
        throw std::invalid_argument("Unknown vertex codec");
    }
    return result;
}

std::uint64_t morton(Vec3 p, Box box) {
    std::uint32_t q[3]{};
    for (unsigned a = 0; a < 3; ++a) {
        auto w = box.hi[a] - box.lo[a];
        if (w) {
            q[a] =
                static_cast<std::uint32_t>(std::clamp((p[a] - box.lo[a]) / w, 0., 1.) * 2097151.);
        }
    }
    std::uint64_t code = 0;
    for (unsigned bit = 0; bit < 21; ++bit) {
        for (unsigned a = 0; a < 3; ++a) {
            code |= std::uint64_t((q[a] >> bit) & 1) << (3 * bit + a);
        }
    }
    return code;
}

Box bounds(const std::vector<Vec3>& vertices) {
    Box b{vertices[0], vertices[0]};
    for (auto p : vertices) {
        for (unsigned a = 0; a < 3; ++a) {
            b.lo[a] = std::min(b.lo[a], p[a]);
            b.hi[a] = std::max(b.hi[a], p[a]);
        }
    }
    return b;
}

Buffer vertex_buffer(const std::vector<Vec3>& vertices, MeshCodec encoding) {
    Buffer result;
    auto range = bounds(vertices);
    if (encoding == MeshCodec::f64 || encoding == MeshCodec::f32) {
        for (auto p : vertices) {
            for (unsigned a = 0; a < 3; ++a) {
                if (encoding == MeshCodec::f64) {
                    append_double(result, p[a]);
                } else {
                    append_single(result, p[a]);
                }
            }
        }
    } else if (encoding == MeshCodec::q24 || encoding == MeshCodec::q28) {
        unsigned width = encoding == MeshCodec::q24 ? 24 : 28;
        double scale[3];
        auto maximum = (std::uint64_t(1) << width) - 1;
        for (unsigned a = 0; a < 3; ++a) {
            append_double(result, range.lo[a]);
        }
        for (unsigned a = 0; a < 3; ++a) {
            scale[a] = (range.hi[a] - range.lo[a]) / double(maximum);
            append_double(result, scale[a]);
        }
        result.resize(48 + (std::size_t(vertices.size()) * 3 * width + 7) / 8);
        std::size_t cursor = 0;
        for (auto p : vertices) {
            for (unsigned a = 0; a < 3; ++a) {
                auto q = scale[a] > 0 ? static_cast<std::uint64_t>(
                                            std::clamp(std::round((p[a] - range.lo[a]) / scale[a]),
                                                       0., double(maximum)))
                                      : 0;
                bit_write(result, 48, cursor, q, width);
            }
        }
    } else if (encoding == MeshCodec::xor32) {
        auto blocks = (vertices.size() + 31) / 32;
        result.resize(4 * (blocks + 1));
        for (std::size_t block = 0; block < blocks; ++block) {
            put(result, 4 * block, result.size(), 4);
            auto first = 32 * block, n = std::min<std::size_t>(32, vertices.size() - first);
            std::array<std::uint64_t, 3> base{double_bits(vertices[first].x),
                                              double_bits(vertices[first].y),
                                              double_bits(vertices[first].z)};
            unsigned widths[3]{};
            for (std::size_t i = 1; i < n; ++i) {
                for (unsigned a = 0; a < 3; ++a) {
                    widths[a] = std::max(widths[a],
                                         bit_width(base[a] ^ double_bits(vertices[first + i][a])));
                }
            }
            auto compressed = 29 + ((n - 1) * (widths[0] + widths[1] + widths[2]) + 7) / 8;
            auto raw = 2 + 24 * n;
            bool pack = compressed < raw;
            result.push_back(pack ? 1 : 0);
            result.push_back(static_cast<unsigned char>(n));
            if (!pack) {
                for (std::size_t i = 0; i < n; ++i) {
                    for (unsigned a = 0; a < 3; ++a) {
                        append_double(result, vertices[first + i][a]);
                    }
                }
            } else {
                for (auto value : base) {
                    append(result, value, 8);
                }
                for (auto width : widths) {
                    result.push_back(static_cast<unsigned char>(width));
                }
                auto start = result.size();
                result.resize(start + compressed - 29);
                std::size_t cursor = 0;
                for (std::size_t i = 1; i < n; ++i) {
                    for (unsigned a = 0; a < 3; ++a) {
                        bit_write(result, start, cursor,
                                  base[a] ^ double_bits(vertices[first + i][a]), widths[a]);
                    }
                }
            }
        }
        put(result, 4 * blocks, result.size(), 4);
    } else {
        throw std::invalid_argument("Unknown vertex encoding");
    }
    return result;
}

struct BuildNode {
    Box box;
    std::uint32_t first{}, leaf_size{};
};

std::array<std::uint16_t, 6> outward(Box box, Box scene) {
    std::array<std::uint16_t, 6> q{};
    for (unsigned a = 0; a < 3; ++a) {
        auto width = scene.hi[a] - scene.lo[a];
        auto lo = static_cast<long long>(std::floor((box.lo[a] - scene.lo[a]) / width * 65535)),
             hi = static_cast<long long>(std::ceil((box.hi[a] - scene.lo[a]) / width * 65535));
        lo = std::clamp<long long>(lo, 0, 65535);
        hi = std::clamp<long long>(hi, 0, 65535);
        while (lo > 0 && exact(scene.lo[a]) + exact(width) * lo / 65535 > exact(box.lo[a])) {
            --lo;
        }
        while (hi < 65535 && exact(scene.lo[a]) + exact(width) * hi / 65535 < exact(box.hi[a])) {
            ++hi;
        }
        q[a] = static_cast<std::uint16_t>(lo);
        q[a + 3] = static_cast<std::uint16_t>(hi);
    }
    return q;
}
} // namespace

TriangleGeometry read_triangle_obj(const std::string& path) {
    std::ifstream stream(path);
    if (!stream) {
        throw std::invalid_argument("Mesh input unavailable");
    }
    TriangleGeometry mesh;
    std::string line;
    while (std::getline(stream, line)) {
        std::istringstream row(line);
        std::string type;
        row >> type;
        if (type == "v") {
            Vec3 p;
            if (!(row >> p.x >> p.y >> p.z)) {
                throw std::invalid_argument("Invalid OBJ vertex");
            }
            mesh.vertices.push_back(p);
        } else if (type == "f") {
            std::array<std::uint32_t, 3> face;
            std::string token;
            for (unsigned i = 0; i < 3; ++i) {
                if (!(row >> token)) {
                    throw std::invalid_argument("Nontriangle OBJ");
                }
                auto id = std::stoll(token.substr(0, token.find('/')));
                auto index = id > 0 ? id - 1 : static_cast<long long>(mesh.vertices.size()) + id;
                if (index < 0 || index >= static_cast<long long>(mesh.vertices.size())) {
                    throw std::invalid_argument("OBJ index out of range");
                }
                face[i] = static_cast<std::uint32_t>(index);
            }
            if (row >> token) {
                throw std::invalid_argument("Nontriangle OBJ; no triangulation allowed");
            }
            mesh.triangles.push_back(face);
        }
    }
    return mesh;
}

CompactMeshField::CompactMeshField(const TriangleGeometry& source, MeshCodec encoding,
                                   CompactBuildPhases* phases,
                                   std::vector<unsigned char>* serialized_evidence) {
    using Clock = std::chrono::steady_clock;
    auto phase = Clock::now();
    auto lap = [&]() {
        auto end = Clock::now();
        auto seconds = std::chrono::duration<double>(end - phase).count();
        phase = end;
        return seconds;
    };
    if (source.vertices.empty() || source.triangles.empty() ||
        source.vertices.size() > std::numeric_limits<std::uint32_t>::max() ||
        source.triangles.size() > std::numeric_limits<std::uint32_t>::max()) {
        throw std::invalid_argument("Invalid mesh size");
    }
    Box scene;
    for (auto p : source.vertices) {
        if (!scene.contains(p) || !std::isfinite(p.x) || !std::isfinite(p.y) ||
            !std::isfinite(p.z)) {
            throw std::invalid_argument("Mesh outside finite domain");
        }
    }
    auto range = bounds(source.vertices);
    std::vector<std::uint32_t> order(source.vertices.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) {
        auto x = morton(source.vertices[a], range), y = morton(source.vertices[b], range);
        return x < y || (x == y && a < b);
    });
    std::vector<Vec3> vertices;
    std::vector<std::uint32_t> inverse(order.size());
    for (auto id : order) {
        inverse[id] = static_cast<std::uint32_t>(vertices.size());
        vertices.push_back(source.vertices[id]);
    }
    auto faces = source.triangles;
    for (auto& f : faces) {
        for (auto& id : f) {
            if (id >= inverse.size()) {
                throw std::invalid_argument("Triangle index out of range");
            }
            id = inverse[id];
        }
    }
    Buffer data(header);
    data[0] = 'S';
    data[1] = 'D';
    data[2] = 'F';
    data[3] = 'M';
    data[4] = 1;
    data[6] = static_cast<unsigned char>(encoding);
    data[7] = vertices.size() <= 65536 ? 2 : 4;
    put(data, 8, vertices.size(), 4);
    put(data, 12, faces.size(), 4);
    put(data, 20, header, 4);
    for (unsigned a = 0; a < 3; ++a) {
        put(data, 32 + 8 * a, double_bits(scene.lo[a]), 8);
        put(data, 56 + 8 * a, double_bits(scene.hi[a]), 8);
    }
    auto reorder_time = lap();
    auto vertex_data = vertex_buffer(vertices, encoding);
    data.insert(data.end(), vertex_data.begin(), vertex_data.end());
    for (std::uint32_t i = 0; i < vertices.size(); ++i) {
        vertices[i] = decode_vertex(data.data(), i);
    }
    auto encoding_time = lap();
    std::vector<std::uint32_t> triangle_order(faces.size());
    std::iota(triangle_order.begin(), triangle_order.end(), 0);
    std::vector<BuildNode> nodes;
    std::function<void(std::size_t, std::size_t)> build = [&](std::size_t first, std::size_t last) {
        auto index = nodes.size();
        nodes.emplace_back();
        Box box{vertices[faces[triangle_order[first]][0]],
                vertices[faces[triangle_order[first]][0]]};
        std::vector<Vec3> centroids;
        centroids.reserve(last - first);
        for (auto j = first; j < last; ++j) {
            auto f = faces[triangle_order[j]];
            for (auto id : f) {
                for (unsigned a = 0; a < 3; ++a) {
                    box.lo[a] = std::min(box.lo[a], vertices[id][a]);
                    box.hi[a] = std::max(box.hi[a], vertices[id][a]);
                }
            }
            centroids.push_back((vertices[f[0]] + vertices[f[1]] + vertices[f[2]]) * (1. / 3));
        }
        nodes[index].box = box;
        if (last - first <= 16) {
            nodes[index].first = static_cast<std::uint32_t>(first);
            nodes[index].leaf_size = static_cast<std::uint32_t>(last - first);
            return;
        }
        auto extent = bounds(centroids);
        unsigned axis = 0;
        for (unsigned a = 1; a < 3; ++a) {
            if (extent.hi[a] - extent.lo[a] > extent.hi[axis] - extent.lo[axis]) {
                axis = a;
            }
        }
        std::stable_sort(
            triangle_order.begin() + first, triangle_order.begin() + last, [&](auto a, auto b) {
                auto fa = faces[a], fb = faces[b];
                auto ca = (vertices[fa[0]][axis] + vertices[fa[1]][axis] + vertices[fa[2]][axis]) /
                          3,
                     cb = (vertices[fb[0]][axis] + vertices[fb[1]][axis] + vertices[fb[2]][axis]) /
                          3;
                return ca < cb || (ca == cb && a < b);
            });
        auto middle = (first + last) / 2;
        build(first, middle);
        nodes[index].first = static_cast<std::uint32_t>(nodes.size());
        build(middle, last);
    };
    build(0, faces.size());
    auto bvh_time = lap();
    align(data, 4);
    put(data, 24, data.size(), 4);
    for (auto id : triangle_order) {
        for (auto vertex : faces[id]) {
            append(data, vertex, data[7]);
        }
    }
    align(data, 4);
    put(data, 28, data.size(), 4);
    put(data, 16, nodes.size(), 4);
    for (auto node : nodes) {
        auto q = outward(node.box, scene);
        for (auto value : q) {
            append(data, value, 2);
        }
        append(data, node.first, 4);
        append(data, node.leaf_size, 4);
    }
    if (data.size() > std::numeric_limits<std::uint32_t>::max()) {
        throw std::invalid_argument("Serialized mesh exceeds offset range");
    }
    size_ = data.size();
    data_ = std::make_unique<unsigned char[]>(size_);
    std::copy(data.begin(), data.end(), data_.get());
    if (serialized_evidence) {
        *serialized_evidence = data;
    }
    auto packing_time = lap();
    validate_layout();
    auto validation_time = lap();
    if (phases) {
        *phases = {reorder_time, encoding_time, bvh_time, packing_time, validation_time};
    }
}

CompactMeshField::CompactMeshField(const Buffer& serialized)
    : data_(std::make_unique<unsigned char[]>(serialized.size())), size_(serialized.size()) {
    std::copy(serialized.begin(), serialized.end(), data_.get());
    validate_layout();
}

std::uint32_t CompactMeshField::vertex_count() const {
    return header_count(data_.get(), 0);
}

std::uint32_t CompactMeshField::triangle_count() const {
    return header_count(data_.get(), 1);
}

std::uint32_t CompactMeshField::node_count() const {
    return header_count(data_.get(), 2);
}

MeshCodec CompactMeshField::codec() const {
    return MeshCodec(data_[6]);
}

Vec3 CompactMeshField::vertex(std::uint32_t index) const {
    return decode_vertex(data_.get(), index);
}

std::array<std::uint32_t, 3> CompactMeshField::triangle(std::uint32_t index) const {
    if (index >= triangle_count()) {
        throw std::invalid_argument("Triangle index out of range");
    }
    auto p = data_.get() + section_offset(data_.get(), 1) + std::size_t(index) * 3 * data_[7];
    return {static_cast<std::uint32_t>(read_uint_le(p, data_[7])),
            static_cast<std::uint32_t>(read_uint_le(p + data_[7], data_[7])),
            static_cast<std::uint32_t>(read_uint_le(p + 2 * data_[7], data_[7]))};
}

TriangleGeometry CompactMeshField::decoded_geometry() const {
    TriangleGeometry result;
    for (std::uint32_t i = 0; i < vertex_count(); ++i) {
        result.vertices.push_back(vertex(i));
    }
    for (std::uint32_t i = 0; i < triangle_count(); ++i) {
        result.triangles.push_back(triangle(i));
    }
    return result;
}

void CompactMeshField::validate_layout() const {
    if (size_ < header || std::memcmp(data_.get(), "SDFM", 4) || data_[4] != 1 || data_[5] != 0 ||
        data_[6] < 1 || data_[6] > 5 || (data_[7] != 2 && data_[7] != 4)) {
        throw std::invalid_argument("Invalid compact header");
    }
    auto v = vertex_count(), f = triangle_count(), n = node_count();
    if (!v || !f || !n || (data_[7] == 2) != (v <= 65536)) {
        throw std::invalid_argument("Invalid compact counts/index width");
    }
    auto vp = section_offset(data_.get(), 0), tp = section_offset(data_.get(), 1),
         bp = section_offset(data_.get(), 2);
    if (vp != header || tp < vp || bp < tp || tp % 4 || bp % 4 ||
        std::uint64_t(bp) + 20ull * n != size_ ||
        std::uint64_t(tp) + std::uint64_t(f) * 3 * data_[7] > bp) {
        throw std::invalid_argument("Invalid section layout/truncated buffer");
    }
    auto scene = mesh_domain(data_.get());
    scene.validate();
    for (unsigned a = 0; a < 3; ++a) {
        if (scene.lo[a] != -1 || scene.hi[a] != 1) {
            throw std::invalid_argument("Unexpected compact domain");
        }
    }
    std::size_t end = vp;
    if (codec() == MeshCodec::f64 || codec() == MeshCodec::f32) {
        end += std::size_t(v) * (codec() == MeshCodec::f64 ? 24 : 12);
    } else if (codec() == MeshCodec::q24 || codec() == MeshCodec::q28) {
        unsigned width = codec() == MeshCodec::q24 ? 24 : 28;
        auto bitcount = std::size_t(v) * 3 * width;
        end += 48 + (bitcount + 7) / 8;
        if (end > tp) {
            throw std::invalid_argument("Truncated quantized vertices");
        }
        for (unsigned a = 0; a < 3; ++a) {
            if (!std::isfinite(read_double_le(data_.get() + vp + 8 * a)) ||
                !std::isfinite(read_double_le(data_.get() + vp + 24 + 8 * a)) ||
                read_double_le(data_.get() + vp + 24 + 8 * a) < 0) {
                throw std::invalid_argument("Invalid quantizer parameters");
            }
        }
        if (bitcount % 8 && (data_[end - 1] >> (bitcount % 8))) {
            throw std::invalid_argument("Nonzero quantizer tail bits");
        }
    } else {
        auto blocks = (std::size_t(v) + 31) / 32, dir = 4 * (blocks + 1);
        if (vp + dir > tp || read_uint_le(data_.get() + vp, 4) != dir) {
            throw std::invalid_argument("Invalid XOR directory");
        }
        for (std::size_t block = 0; block < blocks; ++block) {
            auto begin = read_uint_le(data_.get() + vp + 4 * block, 4),
                 finish = read_uint_le(data_.get() + vp + 4 * (block + 1), 4);
            if (finish <= begin || vp + finish > tp || finish - begin < 2) {
                throw std::invalid_argument("Invalid XOR block extent");
            }
            auto p = data_.get() + vp + begin;
            auto expected = std::min<std::size_t>(32, v - 32 * block);
            if (p[1] != expected || p[0] > 1) {
                throw std::invalid_argument("Invalid XOR mode/count");
            }
            std::size_t length = 2 + 24 * expected;
            if (p[0]) {
                if (finish - begin < 29 || p[26] > 64 || p[27] > 64 || p[28] > 64) {
                    throw std::invalid_argument("Invalid XOR residual widths");
                }
                auto bits = (expected - 1) * (p[26] + p[27] + p[28]);
                length = 29 + (bits + 7) / 8;
                if (finish - begin != length) {
                    throw std::invalid_argument("XOR block length mismatch");
                }
                if (bits % 8 && (p[length - 1] >> (bits % 8))) {
                    throw std::invalid_argument("Nonzero XOR tail bits");
                }
            }
            if (finish - begin != length) {
                throw std::invalid_argument("XOR block length mismatch");
            }
        }
        end = vp + read_uint_le(data_.get() + vp + 4 * blocks, 4);
    }
    if (end > tp || tp - end > 3) {
        throw std::invalid_argument("Vertex section padding invalid");
    }
    for (auto i = end; i < tp; ++i) {
        if (data_[i]) {
            throw std::invalid_argument("Nonzero vertex padding");
        }
    }
    end = tp + std::size_t(f) * 3 * data_[7];
    if (bp - end > 3) {
        throw std::invalid_argument("Triangle section padding invalid");
    }
    for (auto i = end; i < bp; ++i) {
        if (data_[i]) {
            throw std::invalid_argument("Nonzero triangle padding");
        }
    }
    for (std::uint32_t i = 0; i < v; ++i) {
        auto p = vertex(i);
        if (!scene.contains(p) || !std::isfinite(p.x) || !std::isfinite(p.y) ||
            !std::isfinite(p.z)) {
            throw std::invalid_argument("Invalid decoded vertex");
        }
    }
    for (std::uint32_t i = 0; i < f; ++i) {
        auto indices = triangle(i);
        if (indices[0] == indices[1] || indices[1] == indices[2] || indices[0] == indices[2]) {
            throw std::invalid_argument("Repeated triangle index");
        }
        auto a = rational(vertex(indices[0])), b = rational(vertex(indices[1])),
             c = rational(vertex(indices[2]));
        auto normal = cross_exact(subtract(b, a), subtract(c, a));
        if (dot_exact(normal, normal) == 0) {
            throw std::invalid_argument("Degenerate decoded triangle");
        }
    }
    std::vector<unsigned char> seen(n), covered(f);
    std::function<void(std::uint32_t)> visit = [&](std::uint32_t index) {
        if (index >= n || seen[index]) {
            throw std::invalid_argument("BVH cycle/shared node");
        }
        seen[index] = 1;
        auto p = node_record(data_.get(), index);
        for (unsigned a = 0; a < 3; ++a) {
            if (read_uint_le(p + 2 * a, 2) > read_uint_le(p + 6 + 2 * a, 2)) {
                throw std::invalid_argument("Inverted BVH bounds");
            }
        }
        const auto [first, leaf_size] = node_range(p);
        if (leaf_size) {
            if (leaf_size > 16 || std::uint64_t(first) + leaf_size > f) {
                throw std::invalid_argument("Invalid BVH leaf");
            }
            for (auto i = first; i < first + leaf_size; ++i) {
                if (covered[i]++) {
                    throw std::invalid_argument("Duplicate BVH triangle");
                }
                for (auto id : triangle(i)) {
                    auto v = vertex(id);
                    for (unsigned a = 0; a < 3; ++a) {
                        Rational lo =
                            exact(scene.lo[a]) + (exact(scene.hi[a]) - exact(scene.lo[a])) *
                                                     read_uint_le(p + 2 * a, 2) / 65535;
                        Rational hi =
                            exact(scene.lo[a]) + (exact(scene.hi[a]) - exact(scene.lo[a])) *
                                                     read_uint_le(p + 6 + 2 * a, 2) / 65535;
                        if (exact(v[a]) < lo || exact(v[a]) > hi) {
                            throw std::invalid_argument("Nonconservative BVH bounds");
                        }
                    }
                }
            }
        } else {
            if (first <= index + 1 || first >= n) {
                throw std::invalid_argument("Invalid BVH right child");
            }
            for (auto child : {index + 1, first}) {
                auto b = node_record(data_.get(), child);
                for (unsigned a = 0; a < 3; ++a) {
                    if (read_uint_le(b + 2 * a, 2) < read_uint_le(p + 2 * a, 2) ||
                        read_uint_le(b + 6 + 2 * a, 2) > read_uint_le(p + 6 + 2 * a, 2)) {
                        throw std::invalid_argument("BVH parent bounds do not contain child");
                    }
                }
                visit(child);
            }
        }
    };
    visit(0);
    if (std::find(seen.begin(), seen.end(), 0) != seen.end() ||
        std::find(covered.begin(), covered.end(), 0) != covered.end()) {
        throw std::invalid_argument("Uncovered BVH node/triangle");
    }
}
} // namespace sdf
