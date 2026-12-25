#pragma once
#include "sdf/types.hpp"
#include <cstddef>
#include <cstring>

namespace sdf::compact_detail {
inline std::uint16_t read_u16_le(const unsigned char* data) {
#if defined(_WIN32) || (defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
    std::uint16_t v;
    std::memcpy(&v, data, 2);
    return v;
#else
    return static_cast<std::uint16_t>(std::uint16_t(data[0]) | (std::uint16_t(data[1]) << 8));
#endif
}

inline std::uint32_t read_u32_le(const unsigned char* data) {
#if defined(_WIN32) || (defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
    std::uint32_t v;
    std::memcpy(&v, data, 4);
    return v;
#else
    return std::uint32_t(data[0]) | (std::uint32_t(data[1]) << 8) | (std::uint32_t(data[2]) << 16) |
           (std::uint32_t(data[3]) << 24);
#endif
}

inline std::uint64_t read_u64_le(const unsigned char* data) {
#if defined(_WIN32) || (defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
    std::uint64_t v;
    std::memcpy(&v, data, 8);
    return v;
#else
    std::uint64_t v = 0;
    for (std::size_t i = 0; i < 8; ++i) {
        v |= std::uint64_t(data[i]) << (8 * i);
    }
    return v;
#endif
}

inline std::uint64_t read_uint_le(const unsigned char* data, std::size_t bytes) {
    if (bytes == 2) {
        return read_u16_le(data);
    }
    if (bytes == 4) {
        return read_u32_le(data);
    }
    if (bytes == 8) {
        return read_u64_le(data);
    }
    std::uint64_t v = 0;
    for (std::size_t i = 0; i < bytes; ++i) {
        v |= std::uint64_t(data[i]) << (8 * i);
    }
    return v;
}

inline std::uint64_t double_bits(double value) {
    std::uint64_t r;
    std::memcpy(&r, &value, 8);
    return r;
}

inline double read_double_le(const unsigned char* p) {
    auto v = read_u64_le(p);
    double d;
    std::memcpy(&d, &v, 8);
    return d;
}

inline float read_float_le_fast(const unsigned char* p) {
    auto v = read_u32_le(p);
    float f;
    std::memcpy(&f, &v, 4);
    return f;
}

inline Box mesh_domain(const unsigned char* p) {
    return {{read_double_le(p + 32), read_double_le(p + 40), read_double_le(p + 48)},
            {read_double_le(p + 56), read_double_le(p + 64), read_double_le(p + 72)}};
}

inline std::uint32_t header_count(const unsigned char* p, unsigned i) {
    return read_u32_le(p + 8 + 4 * i);
}

inline std::uint32_t section_offset(const unsigned char* p, unsigned i) {
    return read_u32_le(p + 20 + 4 * i);
}

// Interior records store the right child and a zero count. Leaf records
// store the first triangle and the length of its contiguous range.
inline const unsigned char* node_record(const unsigned char* data, std::uint32_t index) {
    return data + section_offset(data, 2) + std::size_t{20} * index;
}

struct NodeRange {
    std::uint32_t first;
    std::uint32_t count;
};

inline NodeRange node_range(const unsigned char* record) {
    return {read_u32_le(record + 12), read_u32_le(record + 16)};
}
} // namespace sdf::compact_detail
