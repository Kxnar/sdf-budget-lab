#pragma once
#include "compact_layout.hpp"
#include <boost/multiprecision/cpp_int.hpp>

namespace sdf::compact_detail {
using Rational = boost::multiprecision::cpp_rational;
using Integer = boost::multiprecision::cpp_int;

inline Rational exact(double d) {
    if (!std::isfinite(d)) {
        throw std::invalid_argument("Nonfinite exact predicate input");
    }
    if (d == 0) {
        return Rational(0);
    }
    auto value = double_bits(d);
    auto mantissa = value & ((std::uint64_t(1) << 52) - 1);
    int exponent = int((value >> 52) & 2047);
    if (exponent) {
        mantissa |= std::uint64_t(1) << 52;
        exponent -= 1075;
    } else {
        exponent = -1074;
    }
    Rational r = Integer(mantissa);
    if (exponent < 0) {
        r /= Integer(1) << (-exponent);
    } else {
        r *= Integer(1) << exponent;
    }
    if (value >> 63) {
        r = -r;
    }
    return r;
}

struct RVec {
    Rational x, y, z;
};

inline RVec rational(Vec3 p) {
    return {exact(p.x), exact(p.y), exact(p.z)};
}

inline RVec subtract(const RVec& a, const RVec& b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}

inline RVec cross_exact(const RVec& a, const RVec& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

inline Rational dot_exact(const RVec& a, const RVec& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
} // namespace sdf::compact_detail
