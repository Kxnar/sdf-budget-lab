#pragma once
#include "sdf/field.hpp"
#include <algorithm>
#include <cstring>

namespace brick {
using namespace sdf;

// Catmull-Rom weights of the four samples around a point that lies t past the second.
inline std::array<double, 4> cubic_weights(double t) {
    const double s = 1 - t;
    return {-.5 * t * s * s, 1 + t * t * (1.5 * t - 2.5), 1 + s * s * (1.5 * s - 2.5),
            -.5 * s * t * t};
}

// A uniform grid with one float offset and step for all samples. At eight bits
// with vertex samples this is the plain q8 grid of the earlier comparison.
class PackedGrid {
    unsigned side_, bits_;
    float low_{}, step_{};
    std::vector<unsigned char> data_;

    unsigned code(std::size_t i) const {
        const std::size_t bit = i * bits_;
        const unsigned word = data_[bit / 8] | unsigned(data_[bit / 8 + 1]) << 8;
        return word >> (bit % 8) & ((1u << bits_) - 1);
    }

    template <class Read> double blend(Vec3 p, Read read) const {
        std::array<std::size_t, 3> i;
        Vec3 t;
        for (int k = 0; k < 3; ++k) {
            const double v = (p[k] + 1) * .5 * (side_ - 1);
            i[k] = std::min(std::size_t(v), std::size_t(side_ - 2));
            t[k] = v - double(i[k]);
        }
        const std::size_t dy = side_, dz = dy * dy, base = i[0] + dy * i[1] + dz * i[2];
        const auto row = [&](std::size_t j) {
            const double a = read(j), b = read(j + 1);
            return a + (b - a) * t.x;
        };
        const double a = row(base), b = row(base + dy), c = row(base + dz), d = row(base + dy + dz);
        const double u = a + (b - a) * t.y, v = c + (d - c) * t.y;
        return low_ + double(step_) * (u + (v - u) * t.z);
    }

  public:
    // The cell a coordinate falls in, and how far into it.
    static std::pair<unsigned, double> cell(double p, unsigned side) {
        const double v = (p + 1) * .5 * (side - 1);
        const unsigned i = std::min(unsigned(v), side - 2);
        return {i, v - i};
    }

    static std::size_t bytes(unsigned side, unsigned bits) {
        return 8 + (std::size_t(side) * side * side * bits + 7) / 8;
    }

    static unsigned largest(std::size_t cap, unsigned bits) {
        unsigned side = 2;
        while (bytes(side + 1, bits) <= cap) {
            ++side;
        }
        return side;
    }

    PackedGrid(const std::vector<double>& samples, unsigned side, unsigned bits)
        : side_(side), bits_(bits), data_(bytes(side, bits) - 8 + 1) {
        const auto [lo, hi] = std::minmax_element(samples.begin(), samples.end());
        const unsigned top = (1u << bits) - 1;
        low_ = float(*lo);
        step_ = float((*hi - low_) / top);
        for (std::size_t i = 0; i < samples.size(); ++i) {
            const double value = step_ > 0 ? std::round((samples[i] - low_) / step_) : 0;
            const unsigned word = unsigned(std::clamp(value, 0., double(top))) << (i * bits % 8);
            data_[i * bits / 8] |= static_cast<unsigned char>(word);
            data_[i * bits / 8 + 1] |= static_cast<unsigned char>(word >> 8);
        }
    }

    double query(Vec3 p) const {
        return bits_ == 8 ? blend(p, [&](std::size_t i) { return double(data_[i]); })
                          : blend(p, [&](std::size_t i) { return double(code(i)); });
    }

    double sample(std::size_t i) const {
        return low_ + double(step_) * code(i);
    }

    // The same samples read with Catmull-Rom interpolation, for eight bits. Outside the
    // grid its outermost samples repeat.
    double query_cubic(Vec3 p) const {
        std::array<std::array<double, 4>, 3> w;
        std::array<std::array<std::size_t, 4>, 3> at;
        std::array<unsigned, 3> i;
        std::size_t stride = 1;
        for (int k = 0; k < 3; ++k) {
            const auto [first, t] = cell(p[k], side_);
            const auto weights = cubic_weights(t);
            i[k] = first;
            for (unsigned j = 0; j < 4; ++j) {
                w[k][j] = weights[j];
                at[k][j] = stride * std::min(std::max(first + j, 1u) - 1, side_ - 1);
            }
            stride *= side_;
        }
        // Copy the 64 codes first: the sums then run on several of them at once.
        std::array<unsigned char, 64> codes;
        const bool inner = i[0] > 0 && i[0] + 2 < side_;
        for (int z = 0; z < 4; ++z) {
            for (int y = 0; y < 4; ++y) {
                const unsigned char* c = &data_[at[2][z] + at[1][y]];
                unsigned char* to = &codes[std::size_t(16 * z + 4 * y)];
                if (inner) {
                    std::memcpy(to, c + i[0] - 1, 4);
                } else {
                    for (int x = 0; x < 4; ++x) {
                        to[x] = c[at[0][x]];
                    }
                }
            }
        }
        std::array<double, 16> plane;
        for (int j = 0; j < 16; ++j) {
            plane[j] = w[2][0] * double(codes[j]) + w[2][1] * double(codes[j + 16]) +
                       w[2][2] * double(codes[j + 32]) + w[2][3] * double(codes[j + 48]);
        }
        double sum = 0;
        for (int x = 0; x < 4; ++x) {
            sum += w[0][x] * (w[1][0] * plane[x] + w[1][1] * plane[x + 4] + w[1][2] * plane[x + 8] +
                              w[1][3] * plane[x + 12]);
        }
        return low_ + double(step_) * sum;
    }

    // The same values for many points at once, for eight bits.
    void query(const Vec3* points, double* values, std::size_t count) const {
        constexpr std::size_t block = 64;
        using Lane = std::array<double, block>;
        const std::size_t dy = side_, dz = dy * dy;
        const auto last = std::int32_t(side_) - 2;
        for (std::size_t from = 0; from < count; from += block) {
            const std::size_t n = std::min(block, count - from);
            Lane tx, ty, tz;
            std::array<Lane, 8> corner;
            for (std::size_t i = 0; i < n; ++i) {
                const Vec3 p = points[from + i];
                const double x = (p.x + 1) * .5 * (side_ - 1), y = (p.y + 1) * .5 * (side_ - 1),
                             z = (p.z + 1) * .5 * (side_ - 1);
                const auto ix = std::min(std::int32_t(x), last);
                const auto iy = std::min(std::int32_t(y), last);
                const auto iz = std::min(std::int32_t(z), last);
                tx[i] = x - ix;
                ty[i] = y - iy;
                tz[i] = z - iz;
                const unsigned char* c =
                    &data_[std::size_t(ix) + dy * std::size_t(iy) + dz * std::size_t(iz)];
                corner[0][i] = c[0];
                corner[1][i] = c[1];
                corner[2][i] = c[dy];
                corner[3][i] = c[dy + 1];
                corner[4][i] = c[dz];
                corner[5][i] = c[dz + 1];
                corner[6][i] = c[dz + dy];
                corner[7][i] = c[dz + dy + 1];
            }
            for (std::size_t i = 0; i < n; ++i) {
                const auto mix = [](double a, double b, double t) { return a + (b - a) * t; };
                const double low = mix(mix(corner[0][i], corner[1][i], tx[i]),
                                       mix(corner[2][i], corner[3][i], tx[i]), ty[i]);
                const double high = mix(mix(corner[4][i], corner[5][i], tx[i]),
                                        mix(corner[6][i], corner[7][i], tx[i]), ty[i]);
                values[from + i] = low_ + double(step_) * mix(low, high, tz[i]);
            }
        }
    }

    std::size_t bytes() const {
        return bytes(side_, bits_);
    }

    unsigned side() const {
        return side_;
    }

    unsigned bits() const {
        return bits_;
    }
};

inline PackedGrid plain_grid(const Distance& f, unsigned side) {
    std::vector<double> samples;
    for (unsigned z = 0; z < side; ++z) {
        for (unsigned y = 0; y < side; ++y) {
            for (unsigned x = 0; x < side; ++x) {
                samples.push_back(float(f(Box{}.point(
                    {double(x) / (side - 1), double(y) / (side - 1), double(z) / (side - 1)}))));
            }
        }
    }
    return {samples, side, 8};
}
} // namespace brick
