#pragma once
#include "live_codec.hpp"
#include "sdf/precision.hpp"
#include <cstring>

namespace live {
// A dense 8-bit grid. One float minimum and one float scale cover all samples,
// so the payload is 8 + side cubed bytes.
class ByteGrid {
    std::size_t n{};
    std::vector<unsigned char> bytes;

    ByteGrid(const std::vector<double>& samples, std::size_t side) : n(side), bytes(size(side)) {
        const auto range = std::minmax_element(samples.begin(), samples.end());
        const float lo = *range.first;
        const float scale = static_cast<float>((*range.second - lo) / 255.);
        std::memcpy(bytes.data(), &lo, 4);
        std::memcpy(bytes.data() + 4, &scale, 4);
        for (std::size_t i = 0; i < samples.size(); ++i) {
            bytes[i + 8] =
                scale > 0 ? std::clamp(std::round((samples[i] - lo) / scale), 0., 255.) : 0;
        }
    }

    static std::size_t size(std::size_t side) {
        return 8 + side * side * side;
    }

    // Samples per side of the largest grid that fits.
    static std::size_t largest(std::size_t cap) {
        std::size_t side = 2;
        while (size(side + 1) <= cap) {
            ++side;
        }
        return side;
    }

  public:
    explicit ByteGrid(std::vector<unsigned char> payload) : bytes(std::move(payload)) {
        n = std::size_t(std::round(std::cbrt(double(bytes.size()) - 8)));
        if (n < 2 || size(n) != bytes.size()) {
            throw std::invalid_argument("Malformed grid payload");
        }
    }

    // Samples from the same least-squares fit that the solver's leaves use.
    static ByteGrid fitted(const Distance& source, std::size_t cap) {
        const auto side = largest(cap);
        return ByteGrid(fitted_samples(source, side), side);
    }

    // The source's own values at the grid points.
    static ByteGrid plain(const Distance& source, std::size_t cap) {
        const UniformGrid samples(source, 4 * (cap - 8) + sizeof(UniformGrid));
        const auto side = samples.resolution();
        return ByteGrid({samples.data(), samples.data() + side * side * side}, side);
    }

    double query(Vec3 p) const {
        std::array<std::size_t, 3> base;
        Vec3 t;
        for (int k = 0; k < 3; ++k) {
            const double v = (p[k] + 1) * .5 * (n - 1);
            base[k] = std::min(std::size_t(v), n - 2);
            t[k] = v - base[k];
        }
        EncodedCorners cube;
        cube.encoding = Encoding::q8;
        std::memcpy(cube.data.data(), bytes.data(), 8);
        for (unsigned i = 0; i < 8; ++i) {
            const auto at =
                base[0] + (i & 1) + n * (base[1] + ((i >> 1) & 1) + n * (base[2] + (i >> 2)));
            cube.data[i + 8] = bytes[at + 8];
        }
        return interpolate(cube.decode(), {{0, 0, 0}, {1, 1, 1}}, t);
    }

    std::size_t resolution() const {
        return n;
    }

    const std::vector<unsigned char>& payload() const {
        return bytes;
    }
};
} // namespace live
