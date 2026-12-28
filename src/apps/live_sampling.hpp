#pragma once
#include "sdf/field.hpp"
#include <functional>

namespace live {
using namespace sdf;
using Sampler = std::function<Vec3(std::mt19937_64&)>;

// Values at the centres of 32 cubed cells rule out points far from the surface.
// Every built-in field changes by at most 1.03 per unit of distance and meshes
// by 1, so the 1.1 below leaves a margin.
class Coarse {
    static constexpr int side = 32;
    std::vector<double> values;

  public:
    explicit Coarse(const Distance& source) {
        for (int i = 0; i < side * side * side; ++i) {
            const auto at = [](int k) { return (k + .5) * 2 / side - 1; };
            values.push_back(
                std::abs(source({at(i % side), at(i / side % side), at(i / side / side)})));
        }
    }

    // True only if the source is further than `level` from zero, with one sign,
    // everywhere within `reach` of p.
    bool clear(Vec3 p, double reach, double level) const {
        int index[3];
        for (int k = 0; k < 3; ++k) {
            index[k] = std::min(int((p[k] + 1) * .5 * side), side - 1);
        }
        const double radius = std::sqrt(3.) / side + reach;
        return values[index[0] + side * (index[1] + side * index[2])] > 1.1 * radius + level;
    }
};

// Surface points for a formula that supplies distances only. Take the crossings
// of random isotropic segments of length 0.02 and bisect each one. Segments in
// a clear cell are skipped after their draws, which leaves the result unchanged.
class CrossingSampler {
    Distance source;
    std::shared_ptr<Coarse> coarse;

  public:
    explicit CrossingSampler(Distance f)
        : source(std::move(f)), coarse(std::make_shared<Coarse>(source)) {}

    Vec3 operator()(std::mt19937_64& rng) const {
        for (;;) {
            const Vec3 centre{2 * unit(rng) - 1, 2 * unit(rng) - 1, 2 * unit(rng) - 1};
            const double z = 2 * unit(rng) - 1, a = 6.283185307179586 * unit(rng);
            if (coarse->clear(centre, .01, 0)) {
                continue;
            }
            const double r = std::sqrt(1 - z * z);
            const Vec3 offset = Vec3{r * std::cos(a), r * std::sin(a), z} * .01;
            Vec3 left = centre - offset, right = centre + offset;
            if (!Box{}.contains(left) || !Box{}.contains(right)) {
                continue;
            }
            const bool negative = source(left) < 0;
            if ((source(right) < 0) == negative) {
                continue;
            }
            for (int j = 0; j < 40; ++j) {
                const Vec3 mid = (left + right) * .5;
                ((source(mid) < 0) == negative ? left : right) = mid;
            }
            return (left + right) * .5;
        }
    }
};

// sample_queries leaves the normal draw and the shuffle to the C++ library, and
// libc++ (used by Emscripten) orders them differently from libstdc++. Write out
// the libstdc++ steps so a browser fits the same points as the native studies.
// tests/live_native.cpp compares this with sample_queries itself.
inline Samples training_points(const Distance& distance, const Sampler& surface, unsigned count,
                               std::uint64_t seed, double noise) {
    std::mt19937_64 rng(seed);
    const auto canonical = [&]() { return double(rng()) * 0x1p-64; };
    double saved = 0;
    bool ready = false;
    const auto gaussian = [&]() {
        if (ready) {
            ready = false;
            return saved * noise;
        }
        double x, y, square;
        do {
            x = 2 * canonical() - 1;
            y = 2 * canonical() - 1;
            square = x * x + y * y;
        } while (square > 1 || square == 0);
        const double scale = std::sqrt(-2 * std::log(square) / square);
        saved = x * scale;
        ready = true;
        return y * scale * noise;
    };
    Samples result;
    result.reserve(count);
    for (unsigned i = 0; i < count; ++i) {
        Vec3 p;
        if (i < count / 2) {
            // GCC draws the noise first in sample_queries' surface + noise.
            const Vec3 offset{gaussian(), gaussian(), gaussian()};
            p = surface(rng) + offset;
            for (int k = 0; k < 3; ++k) {
                p[k] = std::clamp(p[k], -1., 1.);
            }
        } else {
            p = Box{}.point({unit(rng), unit(rng), unit(rng)});
        }
        result.push_back({p, distance(p)});
    }
    // An unbiased draw below n from the high half of a 128-bit product.
    const auto below = [&](std::uint64_t n) {
        for (;;) {
            const auto product = static_cast<unsigned __int128>(rng()) * n;
            if (std::uint64_t(product) >= (0 - n) % n) {
                return std::uint64_t(product >> 64);
            }
        }
    };
    unsigned i = 1;
    if (count % 2 == 0) {
        std::swap(result[i], result[below(2)]);
        ++i;
    }
    for (; i < count; i += 2) {
        const auto pick = below(std::uint64_t(i + 1) * (i + 2));
        std::swap(result[i], result[pick / (i + 2)]);
        std::swap(result[i + 1], result[pick % (i + 2)]);
    }
    return result;
}
} // namespace live
