#pragma once
#include "live_codec.hpp"
#include "live_geometry.hpp"
#include "sdf/precision.hpp"
#include <cstdio>
#include <cstring>

namespace live {
constexpr unsigned probe_count = 4096;
constexpr double near_band = .02;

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

struct Measures {
    double volume{}, near{};
    unsigned inside{};
};

// The points at which every field is measured. None of them is used for fitting.
struct Probes {
    Distance reference;
    std::vector<Vec3> centres;
    Samples volume, near;

    explicit Probes(const Shape& shape) : reference(shape.distance), centres(shape.centres) {
        // One fixed stream. Exact float coordinates let the GPU and C++ query the
        // same places. The first 131,072 draws are skipped because the recorded
        // studies also start there.
        const Coarse coarse(reference);
        std::uint32_t state = 0x45cbab93;
        const auto draw = [&]() {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            return (state >> 8) / 8388608. - 1.;
        };
        for (unsigned i = 0; i < 3 * 131072; ++i) {
            draw();
        }
        for (unsigned i = 0; i < probe_count; ++i) {
            const Vec3 p{draw(), draw(), draw()};
            volume.push_back({p, reference(p)});
        }
        while (near.size() < probe_count) {
            const Vec3 p{draw(), draw(), draw()};
            if (coarse.clear(p, 0, near_band)) {
                continue;
            }
            const double d = reference(p);
            if (std::abs(d) <= near_band) {
                near.push_back({p, d});
            }
        }
    }

    template <class Field> Measures measure(const Field& f) const {
        const auto error = [&](const Samples& samples) {
            double sum = 0;
            for (const auto& s : samples) {
                sum += std::abs(f.query(s.point) - s.distance);
            }
            return sum / samples.size();
        };
        Measures result{error(volume), error(near), 0};
        for (const auto& p : centres) {
            result.inside += f.query(p) < 0;
        }
        return result;
    }
};

// Both fields for one budget. The record is JSON with their sizes and measurements,
// and those of the plain grid. The page reads it from a file or from the worker.
struct Solution {
    StoredField field;
    ByteGrid grid;
    std::string record;
};

// One fitted object. Construction does all the work that does not depend on the budget.
class Scene {
    Codec codec;

    static Codec fit(const Shape& shape, unsigned id, const Progress& progress) {
        progress(0);
        // The settings of the brick study: half of the points lie near the
        // surface with noise 0.02. The seed depends on the object, and a mesh gets the
        // quick setting because it is fitted in the browser.
        const auto training =
            training_points(shape.distance, shape.surface, Codec::training_count, 912711 + id, .02);
        progress(.1);
        return Codec(shape.distance, training, id == mesh_id,
                     [&](double done) { progress(.1 + .9 * done); });
    }

    template <class Field>
    std::string describe(const char* name, const Field& field, const char* parts,
                         std::size_t count) const {
        const auto m = probes.measure(field);
        char text[256];
        std::snprintf(
            text, sizeof text,
            ",\"%s\":{\"bytes\":%zu,\"%s\":%zu,\"kept\":%u,\"near\":%.17g,\"volume\":%.17g}", name,
            field.payload().size(), parts, count, m.inside, m.near, m.volume);
        return text;
    }

  public:
    Probes probes;

    Scene(
        const Shape& shape, unsigned id, const Progress& progress = [](double) {})
        : codec(fit(shape, id, progress)), probes(shape) {}

    Solution solve(std::size_t budget) const {
        Solution s{codec.allocate(budget), ByteGrid::fitted(probes.reference, budget), {}};
        const auto plain = ByteGrid::plain(probes.reference, budget);
        s.record = "{\"budget\":" + std::to_string(budget) +
                   ",\"total\":" + std::to_string(probes.centres.size()) +
                   describe("adaptive", s.field, "leaves", leaf_count(s.field)) +
                   describe("grid", s.grid, "side", s.grid.resolution()) +
                   describe("plain", plain, "side", plain.resolution()) + "}";
        return s;
    }
};
} // namespace live
