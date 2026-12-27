#pragma once
#include "live_codec.hpp"
#include "live_geometry.hpp"
#include "sdf/precision.hpp"
#include <cstring>

namespace live {
constexpr unsigned max_budget = 128 * 1024;
constexpr unsigned probe_count = 4096;
constexpr double near_band = .02;

// A dense 8-bit grid. One float minimum and one float scale cover all samples,
// so the payload is 8 + side cubed bytes.
class ByteGrid {
    std::size_t n;
    std::vector<unsigned char> bytes;

    static std::vector<double> at_vertices(const Distance& source, std::size_t cap) {
        const UniformGrid samples(source, 4 * (cap - 8) + sizeof(UniformGrid));
        const auto n = samples.resolution();
        return {samples.data(), samples.data() + n * n * n};
    }

  public:
    static std::size_t side(std::size_t cap) {
        std::size_t n = 2;
        while ((n + 1) * (n + 1) * (n + 1) + 8 <= cap) {
            ++n;
        }
        return n;
    }

    // Any samples on the grid, x fastest.
    ByteGrid(const std::vector<double>& samples, std::size_t side)
        : n(side), bytes(8 + side * side * side) {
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

    // The source's own values at the largest grid that fits.
    ByteGrid(const Distance& source, std::size_t cap)
        : ByteGrid(at_vertices(source, cap), side(cap)) {}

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

    const std::vector<unsigned char>& data() const {
        return bytes;
    }
};

struct Measures {
    double volume{}, near{};
    unsigned inside{};
};

// One fitted object. Construction does all the work that depends on the object.
// field->allocate() then solves for a budget from the finished tables.
struct Scene {
    Distance reference;
    std::vector<Vec3> centres;
    Samples volume, near;
    std::unique_ptr<Codec> field;
    std::map<std::size_t, ByteGrid> grids;
    const ByteGrid* grid{};

    Scene(
        Shape shape, unsigned id, const Progress& progress = [](double) {})
        : reference(std::move(shape.distance)), centres(std::move(shape.centres)) {
        progress(0);
        measurement_points();
        progress(.1);
        // The settings of the brick study: 131,072 points, half of them
        // near the surface with noise 0.02. Only the seed depends on the object.
        const auto training =
            training_points(reference, shape.surface, Codec::training_count, 912711 + id, .02);
        progress(.2);
        field = std::make_unique<Codec>(reference, training, max_budget,
                                        [&](double done) { progress(.2 + .8 * done); });
        progress(1);
    }

    void uniform(unsigned bytes) {
        const auto n = ByteGrid::side(bytes);
        auto found = grids.find(n);
        if (found == grids.end()) {
            found = grids.emplace(n, ByteGrid(reference, bytes)).first;
        }
        grid = &found->second;
    }

    // Build one more grid that the slider can ask for. False when none are left.
    bool prepare_grid() {
        for (auto n = ByteGrid::side(4096); n <= ByteGrid::side(max_budget); ++n) {
            if (!grids.count(n)) {
                grids.emplace(n, ByteGrid(reference, n * n * n + 8));
                return true;
            }
        }
        return false;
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

  private:
    // Points that only the measurements see, from one fixed stream. Exact float
    // coordinates let the GPU and C++ query the same places. The first 131,072
    // draws are skipped because the recorded measurements also start there.
    void measurement_points() {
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
};
} // namespace live
