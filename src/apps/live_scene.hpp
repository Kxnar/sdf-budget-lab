#pragma once
#include "live_codec.hpp"
#include "live_geometry.hpp"
#include "live_grid.hpp"
#include <cstdio>

namespace live {
constexpr unsigned probe_count = 4096;
constexpr double near_band = .02;
// The ends of the page's slider, in bytes.
constexpr std::size_t smallest_budget = 4 * 1024, largest_budget = 128 * 1024;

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

// The points that a field is fitted to. The settings are those of the brick study: half of
// the points lie near the surface with noise 0.02. The seed depends on the object.
inline Samples training_for(const Shape& shape, unsigned id) {
    auto training =
        training_points(shape.distance, shape.surface, Codec::training_count, 912711 + id, .02);
    if (id == mesh_id) {
        // The noise uses the library's log, whose last bit differs between browser
        // and native builds. Float coordinates give both the same points.
        for (auto& s : training) {
            s.point = {float(s.point.x), float(s.point.y), float(s.point.z)};
            s.distance = shape.distance(s.point);
        }
    }
    return training;
}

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
        const auto training = training_for(shape, id);
        progress(.1);
        return Codec(
            shape.distance, training, [&](double done) { progress(.1 + .9 * done); },
            smallest_budget, largest_budget);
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

    Solution solve(std::size_t budget) {
        Solution s{codec.allocate(budget), ByteGrid::fitted(probes.reference, budget), {}};
        const auto plain = ByteGrid::plain(probes.reference, budget);
        s.record = "{\"budget\":" + std::to_string(budget) +
                   ",\"total\":" + std::to_string(probes.centres.size()) +
                   describe("adaptive", s.field, "leaves", s.field.leaf_count()) +
                   describe("grid", s.grid, "side", s.grid.resolution()) +
                   describe("plain", plain, "side", plain.resolution()) + "}";
        return s;
    }
};
} // namespace live
