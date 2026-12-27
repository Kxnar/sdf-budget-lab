#pragma once
#include "live_geometry.hpp"
#include "sdf/precision.hpp"

namespace live {
constexpr unsigned max_budget = 256 * 1024;
constexpr unsigned probe_count = 4096;

struct Scene {
    Distance reference;
    Samples probes;
    std::unique_ptr<PrecisionTree> tree;
    std::unique_ptr<PrecisionDP> solver;
    std::unique_ptr<PackedField> field;
    std::unique_ptr<UniformGrid> grid;

    explicit Scene(Distance oracle) : reference(std::move(oracle)) {
        // Exact float coordinates let the GPU and C++ query the same points.
        std::uint32_t state = 0x45cbab93;
        auto draw = [&]() {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            return (state >> 8) / 8388608. - 1.;
        };
        Samples fit;
        for (unsigned i = 0; i < 131072; ++i) {
            const Vec3 p{draw(), draw(), draw()};
            const double d = reference(p);
            if (std::abs(d) < .055 || i % 32 == 0) {
                fit.push_back({p, d});
            }
        }
        tree = std::make_unique<PrecisionTree>(reference, fit, 5, Box{},
                                               CornerEvaluation::deduplicated);
        tree->refine_depth_six(reference, fit, 768);
        // The wire format is the payload. Account for the ABI-dependent C++
        // wrapper only when calling the library, on both native and wasm32.
        solver =
            std::make_unique<PrecisionDP>(*tree, max_budget + sizeof(PackedField), Encoding::q8);
        for (unsigned i = 0; i < probe_count; ++i) {
            const Vec3 p{draw(), draw(), draw()};
            probes.push_back({p, reference(p)});
        }
    }

    void allocate(unsigned bytes) {
        const auto allocation = solver->allocate(bytes + sizeof(PackedField));
        field = std::make_unique<PackedField>(*tree, allocation);
    }

    void uniform(unsigned bytes) {
        if (grid) {
            const auto n = grid->resolution();
            if (n * n * n * 4 <= bytes && (n + 1) * (n + 1) * (n + 1) * 4 > bytes) {
                return;
            }
        }
        grid = std::make_unique<UniformGrid>(reference, bytes + sizeof(UniformGrid));
    }
};

} // namespace live
