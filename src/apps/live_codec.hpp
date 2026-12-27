#pragma once
#include "sdf/brick_solver.hpp"

// The solver's stored field, from fitting to queries. Everything that depends on
// how a leaf is encoded is in this file and in docs/live/codec.js and codec.glsl.
// To try another encoding, keep these names and replace the three files.
namespace live {
using namespace sdf;
using Progress = std::function<void(double)>;

// Built from the packed bytes alone. A query blends the leaves around the point,
// so the field has no steps where leaves meet.
class StoredField {
    BrickField field;

  public:
    explicit StoredField(std::vector<unsigned char> payload) : field(std::move(payload)) {}

    double query(Vec3 p) const {
        return field.query_blended(p);
    }

    const std::vector<unsigned char>& payload() const {
        return field.payload();
    }

    std::size_t leaf_count() const {
        return field.leaves().size();
    }
};

// The leaves' least-squares fit applied to one lattice, x fastest. The grid that
// the page compares against gets these samples.
inline std::vector<double> fitted_samples(const Distance& source, std::size_t side) {
    return fit_brick_samples(source, {}, side - 1);
}

class Codec {
    BrickSolver solver;

    static BrickSolver fit(const Distance& source, const Samples& training,
                           const Progress& progress, std::size_t smallest, std::size_t largest) {
        BrickOptions options;
        // Every C++ library then writes the same payload.
        options.ordered_ties = true;
        // About as many distance queries as an object needs, for the progress bar.
        constexpr double calls = 6e6;
        // The solver keeps its source for later budgets, which report nothing.
        const auto left = std::make_shared<std::size_t>(std::size_t(calls));
        const Distance counted = [=, report = &progress](Vec3 p) {
            if (*left && --*left % 65536 == 0) {
                (*report)(1 - double(*left) / calls);
            }
            return source(p);
        };
        BrickSolver result(counted, training, options);
        result.prepare(smallest, largest);
        *left = 0;
        return result;
    }

  public:
    static constexpr unsigned training_count = 131072;

    // The slow part, once per object, for budgets in the given range.
    Codec(const Distance& source, const Samples& training, const Progress& progress,
          std::size_t smallest, std::size_t largest)
        : solver(fit(source, training, progress, smallest, largest)) {}

    // Once per budget. Goes through the payload, so queries use only the stored bytes.
    StoredField allocate(std::size_t bytes) {
        return StoredField(solver.solve(bytes).field.payload());
    }

    std::size_t oracle_calls() const {
        return solver.stats().oracle_calls;
    }
};
} // namespace live
