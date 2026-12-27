#pragma once
#include "sdf/brick.hpp"

// The solver's stored field, from fitting to queries. Everything that depends on
// how a leaf is encoded is in this file and in docs/live/codec.js and codec.glsl.
// To try another encoding, keep these names and replace the three files.
namespace live {
using namespace sdf;
using Progress = std::function<void(double)>;

// Built from the packed bytes alone, with query(p) and payload().
using StoredField = BrickField;

inline std::size_t leaf_count(const StoredField& field) {
    return field.leaves().size();
}

// The leaves' least-squares fit applied to one lattice, x fastest. The grid that
// the page compares against gets these samples.
inline std::vector<double> fitted_samples(const Distance& source, std::size_t side) {
    return fit_brick_samples(source, {}, side - 1);
}

class Codec {
    Distance source;
    BrickTree tree;

    static BrickTree fit(const Distance& source, const Samples& training,
                         const Progress& progress) {
        // About 27 million calls for the default candidates.
        constexpr double calls = 27e6;
        unsigned done = 0;
        const Distance counted = [&](Vec3 p) {
            if (++done % 262144 == 0) {
                progress(std::min(1., done / calls));
            }
            return source(p);
        };
        return BrickTree(counted, training);
    }

  public:
    static constexpr unsigned training_count = 131072;

    // The slow part, once per object.
    Codec(const Distance& f, const Samples& training, const Progress& progress)
        : source(f), tree(fit(f, training, progress)) {}

    // Once per budget. Goes through the payload, so queries use only the stored bytes.
    StoredField allocate(std::size_t bytes) const {
        const auto plan = brick_allocate(tree, bytes);
        return StoredField(BrickField(source, tree, plan).payload(), tree.domain);
    }
};
} // namespace live
