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

    static BrickTree fit(const Distance& source, const Samples& training, bool quick,
                         const Progress& progress) {
        BrickOptions options;
        if (quick) {
            options.parents_per_level = 1024;
        }
        // The distance queries that the candidates need, for the progress bar.
        const double calls = 3.4e6 + 18688. * options.parents_per_level;
        unsigned done = 0;
        const Distance counted = [&](Vec3 p) {
            if (++done % 262144 == 0) {
                progress(std::min(1., done / calls));
            }
            return source(p);
        };
        return BrickTree(counted, training, options);
    }

  public:
    static constexpr unsigned training_count = 131072;

    // The slow part, once per object. The quick setting is for fitting in a browser.
    // It splits 1,024 cells per level instead of the study's 4,096.
    Codec(const Distance& f, const Samples& training, bool quick, const Progress& progress)
        : source(f), tree(fit(f, training, quick, progress)) {}

    // Once per budget. Goes through the payload, so queries use only the stored bytes.
    StoredField allocate(std::size_t bytes) const {
        const auto plan = brick_allocate(tree, bytes);
        return StoredField(BrickField(source, tree, plan).payload(), tree.domain);
    }
};
} // namespace live
