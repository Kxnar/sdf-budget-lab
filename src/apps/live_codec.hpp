#pragma once
#include "sdf/brick.hpp"

// The solver's stored field, from fitting to queries. Everything that depends on
// how a leaf is encoded is in this file and in docs/live/codec.js and codec.glsl.
// To try another encoding, keep these members and replace the three files.
namespace live {
using namespace sdf;
using Progress = std::function<void(double)>;

class Codec {
    Distance source;
    BrickTree tree;
    std::unique_ptr<BrickField> field;
    unsigned leaves{};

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
    Codec(const Distance& f, const Samples& training, std::size_t, const Progress& progress)
        : source(f), tree(fit(f, training, progress)) {}

    // Once per budget.
    void allocate(std::size_t bytes) {
        const auto plan = brick_allocate(tree, bytes);
        // Read the payload back, so queries use only the stored bytes.
        field = std::make_unique<BrickField>(BrickField(source, tree, plan).payload(), tree.domain);
        leaves = field->leaves().size();
    }

    double query(Vec3 p) const {
        return field->query(p);
    }

    const unsigned char* data() const {
        return field->payload().data();
    }

    std::size_t size() const {
        return field->payload_bytes();
    }

    unsigned cells() const {
        return leaves;
    }
};
} // namespace live
