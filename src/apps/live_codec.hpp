#pragma once
#include "sdf/precision.hpp"

// The solver's stored field, from fitting to queries. Everything that depends on
// how a leaf is encoded is in this file and in docs/live/codec.js and codec.glsl.
// To try another encoding, keep these members and replace the three files.
namespace live {
using namespace sdf;
using Progress = std::function<void(double)>;

class Codec {
    PrecisionTree tree;
    PrecisionDP solver;
    std::unique_ptr<PackedField> field;
    unsigned leaves{};

    // Full to depth five, then up to 4,096 parents per level to depth eight.
    static PrecisionTree fit(const Distance& source, const Samples& training,
                             const Progress& progress) {
        constexpr double calls = 8. * (37449 + 8 * 3 * 4096);
        unsigned done = 0;
        const Distance counted = [&](Vec3 p) {
            if (++done % 65536 == 0) {
                progress(.8 * done / calls);
            }
            return source(p);
        };
        return PrecisionTree::sparse(counted, training, 8, 4096, LeafFit::gauss);
    }

  public:
    // The slow part, once per object.
    Codec(const Distance& source, const Samples& training, std::size_t max_bytes,
          const Progress& progress)
        : tree(fit(source, training, progress)),
          // Budgets here mean stored bytes. The library also counts its C++ wrapper,
          // whose size differs between native and wasm32 builds.
          solver(tree, max_bytes + sizeof(PackedField), Encoding::q8) {}

    Codec(const Codec&) = delete; // The solver refers to the tree.

    // The fast part, once per budget.
    void allocate(std::size_t bytes) {
        const auto allocation = solver.allocate(bytes + sizeof(PackedField));
        field = std::make_unique<PackedField>(tree, allocation);
        leaves = allocation.leaves[2];
    }

    double query(Vec3 p) const {
        return field->query(p);
    }

    const unsigned char* data() const {
        return field->data();
    }

    std::size_t size() const {
        return field->payload_bytes();
    }

    unsigned cells() const {
        return leaves;
    }
};
} // namespace live
