#pragma once
#include "sdf/field.hpp"

namespace sdf {
// Build-time data only. Each node's SSE uses the SAME routed fitting samples.
struct CandidateNode {
    AdaptiveField::Node field;
    double loss{};
};

// Use deduplicated only for deterministic oracles. If floating-point rounding
// prevents sharing exact corner coordinates, the build uses legacy evaluation.
enum class CornerEvaluation : unsigned char { legacy = 0, deduplicated = 1 };

struct CandidateTree {
    Box domain;
    std::vector<CandidateNode> nodes;
    // oracle_calls counts logical node-corner evaluations (8 * nodes.size()).
    // physical_oracle_calls counts actual invocations of the oracle callable.
    std::size_t sample_count{}, oracle_calls{}, physical_oracle_calls{};
    CandidateTree(const Distance& oracle, const Samples& samples, unsigned depth, Box box = {},
                  CornerEvaluation evaluation = CornerEvaluation::legacy);
};

struct Allocation {
    std::vector<unsigned char> split;
    double loss{};
    std::size_t splits{}, transitions{}, table_states{}, negative_steps{};
};

// A cap includes the query object and all nodes, including retained parents.
class AllocatedField {
    Box domain_;
    std::size_t count_{};
    std::unique_ptr<AdaptiveField::Node[]> nodes_;

  public:
    AllocatedField(const CandidateTree& tree, const Allocation& allocation);
    double query(Vec3 point) const;

    std::size_t bytes() const {
        return sizeof(*this) + count_ * sizeof(AdaptiveField::Node);
    }

    static std::size_t budget_for_splits(std::size_t splits);
};

Allocation exact_allocate(const CandidateTree& tree, std::size_t bytes);
// horizon counts the root split AND descendant splits in a committed bundle.
// best_prefix retains the lowest-loss feasible intermediate result.
Allocation lookahead_allocate(const CandidateTree& tree, std::size_t bytes, std::size_t horizon = 1,
                              bool best_prefix = true);
} // namespace sdf
