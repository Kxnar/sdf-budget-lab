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

struct TreeGainDiagnostics {
    std::size_t internal_nodes{};
    std::size_t negative_gain_nodes{};
    std::size_t increasing_gain_edges{};
    double max_upward_jump{};
    double max_ancestor_deficit{};
    double total_positive_upward_defect{};
    bool is_monotone_nonincreasing{};
    // Marginal split gain g(v) = L(v) - sum_c L(child_c(v)) for internal nodes, 0 for leaves.
    std::vector<double> gains;
};

struct HullBlock {
    std::uint32_t root{};
    std::size_t size{};
    std::size_t cumulative_splits{};
    double gain{};
    double average_gain{};
    double cumulative_loss{};
    // Internal nodes belonging to this condensed block in parent-before-child order.
    std::vector<std::uint32_t> nodes;
};

struct ConvexHull {
    double root_loss{};
    std::size_t internal_nodes{};
    std::size_t max_block_size{};
    std::size_t merges{};
    std::size_t heap_pops{};
    // Positive-average-gain condensed blocks in non-increasing Gittins-index order.
    std::vector<HullBlock> blocks;

    double lower_bound(std::size_t splits) const;
    double lower_bound_bytes(const CandidateTree& tree, std::size_t bytes) const;
    bool is_exact_breakpoint(std::size_t splits) const;
    double integrality_gap_bound(std::size_t splits) const;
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

TreeGainDiagnostics analyze_tree_gains(const CandidateTree& tree, double tol = 1e-12);
ConvexHull compute_convex_hull(const CandidateTree& tree);
Allocation exact_allocate(const CandidateTree& tree, std::size_t bytes);
// O(N log N) Gittins-order allocator: exact at every hull breakpoint and bounded in between.
Allocation gittins_allocate(const CandidateTree& tree, std::size_t bytes);
// horizon counts the root split AND descendant splits in a committed bundle.
// best_prefix retains the lowest-loss feasible intermediate result.
Allocation lookahead_allocate(const CandidateTree& tree, std::size_t bytes, std::size_t horizon = 1,
                              bool best_prefix = true);
} // namespace sdf
