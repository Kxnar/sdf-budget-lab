#pragma once
#include "sdf/allocation.hpp"

namespace sdf {
enum class Encoding : unsigned char { branch = 0, f32 = 1, q16 = 2, q8 = 3 };

struct EncodedCorners {
    std::array<unsigned char, 32> data{};
    Encoding encoding = Encoding::f32;
    std::size_t payload_bytes() const;
    Corners decode() const;
};

EncodedCorners encode_corners(const Corners& values, Encoding encoding);

struct PrecisionNode {
    std::array<EncodedCorners, 3> corners;
    std::array<double, 3> loss{};
};

struct RefinementCandidate {
    std::size_t node{}, fitting_count{};
    Box box;
    double q8_loss{};
};

// Gauss fits the trilinear coefficients at eight interior points. The retained
// values are then extrapolated vertex coefficients, not vertex samples.
// Guarded also samples the eight vertices to repair sign disagreements and
// limit negative extrapolation before encoding. No continuity guarantee.
enum class LeafFit { vertices, gauss, guarded };

struct PrecisionTree {
    CandidateTree spatial;
    std::vector<PrecisionNode> nodes;
    PrecisionTree(const Distance& oracle, const Samples& fit, unsigned depth, Box box = {},
                  CornerEvaluation evaluation = CornerEvaluation::legacy);
    // Full through depth five, then at most 4096 occupied parents per level.
    // PrecisionDP still optimizes exactly over prunings of these candidates.
    static PrecisionTree sparse(const Distance& oracle, const Samples& fit, unsigned depth,
                                std::size_t parents_per_level, LeafFit mode, Box box = {});

    // Append children of the top positive-SSE depth-five cells only. Ranking
    // uses the original fitting pool and decoded q8 residuals, never probes.
    // Call once, on a full depth-five tree, with its original fitting samples.
    std::vector<RefinementCandidate> refine_depth_six(const Distance& oracle, const Samples& fit,
                                                      std::size_t max_parents);
    // Generalization experiment only: rank existing depth-six terminal cells
    // on an explicit allocation/ranking pool, then append depth-seven children.
    std::vector<RefinementCandidate>
    refine_depth_seven(const Distance& oracle, const Samples& ranking, std::size_t max_parents);
};

struct PrecisionAllocation {
    std::vector<Encoding> choice;
    double loss{};
    std::size_t bytes{}, branches{};
    std::array<std::size_t, 3> leaves{};
};

// One contiguous allocation: 4-byte tagged descriptors and aligned leaf payloads.
// The tag occupies the low two bits of a byte offset; branches point to eight
// contiguous child descriptors. No internal corner values are retained.
class PackedField {
    Box domain_;
    // Payloads are four-byte aligned. Keep the prefix flag in the byte count so
    // neither the object size nor the serialized descriptors change.
    static constexpr std::size_t unit_prefix = 1;
    std::size_t size_and_flags_{};
    std::unique_ptr<unsigned char[]> data_;

    void finish_packing(std::size_t size);
    double query_xyz(double x, double y, double z) const;

  public:
    PackedField(const PrecisionTree& tree, const PrecisionAllocation& allocation);
    // Diagnostic full subdivision, independent of fitting samples and tree DP.
    // Corner queries are made only at terminal cells; duplicates are counted.
    PackedField(const Distance& oracle, unsigned depth, Encoding encoding,
                std::size_t& oracle_calls, Box domain = {});

    // Pass three scalars through dispatch so x86-64 callers can keep them in registers.
    double query(Vec3 p) const {
        return query_xyz(p.x, p.y, p.z);
    }

    // Write one distance per input in order. Input and output must not overlap.
    // An out-of-domain point throws as in query(), possibly after a partial write.
    void query_batch(const Vec3* points, double* out, std::size_t count) const;
    void query_batch(const Samples& samples, double* out) const;

    std::size_t bytes() const {
        return sizeof(*this) + payload_bytes();
    }

    const unsigned char* data() const {
        return data_.get();
    }

    std::size_t payload_bytes() const {
        return size_and_flags_ & ~unit_prefix;
    }
};

// Exact Pareto-frontier tree knapsack; no cost rounding beyond exact 4-byte units.
// A fixed encoding restricts leaf choices; branch permits all three encodings.
class PrecisionDP {
    struct State {
        std::size_t units{};
        double loss{};
        Encoding encoding = Encoding::branch;
        std::array<std::size_t, 8> children{};
    };

    const PrecisionTree& tree_;
    std::size_t budget_;
    std::vector<std::vector<State>> tables_;

  public:
    std::size_t transitions{}, states{};
    PrecisionDP(const PrecisionTree& tree, std::size_t max_bytes,
                Encoding fixed = Encoding::branch);
    PrecisionAllocation allocate(std::size_t bytes) const;
};
} // namespace sdf
