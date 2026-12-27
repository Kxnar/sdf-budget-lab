#pragma once
#include "sdf/field.hpp"

namespace sdf {
// A leaf is a brick of cells^3 trilinear cells that share (cells + 1)^3 samples.
// Samples are packed at `bits` each, as residuals from a plane. Two exceptions
// need fewer header bytes: cells == 0 stores the plane alone, and cells == 1
// stores its eight samples without a plane.
struct BrickKind {
    unsigned cells{}, bits{};
};

// Kind 0 is a branch. Every other valid kind names one leaf layout.
constexpr unsigned char brick_branch = 0;
unsigned brick_kind_count();
BrickKind brick_kind(unsigned char kind);
// Bytes a node of this kind occupies, excluding its one-byte kind.
std::size_t brick_size(unsigned char kind);

// Least-squares samples of a continuous trilinear brick, x fastest, from two
// Gauss points per cell and axis. Shared with the uniform-grid control.
std::vector<double> fit_brick_samples(const Distance& oracle, const Box& box, unsigned cells);

struct BrickOptions {
    // Every cell down to full_depth is a candidate. Below that only the
    // parents_per_level cells with the largest fitting loss are split.
    unsigned full_depth = 4, max_depth = 8;
    std::size_t parents_per_level = 4096;
    // Finest candidate lattice, in cells per domain axis, at the full depths.
    unsigned max_resolution = 64;
    // Break exact ties in size and loss by layout, so that every C++ library
    // writes the same payload. A cell without fitting points then stores a plane.
    // Off by default, which keeps the payloads already published.
    bool ordered_ties = false;
};

struct BrickCandidate {
    unsigned char kind{};
    double loss{};
};

struct BrickNode {
    Box box;
    std::uint32_t first_child{};
    // Undominated leaf layouts in increasing size and decreasing loss.
    std::vector<BrickCandidate> leaves;
};

// Build-time candidates. Each loss is the summed squared error of the decoded
// leaf on the fitting samples routed to its cell.
struct BrickTree {
    Box domain;
    std::vector<BrickNode> nodes;
    std::size_t sample_count{}, oracle_calls{};
    bool ordered_ties{};
    BrickTree(const Distance& oracle, const Samples& fit, BrickOptions options = {}, Box box = {});
};

struct BrickAllocation {
    std::vector<unsigned char> kind;
    double loss{}, lower_bound{};
    std::size_t bytes{}, states{};
};

// Minimum loss over every pruning and every leaf layout in the tree that fits
// the cap. A Lagrangian bound discards states that cannot improve on a known
// feasible solution, then an exact tree knapsack settles the rest.
BrickAllocation brick_allocate(const BrickTree& tree, std::size_t payload_bytes);

// Payload: the root's kind byte, then the root's record. A branch record holds
// eight kind bytes and the four-byte little-endian offset of its first child
// record. The eight child records follow each other in octant order.
class BrickField {
    Box domain_;
    double scale_{};
    std::vector<unsigned char> data_;

    double leaf_value(std::size_t at, unsigned char kind, Vec3 u, double width) const;
    void gather(Vec3 u, double width, std::size_t at, unsigned char kind, double& sum,
                double& total) const;

  public:
    BrickField(const Distance& oracle, const BrickTree& tree, const BrickAllocation& allocation);
    // Rejects anything that is not exactly one well-formed payload.
    explicit BrickField(std::vector<unsigned char> payload, Box domain = {});

    // The value of the one leaf that holds the point. It can jump at leaf faces.
    double query(Vec3 p) const;

    // The same payload read as a continuous function. Each leaf fades from one to
    // zero across its faces, over a quarter of its own cell on either side, and the
    // result is the weighted mean of the leaves in reach. Equal to query() wherever
    // only one leaf is in reach.
    double query_blended(Vec3 p) const;

    std::size_t payload_bytes() const {
        return data_.size();
    }

    const std::vector<unsigned char>& payload() const {
        return data_;
    }

    // Terminal cells with their layouts, in storage order.
    std::vector<std::pair<Box, BrickKind>> leaves() const;
};
} // namespace sdf
