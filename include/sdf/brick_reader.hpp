#pragma once
#include "sdf/brick.hpp"

namespace sdf {
// A brick field prepared for many blended queries. It keeps the payload and adds
// an index of the tree: where each child starts, and how far the leaves below it
// reach across the planes between it and its siblings. Values are those of
// BrickField::query_blended, bit for bit.
class BrickReader {
    // One child of a branch. A branch's `at` counts branches, a leaf's `at` counts
    // payload bytes. Reaches are per axis, in units of the child's width / 2^15.
    struct Child {
        std::uint32_t at{};
        std::array<std::uint16_t, 3> reach{};
        unsigned char kind{};
    };

    struct Branch {
        std::array<Child, 8> child;
        // The largest reach of any child on each axis.
        std::array<std::uint16_t, 3> reach{};
    };

    struct Point;
    struct Blend;
    struct GradientBlend;
    struct Leaf;
    struct Surroundings;

    BrickField field_;
    double scale_{};
    std::vector<Branch> branches_;

    Point locate(Vec3 p) const;
    template <class Accumulator>
    void gather(const Point& p, unsigned depth, std::uint32_t at, unsigned char kind,
                Accumulator& blend) const;
    Blend blend(const Point& p) const;
    void list_neighbours(Surroundings& s, std::uint32_t at, Vec3 corner, unsigned char depth) const;
    void surround(Surroundings& s, const Point& p, const Blend& walked) const;
    double query_listed(const Surroundings& s, const Point& p) const;

  public:
    explicit BrickReader(BrickField field);

    double query_blended(Vec3 p) const;

    struct Sample {
        double value;
        Vec3 gradient;
    };

    // Value and world-space gradient in one walk. The gradient is not normalized.
    // At a cell knot use the cell on the upper side (last cell at the outer edge).
    // At the ends of a fade use its flat side. A unique derivative need not exist
    // at these points. An outside point throws, just as for query_blended.
    Sample sample_blended(Vec3 p) const;

    // Many points at once, in any order. Faster when points that follow each other
    // often share a leaf, as on the grid of a mesher.
    void query_blended(const Vec3* points, double* values, std::size_t count) const;

    // Memory of the index, on top of the payload.
    std::size_t index_bytes() const {
        return branches_.size() * sizeof(Branch);
    }

    const BrickField& field() const {
        return field_;
    }
};
} // namespace sdf
