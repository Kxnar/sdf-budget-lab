#pragma once
#include "sdf/brick_reader.hpp"
#include "sdf/surface.hpp"

namespace sdf {
// A plan for sampling a blended field on a regular lattice. Owns its decoded
// data and one scratch plane. Build once, then read slices in any order.
class BrickLattice {
    struct Plan;
    std::unique_ptr<Plan> plan_;

  public:
    // As for extract_surface, cells is in [2, 512]. The lattice covers field.domain().
    BrickLattice(const BrickField& field, unsigned cells);
    ~BrickLattice();

    // Write (cells+1)^2 values, x fastest. z is in [0, cells].
    void sample_slice(unsigned z, double* values);

    // Retained plan and scratch storage, including vector capacity, excluding allocator overhead.
    std::size_t workspace_bytes() const;
};

struct BrickSurface {
    Surface mesh;
    // One unit vector per vertex, or zero where the blended gradient vanishes.
    std::vector<Vec3> normals;
};

// March the blended lattice and evaluate the field's gradient at each crossing.
BrickSurface extract_brick_surface(const BrickReader& reader, unsigned cells);
} // namespace sdf
