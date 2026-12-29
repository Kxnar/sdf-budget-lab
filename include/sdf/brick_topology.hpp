#pragma once
#include "sdf/brick_surface.hpp"

namespace sdf {
// Companion to one particular BrickField, domain and lattice. Each index
// toggles the sign of one blended sample. No source needed at extraction.
class BrickSignPatch {
    unsigned cells_;
    std::vector<std::uint32_t> flips_;

  public:
    explicit BrickSignPatch(const std::vector<unsigned char>& payload);

    unsigned cells() const {
        return cells_;
    }

    const std::vector<std::uint32_t>& flips() const {
        return flips_;
    }
};

enum class SignPolicy { Topology, All };

// Encoder only. Sample the source once, then reuse its signs at several byte caps.
class BrickSignTarget {
    Box domain_;
    unsigned cells_;
    std::vector<unsigned char> inside_;

  public:
    BrickSignTarget(const Distance& source, unsigned cells, Box domain = {});

    // Topology retains differences that could not be removed by local disk
    // replacements. All reproduces every source sign. Both include the header.
    std::vector<unsigned char> encode(const BrickField& field,
                                      SignPolicy policy = SignPolicy::Topology) const;
};

// Use only with the same field and floating-point decoding used at encoding.
// The patch changes the mesh, not point queries or the underlying shading gradients.
BrickSurface extract_brick_surface(const BrickReader& reader, const BrickSignPatch& patch);
} // namespace sdf
