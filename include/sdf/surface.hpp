#pragma once
#include "sdf/field.hpp"
#include <string>

namespace sdf {
struct Surface {
    std::vector<Vec3> vertices;
    std::vector<std::array<std::uint32_t, 3>> triangles;
    void write_obj(const std::string& path) const;
};

struct SurfaceTopology {
    std::size_t components{}, boundary_edges{}, nonmanifold_edges{}, nonmanifold_vertices{};
    long long euler{};
    std::vector<long long> component_euler;

    bool closed_manifold() const {
        return components && !boundary_edges && !nonmanifold_edges && !nonmanifold_vertices;
    }
};

// Six conforming tetrahedra per cube. Shared lattice-edge vertices are indexed.
Surface extract_surface(const Distance& field, unsigned cells, Box domain = {});
// Same tetrahedra, streaming two planes. fill(z, out) must write (cells+1)^2
// distances in row-major order, x fastest. Called once per z in increasing order.
using SliceSampler = std::function<void(unsigned z, double* out)>;
Surface extract_surface_slices(const SliceSampler& fill, unsigned cells, Box domain = {});
SurfaceTopology surface_topology(const Surface& surface);
} // namespace sdf
