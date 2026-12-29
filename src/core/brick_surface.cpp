#include "sdf/brick_topology.hpp"

namespace sdf {
namespace {
// Compile the six tetrahedra into the cuts needed for each cube sign mask.
struct Cut {
    std::array<unsigned char, 3> inside{}, outside{};
    unsigned ni{};
};

struct Case {
    std::array<Cut, 6> cuts{};
    unsigned count{};
};

constexpr auto cases() {
    constexpr unsigned tetra[6][4] = {{0, 1, 3, 7}, {0, 3, 2, 7}, {0, 2, 6, 7},
                                      {0, 6, 4, 7}, {0, 4, 5, 7}, {0, 5, 1, 7}};
    std::array<Case, 256> table{};
    for (unsigned mask = 1; mask < 255; ++mask) {
        auto& entry = table[mask];
        for (const auto& tet : tetra) {
            unsigned ni = 0;
            for (unsigned c : tet) {
                ni += mask >> c & 1;
            }
            if (ni && ni < 4) {
                auto& cut = entry.cuts[entry.count++];
                unsigned no = 0;
                for (unsigned c : tet) {
                    if (mask >> c & 1) {
                        cut.inside[cut.ni++] = static_cast<unsigned char>(c);
                    } else {
                        cut.outside[no++] = static_cast<unsigned char>(c);
                    }
                }
            }
        }
    }
    return table;
}

constexpr auto table = cases();

// In this triangulation each edge goes up on a nonempty subset of x, y, z.
// Index it by its lower endpoint and that 3-bit subset. Zero means unseen.
using Edges = std::array<std::uint32_t, 7>;

struct Plane {
    std::vector<double> values;
    std::vector<Edges> edges;

    explicit Plane(unsigned n) : values(n * n), edges(n * n) {}
};

void march(Surface& mesh, const Case& entry, Plane& lower, Plane& upper,
           const std::vector<Vec3>& axis, unsigned x, unsigned y, unsigned z, unsigned n) {
    std::array<Vec3, 8> p;
    std::array<double, 8> d;
    std::array<Edges*, 8> edges;
    for (unsigned c = 0; c < 8; ++c) {
        const unsigned i = x + (c & 1), j = y + (c >> 1 & 1);
        const auto at = j * n + i;
        p[c] = {axis[i].x, axis[j].y, axis[z + (c >> 2)].z};
        d[c] = (c & 4 ? upper : lower).values[at];
        edges[c] = &(c & 4 ? upper : lower).edges[at];
    }
    const auto vertex = [&](unsigned a, unsigned b) {
        auto& id = (*edges[a & b])[(a ^ b) - 1];
        if (id == 0) {
            const double u = d[a] / (d[a] - d[b]);
            mesh.vertices.push_back(p[a] * (1 - u) + p[b] * u);
            id = static_cast<std::uint32_t>(mesh.vertices.size());
        }
        return id - 1;
    };
    for (unsigned i = 0; i < entry.count; ++i) {
        const auto& cut = entry.cuts[i];
        const auto& in = cut.inside;
        const auto& out = cut.outside;
        // Keep extract_surface's winding test even for nearly coincident vertices.
        Vec3 inside{}, outside{};
        for (unsigned j = 0; j < cut.ni; ++j) {
            inside = inside + p[in[j]] * (1. / cut.ni);
        }
        for (unsigned j = 0; j < 4 - cut.ni; ++j) {
            outside = outside + p[out[j]] * (1. / (4 - cut.ni));
        }
        const auto triangle = [&](unsigned a, unsigned b, unsigned c) {
            if (dot(cross(mesh.vertices[b] - mesh.vertices[a], mesh.vertices[c] - mesh.vertices[a]),
                    outside - inside) < 0) {
                std::swap(b, c);
            }
            mesh.triangles.push_back({a, b, c});
        };
        if (cut.ni == 1) {
            triangle(vertex(in[0], out[0]), vertex(in[0], out[1]), vertex(in[0], out[2]));
        } else if (cut.ni == 3) {
            triangle(vertex(out[0], in[0]), vertex(out[0], in[1]), vertex(out[0], in[2]));
        } else {
            const auto a = vertex(in[0], out[0]), b = vertex(in[0], out[1]),
                       c = vertex(in[1], out[0]), d = vertex(in[1], out[1]);
            triangle(a, b, c);
            triangle(b, d, c);
        }
    }
}
} // namespace

Surface extract_surface_slices(const SliceSampler& fill, unsigned cells, Box domain) {
    domain.validate();
    if (cells < 2 || cells > 512) {
        throw std::invalid_argument("Extraction cells must be 2..512");
    }
    const unsigned n = cells + 1;
    std::vector<Vec3> axis(n);
    for (unsigned i = 0; i < n; ++i) {
        const double t = double(i) / cells;
        axis[i] = domain.point({t, t, t});
    }
    Surface mesh;
    Plane lower(n), upper(n);
    for (unsigned z = 0; z < n; ++z) {
        fill(z, upper.values.data());
        for (auto& value : upper.values) {
            if (!std::isfinite(value)) {
                throw std::invalid_argument("Nonfinite extraction value");
            }
            if (value == 0) {
                value = 1e-14 * domain.scale();
            }
        }
        if (z != 0) {
            for (unsigned y = 0; y < cells; ++y) {
                const auto column = [&](unsigned x) {
                    const auto i = y * n + x;
                    return unsigned(lower.values[i] < 0) | unsigned(lower.values[i + n] < 0) << 2 |
                           unsigned(upper.values[i] < 0) << 4 |
                           unsigned(upper.values[i + n] < 0) << 6;
                };
                unsigned left = column(0);
                for (unsigned x = 0; x < cells; ++x) {
                    const auto right = column(x + 1);
                    const auto mask = left | right << 1;
                    if (mask && mask != 255) {
                        march(mesh, table[mask], lower, upper, axis, x, y, z - 1, n);
                    }
                    left = right;
                }
            }
        }
        std::swap(lower, upper);
        std::fill(upper.edges.begin(), upper.edges.end(), Edges{});
    }
    return mesh;
}

namespace {
void add_normals(BrickSurface& result, const BrickReader& reader) {
    const auto& domain = reader.field().domain();
    result.normals.reserve(result.mesh.vertices.size());
    for (auto p : result.mesh.vertices) {
        // Rounding an interpolation on a boundary can take it a ULP outside.
        for (int k = 0; k < 3; ++k) {
            p[k] = std::clamp(p[k], domain.lo[k], domain.hi[k]);
        }
        const auto gradient = reader.sample_blended(p).gradient;
        const double length = norm(gradient);
        result.normals.push_back(length ? gradient * (1 / length) : Vec3{});
    }
}
} // namespace

BrickSurface extract_brick_surface(const BrickReader& reader, unsigned cells) {
    const auto& domain = reader.field().domain();
    BrickLattice lattice(reader.field(), cells);
    BrickSurface result;
    result.mesh = extract_surface_slices(
        [&](unsigned z, double* out) { lattice.sample_slice(z, out); }, cells, domain);
    add_normals(result, reader);
    return result;
}

BrickSurface extract_brick_surface(const BrickReader& reader, const BrickSignPatch& patch) {
    const auto& domain = reader.field().domain();
    const unsigned cells = patch.cells(), n = cells + 1;
    BrickLattice lattice(reader.field(), cells);
    auto it = patch.flips().begin();
    BrickSurface result;
    result.mesh = extract_surface_slices(
        [&](unsigned z, double* out) {
            lattice.sample_slice(z, out);
            while (it != patch.flips().end() && *it < (z + 1) * n * n) {
                auto& value = out[*it++ - z * n * n];
                value = value == 0 ? -1e-14 * domain.scale() : -value;
            }
        },
        cells, domain);
    add_normals(result, reader);
    return result;
}
} // namespace sdf
