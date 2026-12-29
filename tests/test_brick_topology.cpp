#include "sdf/brick_topology.hpp"
#include <iostream>
#include <limits>
#include <random>

namespace {
using namespace sdf;
using Bytes = std::vector<unsigned char>;

void check(bool ok, const char* message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

template <class F> void rejects(F f) {
    try {
        f();
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("Expected rejection");
}

// Independently enumerate the 24 triangles opposite the middle node in
// incident tetrahedra of a 2x2x2 grid. No use of the encoder's graph.
using Face = std::array<unsigned, 3>;

std::vector<Face> link() {
    constexpr unsigned tets[][4] = {{0, 1, 3, 7}, {0, 3, 2, 7}, {0, 2, 6, 7},
                                    {0, 6, 4, 7}, {0, 4, 5, 7}, {0, 5, 1, 7}};
    const auto offset = [](unsigned i) { return (i & 1) + 3 * ((i >> 1) & 1) + 9 * (i >> 2); };
    std::vector<Face> faces;
    for (unsigned cube = 0; cube < 8; ++cube) {
        for (const auto& tet : tets) {
            if (std::find(std::begin(tet), std::end(tet), 7 - cube) == std::end(tet)) {
                continue;
            }
            Face face;
            unsigned at = 0;
            for (auto v : tet) {
                if (v != 7 - cube) {
                    face[at++] = offset(cube) + offset(v);
                }
            }
            faces.push_back(face);
        }
    }
    return faces;
}

// The zero contour joins the two crossed edges of each cut triangle.
// Count its loops by merging segments that meet across an edge.
unsigned loops(const std::vector<Face>& faces, const std::array<bool, 27>& in) {
    std::array<int, 27 * 27> parent{};
    const auto root = [&](int i) {
        while (parent[i]) {
            i = parent[i];
        }
        return i;
    };
    unsigned cycles = 0;
    for (auto f : faces) {
        int first = 0;
        for (unsigned j = 0; j < 3; ++j) {
            auto a = f[j], b = f[(j + 1) % 3];
            if (in[a] != in[b]) {
                const int edge = root(27 * std::min(a, b) + std::max(a, b));
                if (!first) {
                    first = edge;
                } else if (edge == first) {
                    ++cycles;
                } else {
                    parent[edge] = first;
                }
            }
        }
    }
    return cycles;
}

void exhaustive() {
    const auto faces = link();
    std::vector<unsigned> neighbours;
    for (auto f : faces) {
        neighbours.insert(neighbours.end(), f.begin(), f.end());
    }
    std::sort(neighbours.begin(), neighbours.end());
    neighbours.erase(std::unique(neighbours.begin(), neighbours.end()), neighbours.end());
    check(faces.size() == 24 && neighbours.size() == 14, "Bad link fixture");
    const BrickField outside({1, 0, 0, 0, 0, 0});
    for (unsigned mask = 0; mask < (1u << 14); ++mask) {
        std::array<bool, 27> in{};
        in[13] = true;
        for (unsigned j = 0; j < 14; ++j) {
            in[neighbours[j]] = mask >> j & 1;
        }
        const BrickSignTarget target(
            [&](Vec3 p) {
                const unsigned i =
                    unsigned(p.x + 1) + 3 * unsigned(p.y + 1) + 9 * unsigned(p.z + 1);
                return in[i] ? -1. : 0.;
            },
            2);
        const BrickSignPatch patch(target.encode(outside));
        const auto& edits = patch.flips();
        const bool single = loops(faces, in) == 1;
        for (unsigned i = 0; i < 27; ++i) {
            check(std::binary_search(edits.begin(), edits.end(), i) ==
                      (in[i] && !(i == 13 && single)),
                  "Wrong disk or boundary decision");
        }
    }
}

void random_stars() {
    // Interacting edits, isolated components, handles and exact zeros. The
    // plane also requires changes in both directions and on the boundary.
    std::mt19937 rng(713);
    const BrickReader zero{BrickField({1, 0, 0, 0, 0, 0})};
    const BrickReader plane{BrickField({1, 0, 0, 64, 0, 0})};
    for (unsigned trial = 0; trial < 80; ++trial) {
        std::array<int, 7 * 7 * 7> values{};
        for (unsigned z = 1; z < 6; ++z) {
            for (unsigned y = 1; y < 6; ++y) {
                for (unsigned x = 1; x < 6; ++x) {
                    values[(z * 7 + y) * 7 + x] = rng() % 100 < 15 + trial ? -1 : 0;
                }
            }
        }
        const auto source = [&](Vec3 p) {
            const auto axis = [](double x) { return unsigned(std::round((x + 1) * 3)); };
            return double(values[(axis(p.z) * 7 + axis(p.y)) * 7 + axis(p.x)]);
        };
        const auto original = extract_surface(source, 6);
        const auto topology = surface_topology(original);
        const BrickSignTarget target(source, 6);
        for (auto reader : {&zero, &plane}) {
            for (auto policy : {SignPolicy::All, SignPolicy::Topology}) {
                const BrickSignPatch patch(target.encode(reader->field(), policy));
                const auto result = extract_brick_surface(*reader, patch);
                const auto actual = surface_topology(result.mesh);
                check(actual.closed_manifold() &&
                          actual.component_euler == topology.component_euler,
                      "Topology changed after interacting edits");
                if (policy == SignPolicy::All) {
                    check(result.mesh.triangles == original.triangles, "Changed full sign pattern");
                }
                check(result.normals.size() == result.mesh.vertices.size(), "Missing normals");
            }
        }
    }
}

void coding() {
    const Box domain{{-1, -2, -3}, {2, 3, 4}};
    const BrickField plane({1, 0, 0, 64, 0, 0}, domain);
    unsigned calls = 0;
    const BrickSignTarget target(
        [&](Vec3 p) {
            ++calls;
            return -plane.query_blended(p);
        },
        7, domain);
    check(calls == 512, "Expected one source query per site");
    const BrickSignPatch all(target.encode(plane, SignPolicy::All));
    check(all.flips().size() == 512 && all.flips().front() == 0 && all.flips().back() == 511,
          "Consecutive edits");
    const BrickSignPatch patch(target.encode(plane));
    check(calls == 512 && patch.cells() == 7, "Source resampled");
    const BrickReader reader(plane);
    const auto mesh = extract_brick_surface(reader, all);
    check(mesh.mesh.triangles ==
              extract_surface([&](Vec3 p) { return -plane.query_blended(p); }, 7, domain).triangles,
          "Sign reversal on non-cubic domain");
    const BrickSignPatch last({0, 2, 1, 0, 0, 0, 128, 140, 176, 64});
    check(last.flips().at(0) == 513u * 513 * 513 - 1, "Last index on maximum lattice");
    rejects([&] { target.encode(BrickField({1, 0, 0, 0, 0, 0})); });
    rejects(
        [] { BrickSignTarget([](Vec3) { return std::numeric_limits<double>::infinity(); }, 2); });
    for (Bytes bad : std::vector<Bytes>{{},
                                        {1, 0, 0, 0, 0, 0},
                                        {1, 2, 0, 0, 0, 0},
                                        {2, 0, 1, 0, 0, 0},
                                        {2, 0, 1, 0, 0, 0, 27},
                                        {2, 0, 2, 0, 0, 0, 26, 0},
                                        {2, 0, 0, 0, 0, 0, 0},
                                        {2, 0, 1, 0, 0, 0, 128},
                                        {2, 0, 1, 0, 0, 0, 128, 0},
                                        {2, 0, 1, 0, 0, 0, 128, 128, 128, 128, 1}}) {
        rejects([&] { BrickSignPatch invalid(bad); });
    }
}
} // namespace

int main() {
    try {
        exhaustive();
        random_stars();
        coding();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
