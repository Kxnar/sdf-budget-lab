// Time complete, normal-bearing meshes from the same already indexed payload.
// Each run also checks every lattice point against the unindexed decoder.
#include "live_scene.hpp"
#include "sdf/brick_surface.hpp"
#include <chrono>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <map>

namespace {
using namespace live;
using Clock = std::chrono::steady_clock;

constexpr std::array<const char*, mesh_id> names{"knot", "gear",   "orbits",
                                                 "cube", "spring", "ring"};
// Every method occupies each position twice. Every ordered pair occurs
// twice as immediate neighbours within rounds.
constexpr const char* orders[] = {"01423", "12034", "23140", "34201", "40312",
                                  "32410", "43021", "04132", "10243", "21304"};

Vec3 point(unsigned x, unsigned y, unsigned z, unsigned cells) {
    return Box{}.point({double(x) / cells, double(y) / cells, double(z) / cells});
}

bool same(double a, double b) {
    return std::memcmp(&a, &b, sizeof a) == 0;
}

bool same(Vec3 a, Vec3 b) {
    return same(a.x, b.x) && same(a.y, b.y) && same(a.z, b.z);
}

void compare(const BrickSurface& actual, const BrickSurface& expected) {
    if (actual.mesh.triangles != expected.mesh.triangles ||
        actual.mesh.vertices.size() != expected.mesh.vertices.size() ||
        actual.normals.size() != expected.normals.size()) {
        throw std::runtime_error("Mesh indexing or winding changed");
    }
    for (std::size_t i = 0; i < actual.normals.size(); ++i) {
        if (!same(actual.mesh.vertices[i], expected.mesh.vertices[i]) ||
            !same(actual.normals[i], expected.normals[i])) {
            throw std::runtime_error("Vertex or normal changed");
        }
    }
}

// As in the earlier brick study, group neighbours in blocks of 8^3. Batch
// a whole row of blocks per call so the reader can retain lists between blocks.
Surface tiled(const BrickReader& reader, unsigned cells) {
    constexpr unsigned b = 8;
    const unsigned n = cells + 1;
    std::vector<double> slab(n * n * b), values(n * b * b);
    std::vector<Vec3> points(values.size());
    return extract_surface_slices(
        [&](unsigned z, double* out) {
            if (z % b == 0) {
                for (unsigned y = 0; y < n; y += b) {
                    const auto blocks = [&](auto row) {
                        unsigned at = 0;
                        for (unsigned x = 0; x < n; x += b) {
                            const unsigned width = std::min(b, n - x);
                            for (unsigned k = z; k < std::min(z + b, n); ++k) {
                                for (unsigned j = y; j < std::min(y + b, n); ++j) {
                                    row(at, x, j, k, width);
                                    at += width;
                                }
                            }
                        }
                        return at;
                    };
                    const unsigned count = blocks(
                        [&](unsigned at, unsigned x, unsigned j, unsigned k, unsigned width) {
                            for (unsigned i = 0; i < width; ++i) {
                                points[at + i] = point(x + i, j, k, cells);
                            }
                        });
                    reader.query_blended(points.data(), values.data(), count);
                    blocks([&](unsigned at, unsigned x, unsigned j, unsigned k, unsigned width) {
                        std::copy_n(values.data() + at, width,
                                    slab.data() + ((k - z) * n + j) * n + x);
                    });
                }
            }
            std::copy_n(slab.data() + (z % b) * n * n, n * n, out);
        },
        cells);
}

// Compare with both prior APIs. Give the existing readers the same streaming
// polygonizer, and give the scalar reader the original polygonizer as well.
BrickSurface extract(const BrickReader& reader, unsigned cells, int method) {
    if (method == 4) {
        return extract_brick_surface(reader, cells);
    }
    BrickSurface result;
    const auto single = [&](Vec3 p) { return reader.query_blended(p); };
    if (method == 0) {
        result.mesh = extract_surface(single, cells);
    } else if (method == 3) {
        result.mesh = tiled(reader, cells);
    } else {
        const auto n = cells + 1;
        std::vector<Vec3> points(method == 2 ? n * n : 0);
        result.mesh = extract_surface_slices(
            [&](unsigned z, double* out) {
                for (unsigned y = 0; y < n; ++y) {
                    for (unsigned x = 0; x < n; ++x) {
                        const auto p = point(x, y, z, cells);
                        if (method == 1) {
                            out[y * n + x] = single(p);
                        } else {
                            points[y * n + x] = p;
                        }
                    }
                }
                if (method == 2) {
                    reader.query_blended(points.data(), out, points.size());
                }
            },
            cells);
    }
    result.normals.reserve(result.mesh.vertices.size());
    for (auto p : result.mesh.vertices) {
        const auto gradient = reader.sample_blended(p).gradient;
        const auto length = norm(gradient);
        result.normals.push_back(length ? gradient * (1 / length) : Vec3{});
    }
    return result;
}

std::size_t verify_lattice(const BrickField& field, unsigned cells) {
    BrickLattice lattice(field, cells);
    const auto n = cells + 1;
    std::vector<double> plane(n * n);
    for (unsigned z = 0; z < n; ++z) {
        lattice.sample_slice(z, plane.data());
        for (unsigned y = 0; y < n; ++y) {
            for (unsigned x = 0; x < n; ++x) {
                const auto p = point(x, y, z, cells);
                if (!same(plane[y * n + x], field.query_blended(p))) {
                    throw std::runtime_error("Lattice mismatch at " + std::to_string(x) + "," +
                                             std::to_string(y) + "," + std::to_string(z));
                }
            }
        }
    }
    return lattice.workspace_bytes();
}

struct Accuracy {
    std::vector<double> angles;
    unsigned undefined{};
    double max_distance{};

    Accuracy(const BrickSurface& mesh, const Distance& reference) {
        for (std::size_t i = 0; i < mesh.normals.size(); ++i) {
            const auto p = mesh.mesh.vertices[i];
            const double distance = std::abs(reference(p));
            if (!std::isfinite(distance)) {
                throw std::runtime_error("Non-finite reference value");
            }
            max_distance = std::max(max_distance, distance);
            Vec3 gradient;
            for (int k = 0; k < 3; ++k) {
                Vec3 h;
                h[k] = 0x1p-20;
                gradient[k] = (reference(p + h) - reference(p - h)) * 0x1p19;
            }
            const auto normal = mesh.normals[i];
            if (!std::isfinite(norm(gradient)) || !std::isfinite(norm(normal))) {
                throw std::runtime_error("Non-finite gradient");
            }
            if (norm(gradient) == 0 || norm(normal) == 0) {
                ++undefined;
            } else {
                angles.push_back(std::atan2(norm(cross(gradient, normal)), dot(gradient, normal)) *
                                 180 / std::acos(-1.));
            }
        }
        std::sort(angles.begin(), angles.end());
    }

    double median() const {
        return (angles.at(angles.size() / 2) + angles.at((angles.size() - 1) / 2)) * .5;
    }
};

void run(unsigned id, unsigned kib, unsigned cells, const BrickReader& reader,
         const Distance& reference, const SurfaceTopology& original, unsigned rounds) {
    const auto workspace = verify_lattice(reader.field(), cells);
    const auto expected = extract(reader, cells, 0);
    for (int method = 1; method <= 4; ++method) {
        compare(extract(reader, cells, method), expected);
    }
    const Accuracy accuracy(expected, reference);
    const auto topology = surface_topology(expected.mesh);
    if (accuracy.angles.empty()) {
        throw std::runtime_error("No defined normals in test case");
    }
    for (unsigned round = 0; round < rounds; ++round) {
        const auto order = orders[round];
        std::array<double, 5> ms{};
        for (int i = 0; i < 5; ++i) {
            const int method = order[i] - '0';
            const auto start = Clock::now();
            const auto result = extract(reader, cells, method);
            const auto stop = Clock::now();
            ms[method] = std::chrono::duration<double, std::milli>(stop - start).count();
            compare(result, expected);
        }
        std::cout << names[id] << ',' << kib << ',' << cells << ','
                  << reader.field().payload_bytes() << ',' << reader.index_bytes() << ','
                  << workspace << ',' << expected.mesh.vertices.size() << ','
                  << expected.mesh.triangles.size() << ',' << accuracy.undefined << ','
                  << accuracy.median() << ',' << accuracy.max_distance << ',' << topology.components
                  << ',' << topology.euler << ',' << topology.closed_manifold() << ','
                  << original.components << ',' << original.euler << ','
                  << original.closed_manifold() << ',' << round << ',' << order;
        for (double time : ms) {
            std::cout << ',' << time;
        }
        std::cout << '\n';
    }
    std::cout.flush();
}
} // namespace

int main(int argc, char** argv) {
    try {
        const bool reverse = argc == 2 && std::string(argv[1]) == "--reverse";
        const bool smoke = argc == 2 && std::string(argv[1]) == "--smoke";
        if (argc != 1 && !reverse && !smoke) {
            throw std::invalid_argument("Usage: sdf_brick_meshing [--reverse|--smoke]");
        }
        std::cout << "shape,kib,cells,bytes,index_bytes,plan_bytes,vertices,triangles,undefined,"
                     "median_deg,max_distance,components,euler,closed,ref_components,ref_euler,ref_"
                     "closed,"
                     "round,order,original_ms,scalar_ms,batch_ms,tiled_ms,"
                     "raster_ms\n"
                  << std::setprecision(12);
        std::array<unsigned, mesh_id> ids{0, 1, 2, 3, 4, 5};
        std::array<unsigned, 3> caps{8, 32, 128}, resolutions{16, 63, 128};
        if (reverse) {
            std::reverse(ids.begin(), ids.end());
            std::reverse(caps.begin(), caps.end());
            std::reverse(resolutions.begin(), resolutions.end());
        }
        for (unsigned id : ids) {
            const auto object = live::shape(id);
            live::Codec codec(
                object.distance, live::training_for(object, id), [](double) {},
                live::smallest_budget, live::largest_budget);
            std::map<unsigned, SurfaceTopology> original;
            for (unsigned cells : resolutions) {
                original.emplace(cells, surface_topology(extract_surface(object.distance, cells)));
            }
            for (unsigned kib : caps) {
                const BrickReader reader{BrickField(codec.allocate(kib * 1024).payload())};
                for (unsigned cells : resolutions) {
                    run(id, kib, cells, reader, object.distance, original.at(cells),
                        smoke ? 1 : std::size(orders));
                }
            }
            if (smoke) {
                break;
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
