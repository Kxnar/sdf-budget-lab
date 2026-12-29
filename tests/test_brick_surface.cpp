#include "sdf/brick_surface.hpp"
#include <cstring>
#include <iostream>
#include <limits>
#include <random>

namespace {
using namespace sdf;

void check(bool ok, const char* message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

template <class Exception, class F> void rejects(F f) {
    try {
        f();
    } catch (const Exception&) {
        return;
    }
    throw std::runtime_error("Expected rejection");
}

bool same(Vec3 a, Vec3 b) {
    for (int k = 0; k < 3; ++k) {
        if (std::memcmp(&a[k], &b[k], sizeof(double))) {
            return false;
        }
    }
    return true;
}

void compare(const Surface& actual, const Surface& expected) {
    check(actual.triangles == expected.triangles, "Different indexing or winding");
    check(actual.vertices.size() == expected.vertices.size(), "Different vertex count");
    for (std::size_t i = 0; i < actual.vertices.size(); ++i) {
        check(same(actual.vertices[i], expected.vertices[i]), "Different crossing");
    }
}

void masks() {
    // All cases in the first cube, with seven adjacent cubes exercising the
    // shared edges. Include exact zeros and nearly coincident crossings.
    for (unsigned mask = 0; mask < 256; ++mask) {
        const auto value = [&](unsigned x, unsigned y, unsigned z) {
            const unsigned c = x + y * 2 + z * 4;
            if (x == 2 || y == 2 || z == 2) {
                return c % 2 ? 0. : -1e-19;
            }
            return (mask >> c & 1) ? -1. / (c + 1) : .125 * (c + 1);
        };
        const auto expected = extract_surface(
            [&](Vec3 p) { return value(unsigned(p.x + 1), unsigned(p.y + 1), unsigned(p.z + 1)); },
            2);
        unsigned next = 0;
        const auto actual = extract_surface_slices(
            [&](unsigned z, double* out) {
                check(z == next++, "Wrong plane order");
                for (unsigned i = 0; i < 9; ++i) {
                    out[i] = value(i % 3, i / 3, z);
                }
            },
            2);
        check(next == 3, "Missing plane");
        compare(actual, expected);
    }
}

void adaptive() {
    const Box box{{-2., -1., -.75}, {1., 2., .75}};
    const auto sphere = [](Vec3 p) { return norm(p) - .54; };
    Samples fit;
    std::mt19937_64 rng(248);
    for (unsigned i = 0; i < 3000; ++i) {
        const auto p = box.point({unit(rng), unit(rng), unit(rng)});
        fit.push_back({p, sphere(p)});
    }
    BrickOptions options;
    options.max_resolution = 16;
    options.full_depth = 2;
    options.max_depth = 3;
    const BrickTree tree(sphere, fit, options, box);
    const BrickReader reader(BrickField(sphere, tree, brick_allocate(tree, 2300)));
    check(reader.index_bytes() != 0, "Fixture needs branches");
    for (unsigned cells : {21u, 32u}) {
        const auto expected =
            extract_surface([&](Vec3 p) { return reader.field().query_blended(p); }, cells, box);
        const auto result = extract_brick_surface(reader, cells);
        compare(result.mesh, expected);
        const auto topology = surface_topology(result.mesh);
        check(topology.closed_manifold() && topology.components == 1 && topology.euler == 2,
              "Expected one closed sphere");
        check(result.normals.size() == expected.vertices.size(), "Missing normals");
        for (std::size_t i = 0; i < result.normals.size(); ++i) {
            const auto gradient = reader.sample_blended(expected.vertices[i]).gradient;
            check(same(result.normals[i], gradient * (1 / norm(gradient))), "Normal mismatch");
        }
    }
}

void planes() {
    // x=0 goes through a complete plane of lattice nodes. Perturb it as in
    // extract_surface. The surface is open where it reaches the box boundary.
    const BrickReader reader(BrickField({1, 0, 0, 64, 0, 0}));
    const auto result = extract_brick_surface(reader, 8);
    compare(result.mesh, extract_surface([](Vec3 p) { return p.x; }, 8));
    for (const auto& normal : result.normals) {
        check(norm(normal - Vec3{1, 0, 0}) < 1e-12, "Plane normal");
    }
    const BrickReader zero(BrickField({1, 0, 0, 0, 0, 0}));
    const auto empty = extract_brick_surface(zero, 8);
    check(empty.mesh.vertices.empty() && empty.mesh.triangles.empty() && empty.normals.empty(),
          "Zero field must be empty");
    // A three-cell grid can interpolate a crossing outside the transition
    // band of these two constant half-boxes. There the gradient vanishes.
    std::vector<unsigned char> payload{0, 1, 1, 1, 1, 1, 1, 1, 1, 13, 0, 0, 0};
    for (int i = 0; i < 4; ++i) {
        payload.insert(payload.end(), {255, 255, 0, 0, 0, 0, 2, 0, 0, 0});
    }
    const auto flat = extract_brick_surface(BrickReader{BrickField(payload)}, 3);
    check(!flat.normals.empty(), "Expected a coarse crossing");
    for (auto normal : flat.normals) {
        check(norm(normal) == 0, "Undefined normal must be zero");
    }

    BrickLattice lattice(BrickField({1, 0, 0, 64, 0, 0}), 512);
    std::vector<double> out(513 * 513);
    lattice.sample_slice(512, out.data());
    check(out.front() == -1 && out.back() == 1, "Last slice");
    check(lattice.workspace_bytes() >= out.size() * sizeof(double), "Missing scratch storage");
    rejects<std::out_of_range>([&] { lattice.sample_slice(513, out.data()); });
    for (unsigned cells : {0u, 1u, 513u}) {
        rejects<std::invalid_argument>([&] { extract_brick_surface(reader, cells); });
        rejects<std::invalid_argument>([&] { extract_surface_slices({}, cells); });
    }
    rejects<std::invalid_argument>([] {
        extract_surface_slices(
            [](unsigned, double* out) {
                std::fill_n(out, 9, std::numeric_limits<double>::quiet_NaN());
            },
            2);
    });
}
} // namespace

int main() {
    try {
        masks();
        adaptive();
        planes();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
