// Decode stored payloads natively at every measurement point, for tests/live.cjs.
// Arguments: directory, object number, budgets. For each budget it reads
// <number>-<budget>.field and .grid from the directory and writes .points there.
// Object 6 is a mesh, read from mesh.f64 as nine coordinates per triangle. It is fitted
// again here, and the payloads must be the same bytes.
#include "../src/apps/live_scene.hpp"
#include <fstream>
#include <iostream>
#include <optional>

namespace {
using namespace live;

class LibraryOracle final : public Oracle {
    const Shape& shape;

  public:
    explicit LibraryOracle(const Shape& s) : shape(s) {}

    std::string name() const override {
        return "live";
    }

    double distance(Vec3 p) const override {
        return shape.distance(p);
    }

    Vec3 surface(std::mt19937_64& rng) const override {
        return shape.surface(rng);
    }
};

// Our written-out sampler must equal the one in src/core/oracle.cpp.
void check_training(const Shape& shape, unsigned id) {
#ifdef __GLIBCXX__
    const auto expected = sample_queries(LibraryOracle(shape), 32768, 912711 + id, .5, .02);
    const auto actual = training_points(shape.distance, shape.surface, 32768, 912711 + id, .02);
    for (std::size_t i = 0; i < expected.size(); ++i) {
        if (squared(expected[i].point - actual[i].point) != 0 ||
            expected[i].distance != actual[i].distance) {
            throw std::logic_error("Training points differ from sample_queries");
        }
    }
#else
#error "Build this check with libstdc++. It compares against that library's distributions."
#endif
}

Shape read_mesh(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    std::vector<double> coords(1 << 20);
    in.read(reinterpret_cast<char*>(coords.data()), coords.size() * sizeof(double));
    return mesh(coords.data(), in.gcount() / (9 * sizeof(double)));
}

std::vector<unsigned char> read(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw std::runtime_error("Cannot read " + path);
    }
    return {std::istreambuf_iterator<char>(in), {}};
}
} // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        return 1;
    }
    try {
        const std::string out = std::string(argv[1]) + "/";
        const unsigned id = std::stoul(argv[2]);
        const Shape source = id == mesh_id ? read_mesh(out + "mesh.f64") : shape(id);
        check_training(source, id);
        const Probes probes(source);
        // The field files come from a native fit already. Repeat the browser's fit of the
        // mesh, which must give the same bytes.
        std::optional<Scene> native;
        if (id == mesh_id) {
            native.emplace(source, id);
        }
        for (int i = 3; i < argc; ++i) {
            const std::string base = out + argv[2] + "-" + argv[i];
            const StoredField field(read(base + ".field"));
            const ByteGrid grid(read(base + ".grid"));
            if (native) {
                const auto expected = native->solve(std::stoul(argv[i]));
                if (expected.field.payload() != field.payload() ||
                    expected.grid.payload() != grid.payload()) {
                    throw std::logic_error(base + " differs from a native fit");
                }
            }
            const auto plain = ByteGrid::plain(probes.reference, std::stoul(argv[i]));
            // One row per point: whole volume, then near the surface, then centres.
            // The last two values are at the float32 position that a GPU can be given.
            // It differs only for centre points, which can lie on a cell face.
            std::vector<std::array<double, 9>> rows;
            const auto add = [&](Vec3 p, double distance) {
                const Vec3 q{float(p.x), float(p.y), float(p.z)};
                rows.push_back({p.x, p.y, p.z, distance, field.query(p), grid.query(p),
                                plain.query(p), field.query(q), grid.query(q)});
            };
            for (const auto& s : probes.volume) {
                add(s.point, s.distance);
            }
            for (const auto& s : probes.near) {
                add(s.point, s.distance);
            }
            for (const auto& p : probes.centres) {
                add(p, probes.reference(p));
            }
            std::ofstream file(base + ".points", std::ios::binary);
            file.exceptions(std::ios::badbit | std::ios::failbit);
            file.write(reinterpret_cast<const char*>(rows.data()), rows.size() * sizeof(rows[0]));
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
