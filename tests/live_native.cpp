// Rebuild one object natively and write out everything the browser check compares.
// Arguments: output directory, object number, budgets. Object 6 is a mesh, read
// from <directory>/mesh.f64 as nine coordinates per triangle.
#include "../src/apps/live_scene.hpp"
#include <fstream>
#include <iostream>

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
        Scene scene(source, id);
        for (int i = 3; i < argc; ++i) {
            const unsigned cap = std::stoul(argv[i]);
            scene.field->allocate(cap);
            scene.uniform(cap);
            const auto write = [&](const char* extension, const void* data, std::size_t size) {
                std::ofstream file(out + argv[2] + "-" + argv[i] + extension, std::ios::binary);
                file.exceptions(std::ios::badbit | std::ios::failbit);
                file.write(static_cast<const char*>(data), size);
            };
            write(".field", scene.field->data(), scene.field->size());
            write(".grid", scene.grid->data().data(), scene.grid->data().size());
            // One row per point: whole volume, then near the surface, then centres.
            // The last two values are at the float32 position that a GPU can be given.
            // It differs only for centre points, which can lie on a cell face.
            std::vector<std::array<double, 8>> rows;
            const auto add = [&](Vec3 p, double distance) {
                const Vec3 q{float(p.x), float(p.y), float(p.z)};
                rows.push_back({p.x, p.y, p.z, distance, scene.field->query(p),
                                scene.grid->query(p), scene.field->query(q), scene.grid->query(q)});
            };
            for (const auto& s : scene.volume) {
                add(s.point, s.distance);
            }
            for (const auto& s : scene.near) {
                add(s.point, s.distance);
            }
            for (const auto& p : scene.centres) {
                add(p, scene.reference(p));
            }
            write(".points", rows.data(), rows.size() * sizeof(rows[0]));
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
