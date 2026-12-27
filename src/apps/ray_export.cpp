#include "benchmark_io.hpp"
#include "fair_probes.hpp"
#include "guarded_shapes.hpp"
#include <iostream>
#include <map>

namespace {
using namespace fair;
using namespace sdf::bench;
namespace fs = std::filesystem;

struct Camera {
    int width, height;
    Vec3 corner, right, down, direction;
};

struct Model {
    std::string name;
    Vec3 centre;
    std::array<Vec3, 3> axes{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    double radius = .55, inner = 0, half = .04;

    void save(const fs::path& dir) const {
        auto out = output(dir / (name + ".json"));
        auto vector = [&](Vec3 v) { out << '[' << v.x << ',' << v.y << ',' << v.z << ']'; };
        out << "{\"radius\":" << radius << ",\"inner\":" << inner << ",\"half\":" << half
            << ",\"centre\":";
        vector(centre);
        out << ",\"axes\":[";
        vector(axes[0]);
        out << ',';
        vector(axes[1]);
        out << ',';
        vector(axes[2]);
        out << "]}\n";
    }
};

// Orthographic rays enter the same [-1,1]^3 domain as the study rays.
double march(const Distance& query, Vec3 origin, Vec3 direction, bool exact) {
    double start = 0, end = 5;
    for (int axis = 0; axis < 3; ++axis) {
        if (direction[axis] == 0) {
            if (std::abs(origin[axis]) > 1) {
                return -1;
            }
            continue;
        }
        const double a = (-1 - origin[axis]) / direction[axis];
        const double b = (1 - origin[axis]) / direction[axis];
        start = std::max(start, std::min(a, b));
        end = std::min(end, std::max(a, b));
    }
    double t = start;
    for (int i = 0; i < (exact ? 32768 : 2048) && t <= end; ++i) {
        auto p = origin + direction * t;
        for (int axis = 0; axis < 3; ++axis) {
            p[axis] = std::clamp(p[axis], -1., 1.);
        }
        const double d = query(p);
        if (d <= (exact ? 1e-10 : 1e-5)) {
            return t;
        }
        t += .8 * d;
    }
    return -1;
}

struct Export {
    fs::path dir;
    std::ofstream manifest;
    std::map<std::string, std::vector<Camera>> checks;

    explicit Export(const fs::path& folder, bool verify) : dir(folder) {
        fs::create_directories(dir);
        if (!verify) {
            manifest = output(dir / "fields.csv");
            manifest << "name,method,kib,bytes,n,components,chi,boundary,nonmanifold\n";
            return;
        }
        std::string key;
        while (std::cin >> key) {
            Camera c{};
            std::cin >> c.width >> c.height;
            for (auto* p : {&c.corner, &c.right, &c.down, &c.direction}) {
                std::cin >> p->x >> p->y >> p->z;
            }
            if (!std::cin || c.width < 1 || c.height < 1 || c.width > 1024 || c.height > 1024) {
                throw std::runtime_error("Invalid verification camera");
            }
            checks[key].push_back(c);
        }
        if (checks.empty()) {
            throw std::runtime_error("Missing verification cameras");
        }
    }

    void field(const std::string& name, const std::string& kind, int cap, const Distance& truth,
               const Distance& sample, const void* data, size_t length, size_t bytes,
               size_t n = 0) {
        const auto key = name + "-" + kind + "-" + std::to_string(cap);
        if (manifest.is_open()) {
            binary(dir / key, static_cast<const unsigned char*>(data), length);
            manifest << name << ',' << kind << ',' << cap << ',' << bytes << ',' << n;
            extract(sample).write(manifest);
            manifest << '\n';
        } else if (auto it = checks.find(key); it != checks.end()) {
            int index = 0;
            for (const auto& c : it->second) {
                std::vector<double> depths;
                for (int y = 0; y < c.height; ++y) {
                    for (int x = 0; x < c.width; ++x) {
                        const auto origin = c.corner + c.right * x + c.down * y;
                        depths.push_back(march(truth, origin, c.direction, true));
                        depths.push_back(march(sample, origin, c.direction, false));
                    }
                }
                binary(dir / (key + "-" + std::to_string(index++)), depths);
            }
            checks.erase(it);
        }
    }

    void run(const Model& model, const Oracle& oracle, unsigned seed,
             const std::vector<int>& caps) {
        if (manifest.is_open()) {
            model.save(dir);
        }
        const Distance truth = [&](Vec3 p) { return oracle.distance(p); };
        const auto fit = sample_queries(oracle, 32768, seed, .5, .02);
        for (auto mode : {LeafFit::gauss, LeafFit::guarded}) {
            const auto tree = PrecisionTree::sparse(truth, fit, 8, 4096, mode);
            const PrecisionDP dp(tree, caps.back() * 1024, Encoding::f32);
            for (auto cap : caps) {
                const PackedField f(tree, dp.allocate(cap * 1024));
                field(
                    model.name, mode == LeafFit::gauss ? "gauss" : "guarded", cap, truth,
                    [&](Vec3 p) { return f.query(p); }, f.data(), f.payload_bytes(), f.bytes());
            }
        }
        if (model.name == "ring") {
            for (auto cap : caps) {
                const UniformGrid f(truth, cap * 1024);
                const auto n = f.resolution();
                field(
                    model.name, "grid", cap, truth, [&](Vec3 p) { return f.query(p); }, f.data(),
                    n * n * n * sizeof(float), f.bytes(), n);
            }
        }
    }
};
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 2 && !(argc == 3 && std::string(argv[2]) == "--verify")) {
            throw std::invalid_argument("Usage: sdf_ray_export DIR [--verify]");
        }
        const uint32_t one = 1;
        if (*reinterpret_cast<const unsigned char*>(&one) != 1) {
            throw std::runtime_error("Requires little endian");
        }
        Export demo(argv[1], argc == 3);
        // Export the frame of draw 5 for the camera and analytic browser reference.
        // The actual field and native reference always use Draw itself.
        Model washer{"washer", {}};
        std::mt19937_64 rng(853127 + 5);
        washer.radius = .44 + .09 * unit(rng);
        washer.half = .044 + .022 * unit(rng);
        washer.inner = .19 + .07 * unit(rng);
        transform(rng, washer.axes, washer.centre);
        demo.run(washer, Draw(5, false), 912711 + 5, {8, 16, 32, 64, 128, 256, 384});
        demo.run(Model{"ring", {}}, *analytic_oracle("torus", .04), 0, {8, 16, 32, 64, 96});
        if (!demo.checks.empty()) {
            throw std::runtime_error("Unknown field");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
