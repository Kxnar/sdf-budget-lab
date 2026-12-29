// Change the tetrahedral split without changing any sampled signs.
#include "live_scene.hpp"
#include "sdf/brick_surface.hpp"
#include <iostream>

namespace {
using namespace live;
constexpr unsigned cells = 128, n = cells + 1;
constexpr std::array<const char*, mesh_id> names{"knot", "gear",   "orbits",
                                                 "cube", "spring", "ring"};

void compare(unsigned id, unsigned kib, const SliceSampler& sample) {
    std::vector<double> plane(n * n);
    std::vector<signed char> signs(n * n * n);
    for (unsigned z = 0; z < n; ++z) {
        sample(z, plane.data());
        for (unsigned i = 0; i < n * n; ++i) {
            signs[z * n * n + i] = plane[i] < 0 ? -1 : 1;
        }
    }
    // Reflect the entire grid in zero or one axis. In original coordinates
    // this selects each of the four body diagonals with conforming faces.
    for (char axis : std::string("0xyz")) {
        const auto mesh = extract_surface_slices(
            [&](unsigned z, double* out) {
                const auto k = axis == 'z' ? cells - z : z;
                for (unsigned y = 0; y < n; ++y) {
                    const auto j = axis == 'y' ? cells - y : y;
                    for (unsigned x = 0; x < n; ++x) {
                        const auto i = axis == 'x' ? cells - x : x;
                        *out++ = signs[(k * n + j) * n + i];
                    }
                }
            },
            cells);
        const auto t = surface_topology(mesh);
        std::cout << names[id] << ',' << kib << ',' << axis << ',' << t.closed_manifold() << ',';
        for (std::size_t i = 0; i < t.component_euler.size(); ++i) {
            std::cout << (i ? "|" : "") << t.component_euler[i];
        }
        std::cout << '\n';
    }
    std::cout.flush();
}
} // namespace

int main() {
    try {
        std::cout << "shape,kib,axis,closed,chi\n";
        for (unsigned id = 0; id < mesh_id; ++id) {
            const auto object = shape(id);
            compare(id, 0, [&](unsigned z, double* out) {
                for (unsigned y = 0; y < n; ++y) {
                    for (unsigned x = 0; x < n; ++x) {
                        *out++ = object.distance(
                            Box{}.point({double(x) / cells, double(y) / cells, double(z) / cells}));
                    }
                }
            });
            Codec codec(
                object.distance, training_for(object, id), [](double) {}, smallest_budget,
                largest_budget);
            for (unsigned kib : {8, 32, 128}) {
                BrickLattice grid(BrickField(codec.allocate(kib * 1024).payload()), cells);
                compare(id, kib, [&](unsigned z, double* out) { grid.sample_slice(z, out); });
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
