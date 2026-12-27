// Write the fields for scripts/live/look.cjs: bricks, the plain grid, the fitted
// grid and a fine sampling of the source, with the measurements for each.
// Arguments: folder, object number (7 is the ring moved half a grid step), KiB...
#include "live_scene.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

namespace {
using namespace live;
constexpr unsigned moved_ring = 7;
constexpr std::size_t fine_side = 193;

Shape moved_ring_shape(double dz) {
    const std::shared_ptr<Oracle> ring = analytic_oracle("torus", .04);
    const Vec3 shift{0, 0, dz};
    Shape s{[=](Vec3 p) { return ring->distance(p - shift); },
            [=](std::mt19937_64& rng) { return ring->surface(rng) + shift; },
            centre_points(ring_id)};
    for (auto& p : s.centres) {
        p = p + shift;
    }
    return s;
}

// Separate pieces of the surface on a 129 cubed lattice. Hollow bubbles count too.
std::size_t pieces(const Distance& f) {
    return surface_topology(extract_surface(f, 128)).components;
}

// Jumps between the two sides of a cell face, next to the surface.
std::string jumps(const Distance& f, const Samples& near) {
    std::vector<double> found;
    for (const auto& s : near) {
        for (int k = 0; k < 3; ++k) {
            Vec3 a = s.point;
            a[k] = std::round(a[k] * 64) / 64;
            if (std::abs(a[k]) >= 1) {
                continue;
            }
            Vec3 b = a;
            a[k] -= 1e-9;
            b[k] += 1e-9;
            const double jump = std::abs(f(a) - f(b));
            if (jump > 1e-7) {
                found.push_back(jump);
            }
        }
    }
    std::sort(found.begin(), found.end());
    const auto at = [&](double q) {
        return found.empty() ? 0. : found[std::size_t(q * (found.size() - 1))];
    };
    std::ostringstream out;
    out << "[" << found.size() << "," << at(.5) << "," << at(.95) << "," << at(1) << "]";
    return out.str();
}

template <class Field>
void describe(std::ostream& out, const Probes& probes, const char* name, const Field& f) {
    const auto m = probes.measure(f);
    const Distance query = [&](Vec3 p) { return f.query(p); };
    out << ",\"" << name << "\":{\"bytes\":" << f.payload().size() << ",\"kept\":" << m.inside
        << ",\"near\":" << m.near << ",\"volume\":" << m.volume << ",\"pieces\":" << pieces(query)
        << ",\"jumps\":" << jumps(query, probes.near) << "}";
}

void write(const std::string& path, const void* data, std::size_t size) {
    std::ofstream file(path, std::ios::binary);
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file.write(static_cast<const char*>(data), size);
}
} // namespace

int main(int argc, char** argv) {
    const unsigned id = std::stoul(argv[2]);
    const std::string base = std::string(argv[1]) + "/" + argv[2];
    // Half of one step of the 8 KiB grid, which has 20 samples per side.
    const Scene scene(id == moved_ring ? moved_ring_shape(1. / 19) : shape(id),
                      id == moved_ring ? ring_id : id);
    const auto& probes = scene.probes;
    std::ostringstream out;
    out << "{\"id\":" << id << ",\"total\":" << probes.centres.size()
        << ",\"pieces\":" << pieces(probes.reference);
    std::vector<float> fine;
    for (std::size_t i = 0; i < fine_side * fine_side * fine_side; ++i) {
        const auto at = [](std::size_t k) { return 2. * k / (fine_side - 1) - 1; };
        fine.push_back(probes.reference(
            {at(i % fine_side), at(i / fine_side % fine_side), at(i / fine_side / fine_side)}));
    }
    write(base + ".fine", fine.data(), 4 * fine.size());
    for (int i = 3; i < argc; ++i) {
        const auto cap = std::stoul(argv[i]) * 1024;
        const auto key = base + "-" + argv[i];
        const auto solution = scene.solve(cap);
        const auto plain = ByteGrid::plain(probes.reference, cap);
        const auto save = [&](const char* extension, const std::vector<unsigned char>& bytes) {
            write(key + extension, bytes.data(), bytes.size());
        };
        save(".brick", solution.field.payload());
        save(".grid", plain.payload());
        save(".fitted", solution.grid.payload());
        out << ",\"" << argv[i] << "\":{\"side\":" << plain.resolution()
            << ",\"leaves\":" << leaf_count(solution.field);
        describe(out, probes, "brick", solution.field);
        describe(out, probes, "grid", plain);
        describe(out, probes, "fitted", solution.grid);
        out << "}";
    }
    out << "}\n";
    write(base + ".json", out.str().data(), out.str().size());
}
