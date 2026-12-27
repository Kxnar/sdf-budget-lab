// Write the fields for scripts/live/look.cjs: bricks, the plain grid, the fitted
// grid and a fine sampling of the source, with the measurements for each.
// Arguments: folder, object number (7 is the ring moved half a grid step), KiB...
#include "live_scene.hpp"
#include <chrono>
#include <fstream>
#include <iostream>
#include <sstream>

namespace {
using namespace live;
constexpr unsigned moved_ring = 7;
constexpr std::size_t fine_side = 193;

Shape moved(double dz) {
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

double seconds() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch())
        .count();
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
void describe(std::ostream& out, const Scene& scene, const Field& f, std::size_t bytes) {
    const auto m = scene.measure(f);
    const Distance query = [&](Vec3 p) { return f.query(p); };
    out << "{\"bytes\":" << bytes << ",\"kept\":" << m.inside << ",\"near\":" << m.near
        << ",\"volume\":" << m.volume << ",\"pieces\":" << pieces(query)
        << ",\"jumps\":" << jumps(query, scene.near) << "}";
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
    Shape source = id == moved_ring ? moved(1. / 19) : shape(id);
    double start = seconds();
    Scene scene(source, id == moved_ring ? ring_id : id);
    std::ostringstream out;
    out << "{\"id\":" << id << ",\"total\":" << scene.centres.size()
        << ",\"pieces\":" << pieces(scene.reference) << ",\"fit\":" << seconds() - start;
    std::vector<float> fine;
    for (std::size_t i = 0; i < fine_side * fine_side * fine_side; ++i) {
        const auto at = [](std::size_t k) { return 2. * k / (fine_side - 1) - 1; };
        fine.push_back(scene.reference(
            {at(i % fine_side), at(i / fine_side % fine_side), at(i / fine_side / fine_side)}));
    }
    write(base + ".fine", fine.data(), 4 * fine.size());
    for (int i = 3; i < argc; ++i) {
        const auto cap = std::stoul(argv[i]) * 1024;
        const auto key = base + "-" + argv[i];
        start = seconds();
        scene.field->allocate(cap);
        const double solve = seconds() - start;
        scene.uniform(cap);
        const auto side = scene.grid->resolution();
        const ByteGrid fitted(fit_brick_samples(scene.reference, {}, side - 1), side);
        write(key + ".brick", scene.field->data(), scene.field->size());
        write(key + ".grid", scene.grid->data().data(), scene.grid->data().size());
        write(key + ".fitted", fitted.data().data(), fitted.data().size());
        std::vector<double> rows;
        for (const auto* set : {&scene.volume, &scene.near}) {
            for (const auto& s : *set) {
                rows.insert(rows.end(), {s.point.x, s.point.y, s.point.z,
                                         scene.field->query(s.point), fitted.query(s.point)});
            }
        }
        write(key + ".points", rows.data(), 8 * rows.size());
        out << ",\"" << argv[i] << "\":{\"side\":" << side << ",\"solve\":" << solve
            << ",\"leaves\":" << scene.field->cells() << ",\"brick\":";
        describe(out, scene, *scene.field, scene.field->size());
        out << ",\"grid\":";
        describe(out, scene, *scene.grid, scene.grid->data().size());
        out << ",\"fitted\":";
        describe(out, scene, fitted, fitted.data().size());
        out << "}";
    }
    out << "}\n";
    write(base + ".json", out.str().data(), out.str().size());
}
