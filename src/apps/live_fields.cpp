// Fit the built-in objects and write the field files that the live page loads.
//   live_fields OUTPUT_FOLDER OBJECT...
//   live_fields positions orbits|cube INDEX...
// The second form fits the upright orbital rings at 8 KiB, or the cube at 32 KiB, in moved
// and tilted positions and prints one CSV row for each. It measures how much the result
// depends on where the object happens to lie.
//
// A file is a four-byte little-endian header length, a JSON header and then, for
// each budget, the solver's payload and the grid's payload.
#include "grid_refit.hpp"
#include "live_scene.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

namespace {
using namespace live;
// By shape number, as in live_geometry.hpp.
const std::vector<std::string> names{"knot", "gear", "orbits", "cube", "spring", "ring"};
// The slider's stops, as in docs/live/objects.js.
constexpr std::array<unsigned, 11> budgets{4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128};

// Separate solid pieces, from the signs on a lattice of 129 points per side. Two inside
// points are joined if they are next to each other along an edge or diagonal of the six
// tetrahedra that extract_surface splits each cube into. Hollows do not count.
std::size_t pieces(const Distance& field) {
    constexpr int cells = 128, n = cells + 1;
    std::vector<int> parent(n * n * n, -1);
    const auto root = [&](int i) {
        while (parent[i] != i) {
            i = parent[i] = parent[parent[i]];
        }
        return i;
    };
    std::size_t count = 0;
    for (int i = 0; i < n * n * n; ++i) {
        const int x = i % n, y = i / n % n, z = i / n / n;
        if (field(Box{}.point({double(x) / cells, double(y) / cells, double(z) / cells})) >= 0) {
            continue;
        }
        parent[i] = i;
        ++count;
        for (int step = 1; step < 8; ++step) {
            const int dx = step & 1, dy = step >> 1 & 1, dz = step >> 2;
            const int other = i - (dx + n * (dy + n * dz));
            if (x < dx || y < dy || z < dz || parent[other] < 0) {
                continue;
            }
            const int a = root(i), b = root(other);
            count -= a != b;
            parent[a] = b;
        }
    }
    return count;
}

template <class Field> std::size_t pieces_of(const Field& f) {
    return pieces([&](Vec3 p) { return f.query(p); });
}

// The 8-bit grid with the lowest error near the surface in docs/brick-continuous.md. It is
// read with Catmull-Rom interpolation, and its samples are fitted for that to the points
// that the solver uses. Only measured, not drawn.
class SmoothGrid {
    brick::PackedGrid grid;

    static brick::PackedGrid fit(const Distance& source, const Samples& training, std::size_t cap) {
        const auto side = brick::PackedGrid::largest(cap, 8);
        const auto start = decoded_samples(brick::plain_grid(source, side));
        return {brick::refit_grid(training, start, side, brick::cubic_weights), side, 8};
    }

  public:
    SmoothGrid(const Distance& source, const Samples& training, std::size_t cap)
        : grid(fit(source, training, cap)) {}

    double query(Vec3 p) const {
        return grid.query_cubic(p);
    }

    std::string describe(const Probes& probes) const {
        const auto m = probes.measure(*this);
        char text[200];
        std::snprintf(text, sizeof text,
                      "{\"bytes\":%zu,\"side\":%u,\"kept\":%u,\"near\":%.17g,\"volume\":%.17g}",
                      grid.bytes(), grid.side(), m.inside, m.near, m.volume);
        return text;
    }
};

void write(const std::string& folder, const std::string& name) {
    const auto found = std::find(names.begin(), names.end(), name);
    if (found == names.end()) {
        throw std::invalid_argument("Unknown object " + name);
    }
    const unsigned id = found - names.begin();
    const Shape source = shape(id);
    Scene scene(source, id);
    const auto training = training_for(source, id);
    const auto original = pieces(scene.probes.reference);
    std::string header, payloads;
    for (const auto kib : budgets) {
        const auto solution = scene.solve(kib * 1024);
        auto record = solution.record;
        record.back() = ','; // Was the closing brace.
        const SmoothGrid smooth(source.distance, training, kib * 1024);
        record += "\"smooth\":" + smooth.describe(scene.probes) + ",";
        record += "\"pieces\":{\"original\":" + std::to_string(original) +
                  ",\"adaptive\":" + std::to_string(pieces_of(solution.field)) +
                  ",\"grid\":" + std::to_string(pieces_of(solution.grid)) +
                  ",\"smooth\":" + std::to_string(pieces_of(smooth)) + "}}";
        header += (header.empty() ? "[" : ",\n") + record;
        for (const auto* bytes : {&solution.field.payload(), &solution.grid.payload()}) {
            payloads.append(bytes->begin(), bytes->end());
        }
    }
    header += "]\n";
    std::ofstream file(folder + "/" + name + ".bin", std::ios::binary);
    file.exceptions(std::ios::badbit | std::ios::failbit);
    for (int k = 0; k < 4; ++k) {
        file.put(static_cast<char>(header.size() >> (8 * k)));
    }
    file << header << payloads;
}

struct Position {
    Vec3 turn, shift; // Degrees about x, then y, then z. Then a move in grid steps.
};

// Below one grid step, so that the objects stay in the domain.
const std::vector<Position> positions{
    {{0, 0, 0}, {0, 0, 0}},    {{0, 0, 0}, {.5, 0, 0}},      {{0, 0, 0}, {0, .5, 0}},
    {{0, 0, 0}, {0, 0, .5}},   {{0, 0, 0}, {.5, .5, .5}},    {{0, 0, 0}, {.25, .25, .25}},
    {{15, 0, 0}, {0, 0, 0}},   {{0, 30, 0}, {0, 0, 0}},      {{0, 0, 45}, {0, 0, 0}},
    {{20, 35, 50}, {0, 0, 0}}, {{40, 10, 25}, {.5, .5, .5}}, {{65, 50, 10}, {.25, .5, 0}},
};

Vec3 turned(Vec3 p, Vec3 degrees, bool back) {
    for (int step = 0; step < 3; ++step) {
        const int k = back ? 2 - step : step;
        const double a = degrees[k] * (back ? -1 : 1) * tau / 360;
        const int i = (k + 1) % 3, j = (k + 2) % 3;
        const double u = p[i], v = p[j];
        p[i] = std::cos(a) * u - std::sin(a) * v;
        p[j] = std::sin(a) * u + std::cos(a) * v;
    }
    return p;
}

void print(const std::string& name, unsigned index) {
    const bool rings = name == "orbits";
    if (!rings && name != "cube") {
        throw std::invalid_argument("No positions for " + name);
    }
    const unsigned id = rings ? orbits_id : cube_id;
    const std::size_t kib = rings ? 8 : 32, budget = kib * 1024;
    const Vec3 turn = positions.at(index).turn, steps = positions.at(index).shift;
    const Vec3 shift = steps * (2. / (brick::PackedGrid::largest(budget, 8) - 1));
    const Shape source = moved(
        rings ? upright_orbits() : shape(cube_id),
        [=](Vec3 p) { return turned(p, turn, false) + shift; },
        [=](Vec3 p) { return turned(p - shift, turn, true); });
    Scene scene(source, id);
    const auto solution = scene.solve(budget);
    std::ostringstream row;
    row << name << "," << kib << "," << index << "," << turn.x << "," << turn.y << "," << turn.z
        << "," << steps.x << "," << steps.y << "," << steps.z << "," << source.centres.size() << ","
        << pieces(source.distance);
    const auto add = [&](const auto& field) {
        const auto m = scene.probes.measure(field);
        row << "," << m.inside << "," << pieces_of(field) << "," << m.near << "," << m.volume;
    };
    add(solution.field);
    add(solution.grid);
    add(SmoothGrid(source.distance, training_for(source, id), budget));
    add(ByteGrid::plain(source.distance, budget));
    std::cout << row.str() + "\n";
}
} // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        return 1;
    }
    try {
        const bool moving = std::string(argv[1]) == "positions";
        for (int i = moving ? 3 : 2; i < argc; ++i) {
            if (moving) {
                print(argv[2], std::stoul(argv[i]));
            } else {
                write(argv[1], argv[i]);
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
