// Fit the built-in objects and write the field files that the live page loads.
//   live_fields OUTPUT_FOLDER OBJECT...
//   live_fields positions INDEX...
// The second form fits the orbital rings at 8 KiB in moved and tilted positions
// and prints one CSV row for each. It measures how much the result depends on
// where the object happens to lie.
//
// A file is a four-byte little-endian header length, a JSON header and then, for
// each budget, the solver's payload and the grid's payload.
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

void write(const std::string& folder, const std::string& name) {
    const auto found = std::find(names.begin(), names.end(), name);
    if (found == names.end()) {
        throw std::invalid_argument("Unknown object " + name);
    }
    const unsigned id = found - names.begin();
    const Scene scene(shape(id), id);
    std::string header, payloads;
    for (const auto kib : budgets) {
        const auto solution = scene.solve(kib * 1024);
        header += (header.empty() ? "[" : ",\n") + solution.record;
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

// Below 8 KiB's grid step of 2/19, so that the outer ring stays in the domain.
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

// Separate pieces of the surface on a 129 cubed lattice.
template <class Field> std::size_t pieces(const Field& f) {
    return surface_topology(extract_surface([&](Vec3 p) { return f.query(p); }, 128)).components;
}

void print(unsigned index) {
    constexpr unsigned orbits_id = 2, budget = 8 * 1024;
    const Vec3 turn = positions.at(index).turn, steps = positions.at(index).shift;
    const Vec3 shift = steps * (2. / 19);
    const Distance upright = shape(orbits_id).distance;
    const Distance source = [=](Vec3 p) { return upright(turned(p - shift, turn, true)); };
    Shape moved{source, CrossingSampler(source), shape(orbits_id).centres};
    for (auto& p : moved.centres) {
        p = turned(p, turn, false) + shift;
    }
    const Scene scene(moved, orbits_id);
    const auto solution = scene.solve(budget);
    const auto plain = ByteGrid::plain(source, budget);
    std::ostringstream row;
    row << index << "," << turn.x << "," << turn.y << "," << turn.z << "," << steps.x << ","
        << steps.y << "," << steps.z << "," << moved.centres.size();
    const auto add = [&](const auto& field) {
        const auto m = scene.probes.measure(field);
        row << "," << m.inside << "," << pieces(field) << "," << m.near;
    };
    add(solution.field);
    add(solution.grid);
    add(plain);
    std::cout << row.str() + "\n";
}
} // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        return 1;
    }
    try {
        for (int i = 2; i < argc; ++i) {
            if (std::string(argv[1]) == "positions") {
                print(std::stoul(argv[i]));
            } else {
                write(argv[1], argv[i]);
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
