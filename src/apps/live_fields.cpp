// Fit the built-in objects and write the field files that the live page loads.
//   live_fields OUTPUT_FOLDER OBJECT...
//   live_fields positions INDEX...
// The second form fits the upright orbital rings at 8 KiB in moved and tilted positions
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

void write(const std::string& folder, const std::string& name) {
    const auto found = std::find(names.begin(), names.end(), name);
    if (found == names.end()) {
        throw std::invalid_argument("Unknown object " + name);
    }
    const unsigned id = found - names.begin();
    const Scene scene(shape(id), id);
    const auto original = pieces(scene.probes.reference);
    std::string header, payloads;
    for (const auto kib : budgets) {
        const auto solution = scene.solve(kib * 1024);
        auto record = solution.record;
        record.back() = ','; // Was the closing brace.
        record += "\"pieces\":{\"original\":" + std::to_string(original) +
                  ",\"adaptive\":" + std::to_string(pieces_of(solution.field)) +
                  ",\"grid\":" + std::to_string(pieces_of(solution.grid)) + "}}";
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

void print(unsigned index) {
    constexpr unsigned budget = 8 * 1024;
    const Vec3 turn = positions.at(index).turn, steps = positions.at(index).shift;
    const Vec3 shift = steps * (2. / 19);
    const Shape source = moved(
        upright_orbits(), [=](Vec3 p) { return turned(p, turn, false) + shift; },
        [=](Vec3 p) { return turned(p - shift, turn, true); });
    const Scene scene(source, orbits_id);
    const auto solution = scene.solve(budget);
    const auto plain = ByteGrid::plain(source.distance, budget);
    std::ostringstream row;
    row << index << "," << turn.x << "," << turn.y << "," << turn.z << "," << steps.x << ","
        << steps.y << "," << steps.z << "," << source.centres.size();
    const auto add = [&](const auto& field) {
        const auto m = scene.probes.measure(field);
        row << "," << m.inside << "," << pieces_of(field) << "," << m.near;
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
