// Speed of the brick solver and decoder, and the check that neither changes a payload.
// Single threaded. Also builds with Emscripten; see scripts/brick/build_wasm.sh.
#include "brick_shapes.hpp"
#include "sdf/brick_solver.hpp"
#include <chrono>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>

namespace {
using namespace sdf;
constexpr std::uint64_t final_seed = 7204519, fit_seed = 912711;
constexpr std::size_t pool = 131072;
constexpr int shape_count = 6 + brick::fresh_count;

brick::Solid solid(int i) {
    return i < 6 ? brick::development(i) : brick::fresh(i - 6, final_seed);
}

Samples fitting_points(const brick::Solid& s, int i) {
    return sample_queries(brick::Sampler(s), pool, fit_seed + unsigned(i < 6 ? i : i - 6), .5, .02);
}

double seconds() {
    using clock = std::chrono::steady_clock;
    return std::chrono::duration<double>(clock::now().time_since_epoch()).count();
}

std::string fnv1a(const std::vector<unsigned char>& data) {
    std::uint64_t hash = 0xcbf29ce484222325;
    for (auto byte : data) {
        hash = (hash ^ byte) * 0x100000001b3;
    }
    std::ostringstream out;
    out << std::hex << std::setfill('0') << std::setw(16) << hash;
    return out.str();
}

BrickOptions settings(bool ordered) {
    BrickOptions options;
    options.ordered_ties = ordered;
    return options;
}

// Payloads with ordered ties, in the form that check() reads.
void record(int first, int last) {
    std::cout << "shape,cap,bytes,loss,fnv1a\n" << std::hexfloat;
    for (int i = first; i < last; ++i) {
        const auto s = solid(i);
        BrickSolver solver(s.distance, fitting_points(s, i), settings(true));
        for (std::size_t kib : {4, 8, 16, 32, 64, 128}) {
            const auto found = solver.solve(1024 * kib);
            std::cout << s.name << ',' << 1024 * kib << ',' << found.field.payload_bytes() << ','
                      << found.loss << ',' << fnv1a(found.field.payload()) << '\n';
        }
    }
}

// Compare with recorded payloads: version one at commit 893d432, or ordered ties.
bool check(const std::string& path, bool ordered, int first, int last) {
    std::ifstream file(path);
    std::string line;
    if (!std::getline(file, line)) {
        throw std::runtime_error("Cannot read " + path);
    }
    std::map<std::string, std::vector<std::array<std::string, 4>>> rows;
    while (std::getline(file, line)) {
        std::istringstream in(line);
        std::array<std::string, 5> field;
        for (auto& f : field) {
            std::getline(in, f, ',');
        }
        rows[field[0]].push_back({field[1], field[2], field[3], field[4]});
    }
    bool good = true;
    for (int i = first; i < last; ++i) {
        const auto s = solid(i);
        BrickSolver solver(s.distance, fitting_points(s, i), settings(ordered));
        std::size_t same = 0;
        const auto& expected = rows.at(s.name);
        for (const auto& [cap, bytes, loss, hash] : expected) {
            const auto found = solver.solve(std::stoul(cap));
            same += found.field.payload_bytes() == std::stoul(bytes) &&
                    found.loss == std::strtod(loss.c_str(), nullptr) &&
                    fnv1a(found.field.payload()) == hash;
        }
        std::cout << s.name << ": " << same << '/' << expected.size() << " payloads match\n";
        good &= same == expected.size() && same > 0;
    }
    return good;
}

double quantile(std::vector<double> v, double q) {
    std::sort(v.begin(), v.end());
    return v[std::size_t(q * double(v.size() - 1) + .5)];
}

// Budgets spread evenly in log size between 4 and 128 KiB, in a fixed shuffled order.
std::vector<std::size_t> budgets(std::size_t count) {
    std::vector<std::size_t> result;
    for (std::size_t i = 0; i < count; ++i) {
        result.push_back(std::size_t(4096 * std::exp2(5 * (double(i) + .5) / double(count))));
    }
    std::mt19937_64 rng(5);
    for (std::size_t i = count; i-- > 1;) {
        std::swap(result[i], result[rng() % (i + 1)]);
    }
    return result;
}

void time_build(const char* platform, bool eager, int first, int last) {
    for (int i = first; i < last; ++i) {
        const auto s = solid(i);
        const double t0 = seconds();
        const auto fit = fitting_points(s, i);
        const double t1 = seconds();
        std::cout << platform << ',' << s.name << ',' << (eager ? "before" : "after") << ','
                  << t1 - t0 << ',';
        std::vector<double> ms;
        std::size_t calls = 0;
        double ready = 0;
        const auto tests = budgets(eager ? 6 : 64);
        if (eager) {
            const BrickTree tree(s.distance, fit);
            ready = seconds() - t1;
            calls = tree.oracle_calls;
            for (auto cap : tests) {
                const double start = seconds();
                const BrickField field(s.distance, tree, brick_allocate(tree, cap));
                ms.push_back(1000 * (seconds() - start));
            }
        } else {
            BrickSolver solver(s.distance, fit);
            solver.prepare(4096, 131072);
            ready = seconds() - t1;
            for (auto cap : tests) {
                const double start = seconds();
                solver.solve(cap);
                ms.push_back(1000 * (seconds() - start));
            }
            calls = solver.stats().oracle_calls;
        }
        std::cout << ready << ',' << quantile(ms, .5) << ',' << quantile(ms, .95) << ','
                  << quantile(ms, 1) << ',' << tests.size() << ',' << calls << std::endl;
    }
}
} // namespace

int main(int argc, char** argv) {
#ifdef __EMSCRIPTEN__
    const char* platform = "wasm";
#else
    const char* platform = "native";
#endif
    try {
        const std::string mode = argc > 1 ? argv[1] : "";
        const int first = argc > 3 ? std::stoi(argv[3]) : 0;
        const int last = argc > 4 ? std::stoi(argv[4]) : shape_count;
        if (first < 0 || last > shape_count || first >= last) {
            throw std::invalid_argument("Invalid shape range");
        }
        if ((mode == "check" || mode == "check-ordered") && argc > 2) {
            return check(argv[2], mode == "check-ordered", first, last) ? 0 : 1;
        }
        if (mode == "record" && argc > 2 && std::string(argv[2]) == "ordered") {
            record(first, last);
            return 0;
        }
        if (mode == "build" && argc > 2) {
            time_build(platform, std::string(argv[2]) == "before", first, last);
            return 0;
        }
        throw std::invalid_argument(
            "Usage: sdf_brick_speed check|check-ordered payloads.csv [FIRST LAST] | "
            "record ordered [FIRST LAST] | build before|after [FIRST LAST]");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
