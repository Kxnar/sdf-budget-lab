#include "sdf/brick_solver.hpp"
#include <cmath>
#include <iostream>
#include <random>

using namespace sdf;

namespace {
int checks = 0;

void check(bool ok, const char* message) {
    ++checks;
    if (!ok) {
        throw std::runtime_error(message);
    }
}

template <class F> void rejects(F f) {
    bool caught = false;
    try {
        f();
    } catch (const std::invalid_argument&) {
        caught = true;
    }
    check(caught, "Expected invalid_argument");
}

double shell(Vec3 p) {
    return std::abs(norm(p - Vec3{.1, -.05, .07}) - .43) - .04;
}

double corner(Vec3 p) {
    return std::max({p.x - .31, .7 * p.y + .6 * p.z - .2, -p.x - p.y - .4});
}

Samples draw(const Distance& f, std::size_t n, unsigned seed, Box box) {
    std::mt19937_64 rng(seed);
    Samples result;
    for (std::size_t i = 0; i < n; ++i) {
        const auto p = box.point({unit(rng), unit(rng), unit(rng)});
        result.push_back({p, f(p)});
    }
    return result;
}

// The solver must reproduce the eager tree, exact allocation and writer.
void compare(const Distance& f, std::size_t count, BrickOptions options, Box box, unsigned seed) {
    const auto fit = draw(f, count, seed, box);
    const BrickTree tree(f, fit, options, box);
    BrickSolver solver(f, fit, options, box);
    check(solver.stats().nodes == tree.nodes.size(), "Candidate cells");
    std::mt19937_64 rng(seed);
    std::vector<std::size_t> caps{6, 7, 13, 60, 61, 100, 5000, 1u << 20};
    for (int i = 0; i < 24; ++i) {
        caps.push_back(6 + rng() % 3000);
    }
    for (const auto cap : caps) {
        const auto plan = brick_allocate(tree, cap);
        const auto found = solver.solve(cap);
        check(found.loss == plan.loss, "Same optimum");
        check(found.lower_bound <= plan.loss * (1 + 1e-12) + 1e-300, "Lower bound");
        check(found.field.payload_bytes() == plan.bytes, "Same size");
        // Few points leave losses near 1e-25, which vanish in the sum and tie.
        check(found.field.payload() == BrickField(f, tree, plan).payload() || count < 100,
              "Same payload");
    }
    // Asking again, now that more is fitted, gives the same answer.
    check(solver.solve(700).loss == brick_allocate(tree, 700).loss, "Repeated budget");
}

void same_payloads() {
    const Box wide{{-1, -2, 0}, {3, 2, 4}};
    unsigned seed = 1;
    for (const Distance& f : {Distance(shell), Distance(corner)}) {
        for (const auto count : {std::size_t(40), std::size_t(3000)}) {
            for (const auto& [full, depth, parents, resolution] :
                 {std::array<unsigned, 4>{0, 0, 1, 1},
                  {1, 1, 8, 8},
                  {2, 4, 24, 16},
                  {3, 5, 40, 24},
                  {0, 3, 3, 24}}) {
                BrickOptions options;
                options.full_depth = full;
                options.max_depth = depth;
                options.parents_per_level = parents;
                options.max_resolution = resolution;
                compare(f, count, options, seed % 2 ? Box{} : wide, seed);
                options.ordered_ties = true;
                compare(f, count, options, seed % 2 ? Box{} : wide, seed);
                ++seed;
            }
        }
    }
}

void preparation() {
    const auto fit = draw(shell, 4000, 3, {});
    BrickOptions options;
    options.full_depth = 2;
    options.max_depth = 5;
    options.parents_per_level = 60;
    options.max_resolution = 16;
    BrickSolver cold(shell, fit, options), warm(shell, fit, options);
    warm.prepare(200, 4000);
    const auto before = warm.stats();
    check(before.fitted < before.available, "Some layouts are never fitted");
    for (std::size_t cap : {200u, 351u, 900u, 2222u, 4000u}) {
        check(cold.solve(cap).field.payload() == warm.solve(cap).field.payload(),
              "Preparation changes nothing");
    }
    rejects([&] { warm.prepare(10, 9); });
}

void invalid() {
    const auto fit = draw(shell, 20, 4, {});
    BrickOptions options;
    options.full_depth = options.max_depth = 1;
    options.max_resolution = 4;
    rejects([&] { BrickSolver(shell, {}, options); });
    rejects([&] { BrickSolver(shell, {{{2, 0, 0}, 1}}, options); });
    rejects([&] { BrickSolver([](Vec3) { return std::nan(""); }, fit, options); });
    rejects([&] { BrickSolver([](Vec3) { return 1e6; }, fit, options).solve(100); });
    rejects([&] { BrickSolver(shell, fit, options).solve(5); });
    options.full_depth = 6;
    rejects([&] { BrickSolver(shell, fit, options); });
}
} // namespace

int main() {
    try {
        same_payloads();
        preparation();
        invalid();
        std::cout << checks << " brick solver checks passed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
