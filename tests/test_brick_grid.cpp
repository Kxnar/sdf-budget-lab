#include "grid_refit.hpp"
#include <cmath>
#include <iostream>
#include <random>

using namespace brick;

namespace {
int checks = 0;

void check(bool ok, const char* message) {
    ++checks;
    if (!ok) {
        throw std::runtime_error(message);
    }
}

Vec3 anywhere(std::mt19937_64& rng) {
    return {2 * unit(rng) - 1, 2 * unit(rng) - 1, 2 * unit(rng) - 1};
}

std::vector<double> noise(unsigned side, std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::vector<double> result(std::size_t(side) * side * side);
    for (auto& v : result) {
        v = 2 * unit(rng) - 1;
    }
    return result;
}

// Catmull-Rom as the cubic through b and c with the slopes (c - a) / 2 and (d - b) / 2.
double hermite(double a, double b, double c, double d, double t) {
    const double from = (c - a) / 2, to = (d - b) / 2;
    return b + t * (from + t * (3 * (c - b) - 2 * from - to + t * (2 * (b - c) + from + to)));
}

double hermite_grid(const PackedGrid& grid, Vec3 p) {
    const int side = int(grid.side());
    const auto along = [&](int k, const auto& value) {
        const double v = (p[k] + 1) / 2 * (side - 1);
        const int i = std::min(int(v), side - 2);
        const auto at = [&](int j) { return value(std::clamp(j, 0, side - 1)); };
        return hermite(at(i - 1), at(i), at(i + 1), at(i + 2), v - i);
    };
    return along(2, [&](int z) {
        return along(1, [&](int y) {
            return along(0, [&](int x) {
                return grid.sample(std::size_t(x) +
                                   std::size_t(side) * (std::size_t(y) + std::size_t(side) * z));
            });
        });
    });
}

void reading() {
    std::mt19937_64 rng(1);
    for (unsigned side : {2u, 3u, 4u, 5u, 9u}) {
        const PackedGrid grid(noise(side, side), side, 8);
        std::vector<Vec3> points;
        for (int i = 0; i < 2000; ++i) {
            Vec3 p = anywhere(rng);
            for (int k = 0; k < 3; ++k) {
                if (rng() % 8 == 0) {
                    p[k] = 2. * double(rng() % side) / (side - 1) - 1;
                }
            }
            points.push_back(p);
            check(std::abs(grid.query_cubic(p) - hermite_grid(grid, p)) < 1e-13,
                  "Cubic reading follows its definition");
        }
        std::vector<double> batch(points.size());
        grid.query(points.data(), batch.data(), points.size());
        for (std::size_t i = 0; i < points.size(); ++i) {
            check(batch[i] == grid.query(points[i]), "Batch reading keeps every bit");
        }
        const auto samples = decoded_samples(grid);
        for (unsigned i = 0; i < samples.size(); ++i) {
            const Vec3 node{2. * (i % side) / (side - 1) - 1,
                            2. * (i / side % side) / (side - 1) - 1,
                            2. * (i / side / side) / (side - 1) - 1};
            check(std::abs(grid.query(node) - samples[i]) < 1e-12 &&
                      std::abs(grid.query_cubic(node) - samples[i]) < 1e-12,
                  "Both readings pass through the samples");
        }
    }
}

// The quantity that refit_grid minimises.
double objective(const Samples& points, const std::vector<double>& start,
                 const std::vector<double>& x, unsigned side, Reading reading, double ridge) {
    double sum = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        sum += ridge * (x[i] - start[i]) * (x[i] - start[i]);
    }
    for (const auto& s : points) {
        std::array<int, 3> cell;
        std::array<std::array<double, 4>, 3> w;
        for (int k = 0; k < 3; ++k) {
            const double v = (s.point[k] + 1) / 2 * (side - 1);
            cell[k] = std::min(int(v), int(side) - 2);
            w[k] = reading(v - cell[k]);
        }
        double value = 0;
        for (int c = 0; c < 64; ++c) {
            const std::array<int, 3> j{c % 4, c / 4 % 4, c / 16};
            std::size_t index = 0;
            for (int k = 2; k >= 0; --k) {
                index =
                    index * side + std::size_t(std::clamp(cell[k] + j[k] - 1, 0, int(side) - 1));
            }
            value += w[0][j[0]] * w[1][j[1]] * w[2][j[2]] * x[index];
        }
        sum += (value - s.distance) * (value - s.distance);
    }
    return sum;
}

void refit() {
    constexpr unsigned side = 6;
    std::mt19937_64 rng(2);
    const auto start = noise(side, 3);
    for (const Reading reading : {Reading(linear_weights), Reading(cubic_weights)}) {
        Samples points;
        for (int i = 0; i < 400; ++i) {
            Vec3 p = anywhere(rng);
            p.x = std::abs(p.x); // Samples on the far side stay out of reach.
            points.push_back({p, std::sin(3 * p.x) * p.y + p.z * p.z});
        }
        const RefitOptions options{.05, 1e-22, 400};
        const auto x = refit_grid(points, start, side, reading, options);
        const auto cost = [&](const std::vector<double>& v) {
            return objective(points, start, v, side, reading, options.ridge);
        };
        const double best = cost(x);
        check(best < cost(start) / 2, "Refit improves the fit");
        for (std::size_t i = 0; i < x.size(); ++i) {
            auto up = x, down = x;
            up[i] += 1e-3;
            down[i] -= 1e-3;
            check(std::abs(cost(up) - cost(down)) < 1e-8, "Refit is a minimum");
        }
        check(x[0] == start[0], "A sample out of reach keeps its value");
    }
    // Points taken from a cubic grid give that grid back.
    const PackedGrid grid(start, side, 8);
    Samples points;
    for (int i = 0; i < 20000; ++i) {
        const Vec3 p = anywhere(rng);
        points.push_back({p, grid.query_cubic(p)});
    }
    const auto found = refit_grid(points, std::vector<double>(start.size()), side, cubic_weights,
                                  {1e-9, 1e-24, 2000});
    const auto expected = decoded_samples(grid);
    for (std::size_t i = 0; i < found.size(); ++i) {
        check(std::abs(found[i] - expected[i]) < 1e-4, "Refit recovers a known grid");
    }
    bool caught = false;
    try {
        refit_grid(points, start, side + 1, cubic_weights);
    } catch (const std::invalid_argument&) {
        caught = true;
    }
    check(caught, "Refit rejects the wrong number of samples");
}
} // namespace

int main() {
    try {
        reading();
        refit();
        std::cout << checks << " brick grid checks passed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
