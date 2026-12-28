#pragma once
#include "brick_grid.hpp"
#include <numeric>

namespace brick {
// How a grid is read along one axis: the weights of the four samples around a point
// that lies t past the second one. Three axes are multiplied.
using Reading = std::array<double, 4> (*)(double t);

inline std::array<double, 4> linear_weights(double t) {
    return {0, 1 - t, t, 0};
}

struct RefitOptions {
    // Pull towards the starting samples, which also settles those that no point reaches.
    double ridge = .01;
    // Stop when the squared gradient has fallen by this factor.
    double tolerance = 1e-9;
    int iterations = 60;
};

// One point: the 64 samples it reads, as four per axis.
struct RefitRow {
    std::array<std::array<std::uint32_t, 4>, 3> at;
    std::array<std::array<float, 4>, 3> weight;

    // Calls visit(sample index, weight) for the 64 samples in reach.
    template <class Visit> void each(const Visit& visit) const {
        for (int z = 0; z < 4; ++z) {
            for (int y = 0; y < 4; ++y) {
                const float outer = weight[2][z] * weight[1][y];
                const std::uint32_t base = at[2][z] + at[1][y];
                for (int x = 0; x < 4; ++x) {
                    visit(base + at[0][x], double(outer * weight[0][x]));
                }
            }
        }
    }
};

// Grid samples with the least squared error at the points when the grid is read with
// the given weights: conjugate gradients on the normal equations, from `start`.
inline std::vector<double> refit_grid(const Samples& points, const std::vector<double>& start,
                                      unsigned side, Reading reading, RefitOptions options = {}) {
    if (side < 2 || start.size() != std::size_t(side) * side * side) {
        throw std::invalid_argument("Wrong number of grid samples");
    }
    std::vector<RefitRow> rows;
    rows.reserve(points.size());
    for (const auto& s : points) {
        RefitRow row;
        for (int k = 0; k < 3; ++k) {
            const auto [first, t] = PackedGrid::cell(s.point[k], side);
            const auto weights = reading(t);
            for (int j = 0; j < 4; ++j) {
                const int i = std::clamp(int(first) + j - 1, 0, int(side) - 1);
                row.at[k][j] = std::uint32_t(i) * (k == 0 ? 1 : k == 1 ? side : side * side);
                row.weight[k][j] = float(weights[j]);
            }
        }
        rows.push_back(row);
    }
    const std::size_t n = start.size();
    const auto dot = [](const std::vector<double>& a, const std::vector<double>& b) {
        return std::inner_product(a.begin(), a.end(), b.begin(), 0.);
    };
    const auto read = [](const RefitRow& row, const std::vector<double>& values) {
        double sum = 0;
        row.each([&](std::uint32_t i, double w) { sum += w * values[i]; });
        return sum;
    };
    std::vector<double> x = start, gradient(n), product(n);
    for (std::size_t j = 0; j < rows.size(); ++j) {
        const double miss = points[j].distance - read(rows[j], x);
        rows[j].each([&](std::uint32_t i, double w) { gradient[i] += w * miss; });
    }
    std::vector<double> direction = gradient;
    double left = dot(gradient, gradient);
    const double enough = options.tolerance * left;
    for (int step = 0; step < options.iterations && left > enough; ++step) {
        for (std::size_t i = 0; i < n; ++i) {
            product[i] = options.ridge * direction[i];
        }
        for (const auto& row : rows) {
            const double value = read(row, direction);
            row.each([&](std::uint32_t i, double w) { product[i] += w * value; });
        }
        const double length = left / dot(direction, product);
        for (std::size_t i = 0; i < n; ++i) {
            x[i] += length * direction[i];
            gradient[i] -= length * product[i];
        }
        const double next = dot(gradient, gradient);
        for (std::size_t i = 0; i < n; ++i) {
            direction[i] = gradient[i] + next / left * direction[i];
        }
        left = next;
    }
    return x;
}

// The samples that a packed grid holds, with x fastest.
inline std::vector<double> decoded_samples(const PackedGrid& grid) {
    std::vector<double> result;
    const unsigned side = grid.side();
    for (std::size_t i = 0; i < std::size_t(side) * side * side; ++i) {
        result.push_back(grid.sample(i));
    }
    return result;
}
} // namespace brick
