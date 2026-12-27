#pragma once
#include "nanovdb_field.hpp"
#include <numeric>

namespace fair {
using namespace nano_study;

struct Fit {
    size_t active{}, isolated{}, cubes{};
    int iterations{};
    double before{}, after{}, relative{};
};

using Values = std::vector<double>;
using Eight = std::array<double, 8>;

// Symmetric evaluation matrix B at the eight Gauss points. Apply one factor
// per axis. B^T B has the same form with off-diagonal weight 1/3 per factor.
inline Eight tensor(Eight v, double weight) {
    for (int step : {1, 2, 4}) {
        for (int i = 0; i < 8; ++i) {
            if (i & step) {
                continue;
            }
            const double change = weight * (v[i + step] - v[i]);
            v[i] += change;
            v[i + step] -= change;
        }
    }
    return v;
}

struct Cube {
    std::array<int, 8> indices;
    Eight targets;

    Eight gather(const Values& values) const {
        Eight v;
        for (int i = 0; i < 8; ++i) {
            v[i] = values[indices[i]];
        }
        return v;
    }

    void add(Values& out, const Eight& v) const {
        for (int i = 0; i < 8; ++i) {
            out[indices[i]] += v[i];
        }
    }
};

inline double inner(const Values& a, const Values& b) {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.);
}

inline Fit fit_grid(Source& source, const Oracle& oracle, int n) {
    const double h = 2. / n, g = (1 - 1 / std::sqrt(3.)) / 2;
    const int side = n + 1;
    std::vector<int> ids(side * side * side, -1);
    auto index = [&](int x, int y, int z) { return (x * side + y) * side + z; };
    auto acc = source.getAccessor();
    std::vector<nv::Coord> coords;
    Values x;
    for (int i = 0; i <= n; ++i) {
        for (int j = 0; j <= n; ++j) {
            for (int k = 0; k <= n; ++k) {
                nv::Coord p(i, j, k);
                if (acc.isActive(p)) {
                    ids[index(i, j, k)] = int(coords.size());
                    coords.push_back(p);
                    x.push_back(acc.getValue(p));
                }
            }
        }
    }
    const auto m = x.size();
    std::vector<Cube> cubes;
    Values diagonal(m), rhs(m);
    for (auto p : coords) {
        if (p[0] == n || p[1] == n || p[2] == n) {
            continue;
        }
        Cube cube;
        for (int i = 0; i < 8; ++i) {
            cube.indices[i] = ids[index(p[0] + (i & 1), p[1] + ((i >> 1) & 1), p[2] + (i >> 2))];
        }
        if (*std::min_element(cube.indices.begin(), cube.indices.end()) < 0) {
            continue;
        }
        for (int i = 0; i < 8; ++i) {
            Vec3 q;
            for (int axis = 0; axis < 3; ++axis) {
                q[axis] = (p[axis] + (i & (1 << axis) ? 1 - g : g)) * h - 1;
            }
            cube.targets[i] = oracle.distance(q);
            diagonal[cube.indices[i]] += 8. / 27;
        }
        cube.add(rhs, tensor(cube.targets, g));
        cubes.push_back(cube);
    }
    require(!cubes.empty(), "Empty active domain");
    Fit result;
    result.cubes = cubes.size();
    result.active = m;
    for (auto& d : diagonal) {
        if (d == 0) {
            ++result.isolated;
            d = 1;
        }
    }
    Values residual(m), z(m), direction(m), product(m);
    // Re-evaluate the objective and B^T (target - Bx) independently of the CG
    // recurrence. Excluded voxels have zero residual and never move.
    auto evaluate = [&] {
        std::fill(residual.begin(), residual.end(), 0.);
        double sse = 0;
        for (const auto& c : cubes) {
            Eight e = tensor(c.gather(x), g);
            for (int i = 0; i < 8; ++i) {
                e[i] = c.targets[i] - e[i];
                sse += e[i] * e[i];
            }
            c.add(residual, tensor(e, g));
        }
        return sse;
    };
    result.before = evaluate();
    double previous = 0;
    const double scale = inner(rhs, rhs);
    while (inner(residual, residual) > 1e-20 * scale && result.iterations < 160) {
        for (size_t i = 0; i < m; ++i) {
            z[i] = residual[i] / diagonal[i];
        }
        const double rho = inner(z, residual);
        const double beta = previous ? rho / previous : 0;
        for (size_t i = 0; i < m; ++i) {
            direction[i] = z[i] + beta * direction[i];
        }
        std::fill(product.begin(), product.end(), 0.);
        for (const auto& c : cubes) {
            c.add(product, tensor(c.gather(direction), 1. / 3));
        }
        const double alpha = rho / inner(direction, product);
        for (size_t i = 0; i < m; ++i) {
            x[i] += alpha * direction[i];
            residual[i] -= alpha * product[i];
        }
        previous = rho;
        ++result.iterations;
    }
    result.after = evaluate();
    result.relative = std::sqrt(inner(residual, residual) / scale);
    require(result.after <= result.before && result.relative <= 1e-9,
            "Grid fit failed convergence");
    for (size_t i = 0; i < m; ++i) {
        acc.setValue(coords[i], float(x[i]));
    }
    return result;
}
} // namespace fair
