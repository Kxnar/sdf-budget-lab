#include "sdf/brick.hpp"
#include <cmath>
#include <iostream>
#include <limits>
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

double ball(Vec3 p) {
    return norm(p - Vec3{.1, -.05, .07}) - .43;
}

Samples draw(const Distance& f, std::size_t n, unsigned seed, Box box = {}) {
    std::mt19937_64 rng(seed);
    Samples result;
    for (std::size_t i = 0; i < n; ++i) {
        const auto p = box.point({unit(rng), unit(rng), unit(rng)});
        result.push_back({p, f(p)});
    }
    return result;
}

BrickOptions small() {
    BrickOptions options;
    options.full_depth = 2;
    options.max_depth = 4;
    options.parents_per_level = 24;
    options.max_resolution = 16;
    return options;
}

double decoded_loss(const BrickField& field, const Samples& fit, double scale) {
    double sum = 0;
    for (const auto& s : fit) {
        const double e = (field.query(s.point) - s.distance) / scale;
        sum += e * e;
    }
    return sum;
}

void sizes() {
    check(brick_size(brick_branch) == 12, "Branch size");
    check(brick_kind(1).cells == 0 && brick_size(1) == 5, "Plane size");
    for (unsigned k = 2; k < brick_kind_count(); ++k) {
        const auto kind = brick_kind(static_cast<unsigned char>(k));
        const std::size_t n = kind.cells + 1;
        const std::size_t header = kind.cells == 1 ? 3 : 6;
        check(brick_size(static_cast<unsigned char>(k)) == header + (n * n * n * kind.bits + 7) / 8,
              "Brick size");
    }
    rejects([] { brick_kind(brick_branch); });
    rejects([] { brick_kind(static_cast<unsigned char>(brick_kind_count())); });
    rejects([] { brick_size(255); });
}

// Every layout, alone at the root, against an independent reading of the format.
void layouts() {
    const Box box{{-1, -2, 0}, {3, 2, 4}};
    const auto f = [](Vec3 p) {
        return .3 * p.x - .2 * p.y + .1 * p.z + .15 * std::sin(1.5 * p.x) * std::cos(p.y + p.z);
    };
    const auto fit = draw(f, 400, 5, box);
    BrickOptions options;
    options.full_depth = options.max_depth = 0;
    const BrickTree tree(f, fit, options, box);
    for (unsigned k = 1; k < brick_kind_count(); ++k) {
        const auto kind = brick_kind(static_cast<unsigned char>(k));
        if (kind.cells > 16) {
            continue;
        }
        BrickAllocation plan;
        plan.kind = {static_cast<unsigned char>(k)};
        plan.bytes = 1 + brick_size(plan.kind[0]);
        const BrickField field(f, tree, plan);
        const auto& data = field.payload();
        const double offset = std::int16_t(data[1] | data[2] << 8) / 8192. * 4;
        const double step = kind.cells ? 4 * std::pow(2., -data[3] / 12.) * 4 : 0;
        const std::size_t slopes = kind.cells ? 4 : 3;
        const std::size_t first = 1 + (kind.cells == 1 ? 3 : (kind.cells ? 6 : 5));
        const auto sample = [&](unsigned x, unsigned y, unsigned z) {
            const std::size_t n = kind.cells + 1;
            const std::size_t bit = (x + n * (y + n * z)) * kind.bits;
            unsigned code = 0;
            for (unsigned b = 0; b < kind.bits; ++b) {
                code |= (data[first + (bit + b) / 8] >> ((bit + b) % 8) & 1u) << b;
            }
            return code;
        };
        for (const auto& s : draw(f, 100, 6 + k, box)) {
            const Vec3 u{(s.point.x + 1) / 4, (s.point.y + 2) / 4, s.point.z / 4};
            double expected = offset;
            if (kind.cells != 1) {
                for (int axis = 0; axis < 3; ++axis) {
                    const auto slope = static_cast<signed char>(data[slopes + axis]);
                    expected += slope / 64. * 4 * (u[axis] - .5);
                }
            }
            if (kind.cells) {
                std::array<unsigned, 3> i;
                Vec3 t;
                for (int axis = 0; axis < 3; ++axis) {
                    i[axis] = std::min(unsigned(u[axis] * kind.cells), kind.cells - 1);
                    t[axis] = u[axis] * kind.cells - i[axis];
                }
                for (unsigned c = 0; c < 8; ++c) {
                    const unsigned a = c & 1, b = c >> 1 & 1, d = c >> 2;
                    expected += step * sample(i[0] + a, i[1] + b, i[2] + d) * (a ? t.x : 1 - t.x) *
                                (b ? t.y : 1 - t.y) * (d ? t.z : 1 - t.z);
                }
            }
            check(std::abs(field.query(s.point) - expected) < 1e-12, "Independent decode");
        }
        // The loss used by the solver is the loss of the stored field.
        for (const auto& leaf : tree.nodes[0].leaves) {
            if (leaf.kind == k) {
                check(std::abs(decoded_loss(field, fit, 4) - leaf.loss) < 1e-10 * (1 + leaf.loss),
                      "Root loss");
            }
        }
    }
}

void projection() {
    // A continuous trilinear function is reproduced, and no other brick has a
    // smaller squared error at the Gauss points.
    const auto linear = [](Vec3 p) { return .2 + p.x - 2 * p.y * p.z + p.x * p.y * p.z; };
    for (unsigned n : {1u, 2u, 5u}) {
        const auto v = fit_brick_samples(linear, {}, n);
        for (unsigned i = 0; i < v.size(); ++i) {
            const unsigned m = n + 1;
            const Vec3 p{2. * (i % m) / n - 1, 2. * (i / m % m) / n - 1, 2. * (i / m / m) / n - 1};
            check(std::abs(v[i] - linear(p)) < 1e-12, "Trilinear reproduction");
        }
    }
    const unsigned n = 3, m = 4;
    const auto v = fit_brick_samples(ball, {}, n);
    std::vector<double> gradient(v.size());
    const double g = .5 / std::sqrt(3.);
    for (unsigned i = 0; i < 8 * n * n * n; ++i) {
        const std::array<unsigned, 3> at{i % (2 * n), i / (2 * n) % (2 * n), i / (4 * n * n)};
        Vec3 p, t;
        for (int k = 0; k < 3; ++k) {
            t[k] = .5 + (at[k] % 2 ? g : -g);
            p[k] = 2 * (at[k] / 2 + t[k]) / n - 1;
        }
        std::array<double, 8> weight;
        std::array<unsigned, 8> index;
        double error = -ball(p);
        for (unsigned c = 0; c < 8; ++c) {
            weight[c] = (c & 1 ? t.x : 1 - t.x) * (c & 2 ? t.y : 1 - t.y) * (c & 4 ? t.z : 1 - t.z);
            index[c] = at[0] / 2 + (c & 1) + m * (at[1] / 2 + (c >> 1 & 1)) +
                       m * m * (at[2] / 2 + (c >> 2));
            error += weight[c] * v[index[c]];
        }
        for (unsigned c = 0; c < 8; ++c) {
            gradient[index[c]] += error * weight[c];
        }
    }
    for (double value : gradient) {
        check(std::abs(value) < 1e-12, "Least-squares optimality");
    }
    rejects([] { fit_brick_samples(ball, {}, 0); });
}

// Enumerate every pruning and layout of a hand-made two-level tree.
void exhaustive() {
    BrickTree tree(ball, draw(ball, 50, 1), [] {
        BrickOptions o;
        o.full_depth = o.max_depth = 1;
        o.max_resolution = 2;
        return o;
    }());
    std::mt19937_64 rng(9);
    for (int trial = 0; trial < 40; ++trial) {
        for (auto& node : tree.nodes) {
            node.leaves.clear();
            for (unsigned char kind : {1, 2, 5}) {
                node.leaves.push_back({kind, double(rng() % 41) / 8});
            }
        }
        std::vector<std::pair<std::size_t, double>> solutions;
        for (const auto& leaf : tree.nodes[0].leaves) {
            solutions.push_back({1 + brick_size(leaf.kind), leaf.loss});
        }
        for (unsigned code = 0; code < 6561; ++code) {
            std::size_t bytes = 13;
            double loss = 0;
            for (unsigned c = 0, value = code; c < 8; ++c, value /= 3) {
                const auto& leaf = tree.nodes[1 + c].leaves[value % 3];
                bytes += brick_size(leaf.kind);
                loss += leaf.loss;
            }
            solutions.push_back({bytes, loss});
        }
        for (std::size_t cap = 6; cap < 110; ++cap) {
            double best = std::numeric_limits<double>::infinity();
            for (const auto& [bytes, loss] : solutions) {
                if (bytes <= cap) {
                    best = std::min(best, loss);
                }
            }
            const auto plan = brick_allocate(tree, cap);
            check(std::abs(plan.loss - best) < 1e-12 && plan.bytes <= cap, "Exact allocation");
            check(plan.lower_bound <= best + 1e-12, "Lower bound");
        }
    }
}

// Full byte-by-byte knapsack with no pruning, on a real three-level tree.
std::vector<double> knapsack(const BrickTree& tree, std::size_t v, std::size_t cap) {
    constexpr double none = std::numeric_limits<double>::infinity();
    std::vector<double> table(cap + 1, none);
    const auto& node = tree.nodes[v];
    if (node.first_child && cap >= 12) {
        table[12] = 0;
        for (unsigned c = 0; c < 8; ++c) {
            const auto child = knapsack(tree, node.first_child + c, cap);
            std::vector<double> next(cap + 1, none);
            for (std::size_t a = 0; a <= cap; ++a) {
                for (std::size_t b = 0; table[a] < none && a + b <= cap; ++b) {
                    next[a + b] = std::min(next[a + b], table[a] + child[b]);
                }
            }
            table = std::move(next);
        }
    }
    for (const auto& leaf : node.leaves) {
        if (brick_size(leaf.kind) <= cap) {
            auto& entry = table[brick_size(leaf.kind)];
            entry = std::min(entry, leaf.loss);
        }
    }
    return table;
}

void allocation() {
    const auto fit = draw(ball, 3000, 11);
    const BrickTree tree(ball, fit, small());
    const auto table = knapsack(tree, 0, 1500);
    double previous = std::numeric_limits<double>::infinity();
    for (std::size_t cap : {6, 60, 61, 200, 333, 700, 1200, 1501}) {
        double best = std::numeric_limits<double>::infinity();
        for (std::size_t b = 0; b < cap; ++b) {
            best = std::min(best, table[b]);
        }
        const auto plan = brick_allocate(tree, cap);
        check(std::abs(plan.loss - best) <= 1e-12 * (1 + best), "Matches the full knapsack");
        check(plan.loss <= previous && plan.bytes <= cap, "Monotone in the cap");
        previous = plan.loss;
        const BrickField field(ball, tree, plan);
        check(field.payload_bytes() == plan.bytes, "Payload accounting");
        check(std::abs(decoded_loss(field, fit, 2) - plan.loss) < 1e-10, "Decoded loss");
    }
    rejects([&] { brick_allocate(tree, 5); });
    BrickAllocation wrong;
    rejects([&] { BrickField(ball, tree, wrong); });
}

void round_trip() {
    const BrickTree tree(ball, draw(ball, 3000, 12), small());
    const BrickField field(ball, tree, brick_allocate(tree, 900));
    const BrickField copy(field.payload());
    check(copy.payload() == field.payload(), "Payload round trip");
    auto points = draw(ball, 5000, 13);
    for (double x : {-1., -.5, 0., .25, 1.}) {
        for (double y : {-1., -.5, 0., .25, 1.}) {
            points.push_back({{x, y, 1}, 0});
        }
    }
    for (const auto& s : points) {
        check(copy.query(s.point) == field.query(s.point), "Query round trip");
    }
    double volume = 0;
    for (const auto& [box, kind] : field.leaves()) {
        const auto d = box.hi - box.lo;
        volume += d.x * d.y * d.z;
        check(kind.bits <= 8, "Leaf kind");
    }
    check(std::abs(volume - 8) < 1e-12, "Leaves tile the domain");
    for (Vec3 p : {Vec3{1.1, 0, 0}, Vec3{0, std::nan(""), 0}}) {
        bool caught = false;
        try {
            copy.query(p);
        } catch (const std::out_of_range&) {
            caught = true;
        }
        check(caught, "Outside query");
    }
}

void hostile() {
    const BrickTree tree(ball, draw(ball, 3000, 14), small());
    const auto good = BrickField(ball, tree, brick_allocate(tree, 700)).payload();
    check(good[0] == brick_branch, "Fixture must branch");
    rejects([] { BrickField(std::vector<unsigned char>{}); });
    rejects([&] { BrickField(good, {{0, 0, 0}, {0, 1, 1}}); });
    for (std::size_t n = 0; n < good.size(); ++n) {
        rejects([&] { BrickField({good.begin(), good.begin() + std::ptrdiff_t(n)}); });
    }
    auto longer = good;
    longer.push_back(0);
    rejects([&] { BrickField{longer}; });
    // Offsets that point back at the root, just past the record or far away.
    for (std::uint32_t offset : {0u, 1u, 12u, 14u, 0x7fffffffu, 0xffffffffu}) {
        auto bad = good;
        for (int c = 0; c < 4; ++c) {
            bad[9 + c] = static_cast<unsigned char>(offset >> (8 * c));
        }
        rejects([&] { BrickField{bad}; });
    }
    // A chain of branches deeper than the limit, and kinds that do not exist.
    std::vector<unsigned char> chain{0};
    for (unsigned depth = 0; depth < 64; ++depth) {
        const auto offset = std::uint32_t(chain.size() + 12);
        std::vector<unsigned char> record{0, 1, 1, 1, 1, 1, 1, 1};
        for (int c = 0; c < 4; ++c) {
            record.push_back(static_cast<unsigned char>(offset >> (8 * c)));
        }
        chain.insert(chain.end(), record.begin(), record.end());
    }
    rejects([&] { BrickField{chain}; });
    for (unsigned kind = brick_kind_count(); kind < 256; ++kind) {
        rejects([&] { BrickField({static_cast<unsigned char>(kind), 0, 0, 0, 0, 0}); });
    }
    // Any mutation is rejected or decodes to finite values everywhere.
    std::mt19937_64 rng(15);
    const auto probes = draw(ball, 40, 16);
    std::size_t accepted = 0;
    for (int trial = 0; trial < 40000; ++trial) {
        auto bad = good;
        const unsigned edits = 1 + unsigned(rng() % 4);
        for (unsigned e = 0; e < edits; ++e) {
            const auto range = trial % 2 ? bad.size() : std::size_t(60);
            bad[rng() % range] = static_cast<unsigned char>(rng());
        }
        if (trial % 5 == 0) {
            bad.resize(rng() % (bad.size() + 1));
        }
        try {
            const BrickField field(bad);
            ++accepted;
            for (const auto& s : probes) {
                check(std::isfinite(field.query(s.point)), "Finite hostile decode");
            }
        } catch (const std::invalid_argument&) {
            ++checks;
        }
    }
    check(accepted > 0 && accepted < 40000, "Mutations reach both outcomes");
}

void settings() {
    const auto fit = draw(ball, 20, 17);
    rejects([&] { BrickTree(ball, {}, small()); });
    rejects([&] { BrickTree(ball, {{{2, 0, 0}, 1}}, small()); });
    rejects([&] { BrickTree([](Vec3) { return std::nan(""); }, fit, small()); });
    rejects([&] { BrickTree([](Vec3) { return 1e6; }, fit, small()); });
    auto options = small();
    options.full_depth = 6;
    rejects([&] { BrickTree(ball, fit, options); });
    options = small();
    options.max_resolution = 2;
    rejects([&] { BrickTree(ball, fit, options); });
}
} // namespace

int main() {
    try {
        sizes();
        layouts();
        projection();
        exhaustive();
        allocation();
        round_trip();
        hostile();
        settings();
        std::cout << checks << " brick checks passed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
