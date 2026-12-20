#include "sdf/oracle.hpp"
#include "sdf/robust.hpp"
#include <iostream>
#include <limits>

namespace {
using namespace sdf;

void check(bool pass, const char* message) {
    if (!pass) {
        throw std::runtime_error(message);
    }
}

template <class F> void rejects(F fn) {
    try {
        fn();
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("Expected invalid argument");
}

void decisions() {
    // Endpoint losses are (1,9), (4,4) and (7.2,.8). At .5 the last two tie.
    const std::vector<RegimeLoss> menu{{0, 10}, {4, 4}, {8, 0}};
    const auto d = select_mix(menu, {84, 228, 84}, .1, .9);
    check(d.low == 0 && d.nominal == 2 && d.high == 2 && d.robust == 1, "Wrong selector");
    check(std::abs(d.worst_regret[1] - 3.2) < 1e-13, "Wrong regret");
    const auto tie = select_mix({{1, 1}, {1, 1}}, {84, 84}, .5, .5);
    check(tie.robust == 0 && tie.worst_regret[0] == 0, "Tie order");
    const double nan = std::numeric_limits<double>::quiet_NaN();
    rejects([&] { select_mix({}, {}, 0, 1); });
    rejects([&] { select_mix(menu, {84}, 0, 1); });
    rejects([&] { select_mix(menu, {84, 0, 84}, 0, 1); });
    rejects([&] { select_mix(menu, {84, 84, 84}, .9, .1); });
    for (double invalid : {-1., nan, std::numeric_limits<double>::infinity()}) {
        rejects([&] { select_mix({{invalid, 1}}, {84}, 0, 1); });
        rejects([&] { select_mix({{1, 1}}, {84}, invalid, 1); });
    }
    rejects([&] { select_mix({{1, 1}}, {84}, 0, 1.1); });
}

void weighted_fit() {
    auto oracle = analytic_oracle("torus", .06);
    const auto u = sample_queries(*oracle, 100, 30, 0, .03);
    const auto n = sample_queries(*oracle, 213, 31, 1, .03);
    PrecisionTree tree([&](Vec3 p) { return oracle->distance(p); }, u, 2);
    const auto losses = regime_losses(tree, u, n);
    for (double p : {0., .1, .5, .9, 1.}) {
        for (std::size_t i = 0; i < losses.size(); ++i) {
            tree.nodes[i].loss[2] = losses[i].mixture(p);
        }
        // Budget allows the root and at most one child to split. Enumerate all ten options.
        const auto cap = sizeof(PackedField) + 20 + 2 * 144;
        double minimum = std::numeric_limits<double>::infinity();
        for (int child = -2; child < 8; ++child) {
            PrecisionAllocation a;
            a.choice.resize(tree.nodes.size(), Encoding::q8);
            a.bytes = sizeof(PackedField) + 20;
            if (child >= -1) {
                a.choice[0] = Encoding::branch;
                a.bytes += 144;
            }
            if (child >= 0) {
                a.choice[tree.spatial.nodes[0].field.first_child + child] = Encoding::branch;
                a.bytes += 144;
            }
            const PackedField field(tree, a);
            auto mean = [&](const Samples& samples) {
                double sum = 0;
                for (auto s : samples) {
                    sum += std::abs(field.query(s.point) - s.distance);
                }
                return sum / samples.size();
            };
            minimum = std::min(minimum, (1 - p) * mean(u) + p * mean(n));
        }
        const auto a = PrecisionDP(tree, cap, Encoding::q8).allocate(cap);
        check(std::abs(minimum - a.loss) < 1e-12, "Weighted DP differs from enumeration");
    }
    rejects([&] { regime_losses(tree, u, {}); });
}
} // namespace

int main() {
    try {
        decisions();
        weighted_fit();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
