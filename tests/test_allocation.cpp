#include "sdf/allocation.hpp"
#include <iostream>
#include <limits>
#include <random>

using namespace sdf;

namespace {
int checks = 0;

void check(bool c, const char* message) {
    ++checks;
    if (!c) {
        throw std::runtime_error(message);
    }
}

void close(double a, double b, const char* message) {
    check(std::abs(a - b) < 1e-10, message);
}

template <class F> void rejects(F f) {
    bool caught = false;
    try {
        f();
    } catch (const std::exception&) {
        caught = true;
    }
    check(caught, "Expected rejection");
}

void exhaustive() {
    auto oracle = analytic_oracle("torus", 0.04);
    auto samples = sample_queries(*oracle, 500, 63, 0.5, 0.02);
    CandidateTree tree([&](Vec3 p) { return oracle->distance(p); }, samples, 2);
    std::mt19937_64 rng(879);
    // Independently enumerate all 257 valid prunings of a depth-two octree.
    // Random costs cover nonmonotone losses, ties, and unused budget.
    for (int trial = 0; trial < 30; ++trial) {
        if (trial) {
            for (auto& node : tree.nodes) {
                node.loss = double(rng() % 31);
            }
        }
        for (std::size_t cap = 0; cap <= 12; ++cap) {
            double optimum = tree.nodes[0].loss;
            for (unsigned mask = 0; mask < 256; ++mask) {
                std::size_t splits = 1;
                double loss = 0;
                for (unsigned c = 0; c < 8; ++c) {
                    const auto v = tree.nodes[0].field.first_child + c;
                    if (mask & (1u << c)) {
                        ++splits;
                        for (unsigned j = 0; j < 8; ++j) {
                            loss += tree.nodes[tree.nodes[v].field.first_child + j].loss;
                        }
                    } else {
                        loss += tree.nodes[v].loss;
                    }
                }
                if (splits <= cap) {
                    optimum = std::min(optimum, loss);
                }
            }
            const auto bytes = AllocatedField::budget_for_splits(cap) + 17;
            const auto exact = exact_allocate(tree, bytes);
            close(exact.loss, optimum, "DP differs from exhaustive enumeration");
            check(AllocatedField(tree, exact).bytes() <= bytes, "Exact cap exceeded");
            for (auto h : {1u, 2u, 4u}) {
                const auto a = lookahead_allocate(tree, bytes, h);
                check(a.loss + 1e-10 >= optimum, "Heuristic below optimum");
                check(AllocatedField(tree, a).bytes() <= bytes, "Heuristic cap exceeded");
                check(a.loss <= tree.nodes[0].loss + 1e-10, "Lost best prefix");
            }
        }
    }
}

void unlock() {
    CandidateTree t([](Vec3) { return 0.; }, {{{0, 0, 0}, 0}}, 3);
    for (auto& n : t.nodes) {
        n.loss = 0;
    }
    t.nodes[0].loss = 100;
    const auto a = t.nodes[0].field.first_child, b = a + 1, deep = t.nodes[a].field.first_child;
    t.nodes[a].loss = 10;
    t.nodes[b].loss = 9;
    t.nodes[deep].loss = 11;
    t.nodes[t.nodes[b].field.first_child].loss = 5;
    t.nodes[t.nodes[t.nodes[b].field.first_child].field.first_child].loss = 5;
    const auto cap = AllocatedField::budget_for_splits(3);
    close(exact_allocate(t, cap).loss, 9, "Unlock exact loss");
    close(lookahead_allocate(t, cap, 1).loss, 15, "Greedy trap");
    close(lookahead_allocate(t, cap, 2).loss, 9, "Two-split lookahead crosses negative split");
}

void real_tree() {
    auto oracle = analytic_oracle("thin_box", 0.037);
    auto s = sample_queries(*oracle, 1024, 82, 0.5, 0.018);
    std::size_t calls = 0;
    CandidateTree t(
        [&](Vec3 p) {
            ++calls;
            return oracle->distance(p);
        },
        s, 3);
    check(t.nodes.size() == 585 && calls == 4680 && t.oracle_calls == calls,
          "Candidate accounting");
    for (auto k : {0u, 1u, 7u, 19u, 73u, 100u}) {
        const auto cap = AllocatedField::budget_for_splits(k);
        for (auto a : {exact_allocate(t, cap), lookahead_allocate(t, cap, 1, false),
                       lookahead_allocate(t, cap, 4)}) {
            AllocatedField f(t, a);
            double loss = 0;
            for (const auto& sample : s) {
                const double e = (f.query(sample.point) - sample.distance) / 2;
                loss += e * e;
            }
            close(a.loss, loss, "Reconstructed field SSE differs");
            check(f.bytes() == AllocatedField::budget_for_splits(a.splits),
                  "Storage differs from recurrence");
            for (unsigned c = 0; c < 8; ++c) {
                check(std::isfinite(f.query(Box{}.corner(c))), "Boundary query");
            }
            rejects([&] { f.query({2, 0, 0}); });
        }
    }
    check(calls == 4680, "Allocation queried oracle");
    rejects([&] { exact_allocate(t, 1); });
    rejects([&] { lookahead_allocate(t, 1000, 0); });
    rejects([&] { CandidateTree bad([](Vec3) { return 0.; }, {}, 2); });
    rejects([&] { CandidateTree bad([](Vec3) { return 0.; }, s, 6); });
    rejects([&] {
        CandidateTree bad([](Vec3) { return std::numeric_limits<double>::infinity(); }, s, 1);
    });
    CandidateTree leaf([](Vec3 p) { return p.x; }, {{{0, 0, 0}, 0}}, 0);
    close(exact_allocate(leaf, 10000).loss, 0, "Depth-zero tree");
}

void deduplicated_corners() {
    auto oracle = analytic_oracle("torus", 0.04);
    auto samples = sample_queries(*oracle, 1024, 91, 0.5, 0.02);
    for (unsigned depth : {0u, 1u, 3u, 5u}) {
        std::size_t legacy_phys = 0, dedup_phys = 0;
        const CandidateTree legacy(
            [&](Vec3 p) {
                ++legacy_phys;
                return oracle->distance(p);
            },
            samples, depth, Box{}, CornerEvaluation::legacy);
        const CandidateTree dedup(
            [&](Vec3 p) {
                ++dedup_phys;
                return oracle->distance(p);
            },
            samples, depth, Box{}, CornerEvaluation::deduplicated);
        const std::size_t side = (std::size_t(1) << depth) + 1;
        const std::size_t expected_unique = side * side * side;
        check(legacy.nodes.size() == dedup.nodes.size(), "Deduplicated node count mismatch");
        check(legacy.oracle_calls == 8 * legacy.nodes.size() &&
                  legacy.physical_oracle_calls == legacy.oracle_calls &&
                  legacy_phys == legacy.oracle_calls,
              "Legacy counter mismatch");
        check(dedup.oracle_calls == 8 * dedup.nodes.size() &&
                  dedup.physical_oracle_calls == expected_unique && dedup_phys == expected_unique,
              "Deduplicated counter mismatch");
        for (std::size_t v = 0; v < legacy.nodes.size(); ++v) {
            check(legacy.nodes[v].field.values == dedup.nodes[v].field.values &&
                      legacy.nodes[v].field.first_child == dedup.nodes[v].field.first_child &&
                      legacy.nodes[v].loss == dedup.nodes[v].loss,
                  "Deduplicated tree differs from legacy on standard domain");
        }
    }

    // Non-default, non-dyadic box: deterministic positions, exact unique count, valid queries.
    const Box custom{{1.0 / 3.0, -0.7, 0.2}, {10.0, 0.5, 1.9}};
    const Distance affine = [](Vec3 p) { return 0.25 * p.x - 0.5 * p.y + 0.125 * p.z + 0.3; };
    Samples custom_samples;
    for (int i = 0; i < 64; ++i) {
        const Vec3 t{(i % 4 + 0.25) / 4.0, ((i / 4) % 4 + 0.5) / 4.0, (i / 16 + 0.75) / 4.0};
        const Vec3 p = custom.point(t);
        custom_samples.push_back({p, affine(p)});
    }
    std::vector<Vec3> first_order, second_order;
    const CandidateTree a(
        [&](Vec3 p) {
            first_order.push_back(p);
            return affine(p);
        },
        custom_samples, 3, custom, CornerEvaluation::deduplicated);
    const CandidateTree b(
        [&](Vec3 p) {
            second_order.push_back(p);
            return affine(p);
        },
        custom_samples, 3, custom, CornerEvaluation::deduplicated);
    check(first_order.size() == 729 && first_order.size() == second_order.size(),
          "Non-default box unique count");
    for (std::size_t i = 0; i < first_order.size(); ++i) {
        check(first_order[i].x == second_order[i].x && first_order[i].y == second_order[i].y &&
                  first_order[i].z == second_order[i].z,
              "Non-default box corner order not deterministic");
    }
    const AllocatedField field(a, exact_allocate(a, AllocatedField::budget_for_splits(4)));
    for (const auto& s : custom_samples) {
        check(std::abs(field.query(s.point) - s.distance) < 1e-6, "Non-default box query error");
    }

    // Reconstructing hi as lo + (hi - lo) can round across the zero set.
    const Box rounded{{-1., -1., -1.}, {0.1, 1., 1.}};
    const Distance plane = [](Vec3 p) { return p.x - 0.1; };
    const Samples origin{{{0., 0., 0.}, -0.1}};
    const CandidateTree original(plane, origin, 2, rounded);
    const CandidateTree cached(plane, origin, 2, rounded, CornerEvaluation::deduplicated);
    for (std::size_t i = 0; i < original.nodes.size(); ++i) {
        check(original.nodes[i].field.values == cached.nodes[i].field.values,
              "Rounding at a custom box face changed the distance");
    }
    check(cached.physical_oracle_calls == original.oracle_calls, "Fallback count mismatch");

    // Guards in deduplicated mode.
    rejects([&] {
        CandidateTree bad([](Vec3) { return 0.; }, {}, 2, Box{}, CornerEvaluation::deduplicated);
    });
    rejects([&] {
        CandidateTree bad([](Vec3) { return 0.; }, samples, 6, Box{},
                          CornerEvaluation::deduplicated);
    });
    rejects([&] {
        CandidateTree bad([](Vec3) { return 0.; }, samples, 2, Box{},
                          static_cast<CornerEvaluation>(2));
    });
    rejects([&] {
        std::size_t seen = 0;
        CandidateTree bad(
            [&](Vec3) { return ++seen == 13 ? std::numeric_limits<double>::quiet_NaN() : 0.0; },
            samples, 2, Box{}, CornerEvaluation::deduplicated);
    });
    rejects([&] {
        CandidateTree bad([](Vec3) { return double(std::numeric_limits<float>::max()) * 2.0; },
                          samples, 1, Box{}, CornerEvaluation::deduplicated);
    });
    rejects([&] {
        CandidateTree bad([](Vec3) { return 0.; }, {{{2, 0, 0}, 0}}, 1, Box{},
                          CornerEvaluation::deduplicated);
    });
}
} // namespace

int main() {
    try {
        exhaustive();
        unlock();
        real_tree();
        deduplicated_corners();
        std::cout << checks << " allocation checks passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
