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
        const auto diag = analyze_tree_gains(tree);
        const auto hull = compute_convex_hull(tree);
        check(diag.internal_nodes == 9 && hull.internal_nodes == 9, "Depth-2 internal node count");
        for (std::size_t i = 0; i < hull.blocks.size(); ++i) {
            check(hull.blocks[i].average_gain > 0.0, "Hull block must have positive average gain");
            if (i > 0) {
                check(hull.blocks[i].average_gain <= hull.blocks[i - 1].average_gain + 1e-12,
                      "Hull block averages must be non-increasing");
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

            const double lb = hull.lower_bound(cap);
            close(lb, hull.lower_bound_bytes(tree, bytes), "Byte lower bound mismatch");
            check(lb <= optimum + 1e-12, "Lagrangian lower bound exceeded exact optimum");
            if (hull.is_exact_breakpoint(cap)) {
                check(std::abs(lb - optimum) < 1e-11, "Breakpoint lower bound not exact");
            }
            check(optimum - lb <= hull.integrality_gap_bound(cap) + 1e-11,
                  "Integrality gap bound violated");

            const auto gittins = gittins_allocate(tree, bytes);
            check(gittins.loss + 1e-10 >= optimum, "Gittins below optimum");
            check(gittins.loss <= lb + hull.integrality_gap_bound(cap) + 1e-10,
                  "Gittins exceeded integrality gap bound");
            check(AllocatedField(tree, gittins).bytes() <= bytes, "Gittins cap exceeded");
            if (hull.is_exact_breakpoint(cap)) {
                close(gittins.loss, optimum, "Gittins not exact at hull breakpoint");
            }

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

    const auto diag = analyze_tree_gains(t);
    check(!diag.is_monotone_nonincreasing, "Unlock tree must not be monotone");
    check(diag.negative_gain_nodes >= 1 && diag.increasing_gain_edges >= 1,
          "Unlock diagnostics missed negative/increasing gains");
    check(diag.max_upward_jump > 10.0 && diag.max_ancestor_deficit > 10.0,
          "Unlock jump/deficit diagnostics mismatch");

    const auto hull = compute_convex_hull(t);
    check(hull.max_block_size >= 2, "Unlock condensation must form supernode block");
    check(hull.is_exact_breakpoint(3), "Unlock k=3 must be an exact hull breakpoint");
    close(hull.lower_bound(3), 9.0, "Unlock Lagrangian bound at k=3");
    close(gittins_allocate(t, cap).loss, 9.0, "Gittins allocator must escape unlock trap");
    close(gittins_allocate(t, AllocatedField::budget_for_splits(2)).loss, 15.0,
          "Gittins allocator at k=2");
}

void malformed_trees() {
    const CandidateTree tree([](Vec3) { return 0.; }, {{{0, 0, 0}, 0}}, 2);
    const auto cap = AllocatedField::budget_for_splits(3);
    auto invalid = [&](auto mutate) {
        auto bad = tree;
        mutate(bad.nodes);
        rejects([&] { analyze_tree_gains(bad); });
        rejects([&] { compute_convex_hull(bad); });
        rejects([&] { gittins_allocate(bad, cap); });
        rejects([&] { exact_allocate(bad, cap); });
        rejects([&] { lookahead_allocate(bad, cap); });
    };
    invalid([](auto& nodes) { nodes[1].field.first_child = 1; });
    invalid([](auto& nodes) { nodes[2].field.first_child = 1; });
    invalid([](auto& nodes) { nodes[2].field.first_child = nodes[1].field.first_child + 1; });
    invalid([](auto& nodes) { nodes[2].field.first_child = 0; });
    invalid([](auto& nodes) { nodes.pop_back(); });
    invalid([](auto& nodes) { nodes.back().loss = std::numeric_limits<double>::quiet_NaN(); });
    invalid(
        [](auto& nodes) { nodes[1].loss = nodes[2].loss = std::numeric_limits<double>::max(); });
}

void convex_hull_and_adversarial() {
    // 1. Depth-3 and depth-4 randomized non-monotone / negative-gain trees.
    std::mt19937_64 rng(20261225ULL);
    for (unsigned depth : {3u, 4u}) {
        CandidateTree tree([](Vec3) { return 0.; }, {{{0, 0, 0}, 0}}, depth);
        const int trials = depth == 3 ? 10 : 3;
        const std::vector<std::size_t> budgets =
            depth == 3 ? std::vector<std::size_t>{0, 1, 2, 3, 4, 5, 7, 10, 15, 22}
                       : std::vector<std::size_t>{0, 1, 3, 6, 12, 20};
        for (int trial = 0; trial < trials; ++trial) {
            for (auto& node : tree.nodes) {
                node.loss = 0.0;
            }
            // Populate sparse random non-monotone subtree losses with deliberate traps.
            for (std::size_t v = 0; v < tree.nodes.size(); ++v) {
                if ((rng() % (depth == 3 ? 4 : 16)) == 0 || v < 9) {
                    tree.nodes[v].loss = double(rng() % 50);
                }
            }
            const auto hull = compute_convex_hull(tree);
            for (std::size_t k : budgets) {
                const auto bytes = AllocatedField::budget_for_splits(k);
                const auto exact = exact_allocate(tree, bytes);
                const auto gittins = gittins_allocate(tree, bytes);
                const double lb = hull.lower_bound(k);
                check(lb <= exact.loss + 1e-10 * (1.0 + std::abs(exact.loss)),
                      "Deep tree lower bound exceeded exact loss");
                if (hull.is_exact_breakpoint(k)) {
                    check(std::abs(lb - exact.loss) < 1e-10 * (1.0 + std::abs(exact.loss)),
                          "Deep tree breakpoint bound mismatch");
                    check(std::abs(gittins.loss - exact.loss) <
                              1e-10 * (1.0 + std::abs(exact.loss)),
                          "Deep tree Gittins breakpoint mismatch");
                }
                check(exact.loss - lb <=
                          hull.integrality_gap_bound(k) + 1e-10 * (1.0 + std::abs(exact.loss)),
                      "Deep tree integrality bound violated");
                check(gittins.loss + 1e-10 >= exact.loss, "Deep tree Gittins below optimum");
                check(gittins.loss <=
                          lb + hull.integrality_gap_bound(k) + 1e-10 * (1.0 + std::abs(exact.loss)),
                      "Deep tree Gittins exceeded integrality bound");
                check(AllocatedField(tree, gittins).bytes() <= bytes, "Deep tree Gittins cap");
            }
            // Also verify exactness at every actual hull breakpoint up to 24 splits.
            for (const auto& blk : hull.blocks) {
                if (blk.cumulative_splits > 24) {
                    break;
                }
                const auto bytes = AllocatedField::budget_for_splits(blk.cumulative_splits);
                const auto exact = exact_allocate(tree, bytes);
                check(std::abs(blk.cumulative_loss - exact.loss) <
                          1e-10 * (1.0 + std::abs(exact.loss)),
                      "Hull breakpoint cumulative loss differs from exact DP");
            }
        }
    }

    // 2. Monotone-gain sufficiency: g(v) <= g(parent(v)) guarantees greedy == exact == LB.
    {
        CandidateTree mono([](Vec3) { return 0.; }, {{{0, 0, 0}, 0}}, 3);
        // Build node losses bottom-up from non-increasing gains (including exact ties).
        std::vector<double> desired_gain(mono.nodes.size(), 0.0);
        std::function<void(std::uint32_t, double)> assign = [&](std::uint32_t v, double bound) {
            const auto first = mono.nodes[v].field.first_child;
            if (!first) {
                mono.nodes[v].loss = 1.0;
                return;
            }
            // Use exact integer gains (including exact ties) so g(v) = L(v) - sum L(c) is exact.
            const double g =
                (v > 0 && (v % 5 == 0)) ? bound : std::floor(bound * (0.2 + 0.7 * (v % 7) / 6.0));
            desired_gain[v] = g;
            double child_sum = 0.0;
            for (unsigned c = 0; c < 8; ++c) {
                assign(first + c, g);
                child_sum += mono.nodes[first + c].loss;
            }
            mono.nodes[v].loss = child_sum + g;
        };
        assign(0, 100.0);
        const auto diag = analyze_tree_gains(mono);
        check(diag.is_monotone_nonincreasing, "Monotone tree failed monotonicity check");
        check(diag.increasing_gain_edges == 0 && diag.max_upward_jump == 0.0 &&
                  diag.max_ancestor_deficit == 0.0,
              "Monotone tree reported positive upward defect");
        const auto hull = compute_convex_hull(mono);
        check(hull.max_block_size == 1, "Monotone tree must have unit condensed blocks");
        for (std::size_t k : {0u, 1u, 3u, 7u, 15u, 25u}) {
            const auto bytes = AllocatedField::budget_for_splits(k);
            const auto exact = exact_allocate(mono, bytes);
            const auto greedy = lookahead_allocate(mono, bytes, 1, true);
            const auto gittins = gittins_allocate(mono, bytes);
            check(hull.is_exact_breakpoint(k), "Every k is a breakpoint on monotone tree");
            close(greedy.loss, exact.loss, "Greedy suboptimal on monotone tree");
            close(gittins.loss, exact.loss, "Gittins suboptimal on monotone tree");
            close(hull.lower_bound(k), exact.loss, "Lower bound not tight on monotone tree");
        }
    }

    // 3. Adversarial horizon construction (Theorem 4): for any depth d >= 3, fools every
    // lookahead horizon 1 <= h <= d - 1 at budget K = d, while Gittins is exact.
    for (unsigned d : {3u, 4u}) {
        CandidateTree adv([](Vec3) { return 0.; }, {{{0, 0, 0}, 0}}, d);
        for (auto& n : adv.nodes) {
            n.loss = 0.0;
        }
        constexpr double big_m = 1000.0;
        constexpr double eps = 0.5;
        constexpr double eta = 0.1;
        adv.nodes[0].loss = big_m + 2.0 - eta;
        std::uint32_t cur = adv.nodes[0].field.first_child;
        const std::uint32_t decoy = cur + 1;
        for (unsigned level = 1; level < d; ++level) {
            adv.nodes[cur].loss = big_m + 1.0;
            cur = adv.nodes[cur].field.first_child;
        }
        adv.nodes[cur].loss = 0.0;
        adv.nodes[decoy].loss = 1.0;
        for (auto child = adv.nodes[decoy].field.first_child; child;
             child = adv.nodes[child].field.first_child) {
            adv.nodes[child].loss = 1.0 - eps;
        }

        const auto cap = AllocatedField::budget_for_splits(d);
        const auto exact = exact_allocate(adv, cap);
        const auto gittins = gittins_allocate(adv, cap);
        const auto hull = compute_convex_hull(adv);
        close(exact.loss, 1.0, "Adversarial exact loss");
        close(gittins.loss, 1.0, "Adversarial Gittins loss");
        close(hull.lower_bound(d), 1.0, "Adversarial hull lower bound");
        check(hull.is_exact_breakpoint(d), "Adversarial K=d must be exact breakpoint");
        for (unsigned h = 1; h < d; ++h) {
            const auto la = lookahead_allocate(adv, cap, h, true);
            close(la.loss, big_m + 2.0 - eps, "Adversarial lookahead loss");
        }
    }

    // 4. Sharp integrality gap construction: chain of b-1 zero-gain nodes + M at leaf.
    {
        CandidateTree sharp([](Vec3) { return 0.; }, {{{0, 0, 0}, 0}}, 3);
        for (auto& n : sharp.nodes) {
            n.loss = 0.0;
        }
        const std::uint32_t c1 = sharp.nodes[0].field.first_child;
        const std::uint32_t c2 = sharp.nodes[c1].field.first_child;
        sharp.nodes[0].loss = 90.0;
        sharp.nodes[c1].loss = 90.0;
        sharp.nodes[c2].loss = 90.0;
        const auto hull = compute_convex_hull(sharp);
        check(hull.blocks.size() == 1 && hull.blocks[0].size == 3, "Sharp chain single block");
        close(hull.lower_bound(2), 30.0, "Sharp chain lower bound at k=2");
        close(hull.integrality_gap_bound(2), 60.0, "Sharp chain integrality gap bound");
        close(exact_allocate(sharp, AllocatedField::budget_for_splits(2)).loss, 90.0,
              "Sharp chain exact loss at k=2 achieves integrality bound with equality");
    }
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
    const auto diag = analyze_tree_gains(t);
    const auto hull = compute_convex_hull(t);
    check(diag.internal_nodes == 73 && hull.internal_nodes == 73, "Depth-3 internal count");
    for (auto k : {0u, 1u, 7u, 19u, 73u, 100u}) {
        const auto cap = AllocatedField::budget_for_splits(k);
        const auto exact = exact_allocate(t, cap);
        check(hull.lower_bound(k) <= exact.loss + 1e-11, "Real tree lower bound exceeded exact");
        for (auto a : {exact, gittins_allocate(t, cap), lookahead_allocate(t, cap, 1, false),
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
    check(calls == 4680, "Allocation or bound computation queried oracle");
    rejects([&] { exact_allocate(t, 1); });
    rejects([&] { gittins_allocate(t, 1); });
    rejects([&] { hull.lower_bound_bytes(t, 1); });
    rejects([&] { analyze_tree_gains(t, -1.0); });
    rejects([&] { analyze_tree_gains(t, std::numeric_limits<double>::quiet_NaN()); });
    rejects([&] { lookahead_allocate(t, 1000, 0); });
    rejects([&] { CandidateTree bad([](Vec3) { return 0.; }, {}, 2); });
    rejects([&] { CandidateTree bad([](Vec3) { return 0.; }, s, 6); });
    rejects([&] {
        CandidateTree bad([](Vec3) { return std::numeric_limits<double>::infinity(); }, s, 1);
    });
    CandidateTree leaf([](Vec3 p) { return p.x; }, {{{0, 0, 0}, 0}}, 0);
    close(exact_allocate(leaf, 10000).loss, 0, "Depth-zero tree");
    const auto leaf_diag = analyze_tree_gains(leaf);
    const auto leaf_hull = compute_convex_hull(leaf);
    check(leaf_diag.internal_nodes == 0 && leaf_diag.is_monotone_nonincreasing,
          "Depth-zero diagnostics");
    check(leaf_hull.blocks.empty() && leaf_hull.is_exact_breakpoint(0) &&
              leaf_hull.is_exact_breakpoint(5),
          "Depth-zero convex hull");
    close(leaf_hull.lower_bound(5), 0.0, "Depth-zero lower bound");
    close(gittins_allocate(leaf, 10000).loss, 0.0, "Depth-zero Gittins allocation");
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
        malformed_trees();
        convex_hull_and_adversarial();
        real_tree();
        deduplicated_corners();
        std::cout << checks << " allocation checks passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
