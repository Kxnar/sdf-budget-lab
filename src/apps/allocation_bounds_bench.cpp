#include "benchmark_io.hpp"
#include "sdf/allocation.hpp"
#include "sdf/metrics.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {
using namespace sdf;
namespace fs = std::filesystem;
using namespace sdf::bench;

class TranslatedOracle final : public Oracle {
    std::unique_ptr<Oracle> base_;
    Vec3 shift_;

  public:
    TranslatedOracle(const std::string& shape, double feature, Vec3 shift)
        : base_(analytic_oracle(shape, feature)), shift_(shift) {}

    double distance(Vec3 p) const override {
        return base_->distance(p - shift_);
    }

    Vec3 surface(std::mt19937_64& rng) const override {
        return base_->surface(rng) + shift_;
    }

    std::string name() const override {
        return base_->name();
    }
};

enum class LossKind { sse, sse_sign, wrong_sign, cvar_excess };

std::string loss_name(LossKind kind) {
    switch (kind) {
    case LossKind::sse:
        return "sse";
    case LossKind::sse_sign:
        return "sse_sign";
    case LossKind::wrong_sign:
        return "wrong_sign";
    case LossKind::cvar_excess:
        return "cvar_excess";
    }
    throw std::invalid_argument("Unknown loss kind");
}

struct NodeSampleErrors {
    double sse{};
    double wrong_sign{};
    double excess{};
};

// Precompute per-node additive objectives on the exact same routed samples as CandidateTree.
std::vector<NodeSampleErrors> compute_node_objectives(const CandidateTree& tree,
                                                      const Samples& samples, double threshold) {
    std::vector<NodeSampleErrors> stats(tree.nodes.size());
    const double inv_scale = 1.0 / tree.domain.scale();
    for (const auto& s : samples) {
        std::size_t v = 0;
        Box b = tree.domain;
        for (;;) {
            const double pred = interpolate(tree.nodes[v].field.values, b, s.point);
            const double abs_err = std::abs(pred - s.distance);
            const double scaled = abs_err * inv_scale;
            stats[v].sse += scaled * scaled;
            if (std::abs(s.distance) > 2e-9 && (s.distance < 0 ? pred >= 0 : pred <= 0)) {
                stats[v].wrong_sign += 1.0;
            }
            if (abs_err > threshold) {
                stats[v].excess += abs_err - threshold;
            }
            const auto first = tree.nodes[v].field.first_child;
            if (!first) {
                break;
            }
            const unsigned c = b.octant(s.point);
            v = first + c;
            b = b.child(c);
        }
    }
    return stats;
}

void apply_objective(CandidateTree& tree, const std::vector<NodeSampleErrors>& stats,
                     LossKind kind) {
    for (std::size_t v = 0; v < tree.nodes.size(); ++v) {
        switch (kind) {
        case LossKind::sse:
            tree.nodes[v].loss = stats[v].sse;
            break;
        case LossKind::sse_sign:
            tree.nodes[v].loss = stats[v].sse + 0.0025 * stats[v].wrong_sign;
            break;
        case LossKind::wrong_sign:
            tree.nodes[v].loss = stats[v].wrong_sign;
            break;
        case LossKind::cvar_excess:
            tree.nodes[v].loss = stats[v].excess;
            break;
        }
    }
}

struct StressCase {
    std::string id;
    std::string shape;
    double feature;
    Vec3 shift;
    unsigned depth;
    std::string sampling;
    double surface_fraction;
    std::uint64_t seed;
};

std::vector<StressCase> build_stress_cases() {
    // Strictly development and synthetic geometric stress shapes (never held-out allocation-v1).
    std::vector<StressCase> cases;
    const Vec3 zero{0.0, 0.0, 0.0};
    const Vec3 off_center{0.19, -0.23, 0.17};
    const Vec3 deep_corner{0.31, -0.29, 0.27};

    // 1. Thin-feature sweep at depth 4 across shapes, shifts, and sampling pools.
    for (const std::string& shape : {"torus", "thin_box", "double_sphere"}) {
        for (double feature : {0.008, 0.012, 0.02, 0.04}) {
            for (int shift_mode = 0; shift_mode < 2; ++shift_mode) {
                const Vec3 shift = shift_mode == 0 ? zero : off_center;
                const std::string s_tag = shift_mode == 0 ? "centered" : "shifted";
                const std::string f_tag = std::to_string(int(std::round(feature * 1000)));
                cases.push_back({shape + "_f" + f_tag + "_" + s_tag + "_d4_mixed", shape, feature,
                                 shift, 4, "mixed", 0.5, 0});
                if (feature <= 0.012) {
                    cases.push_back({shape + "_f" + f_tag + "_" + s_tag + "_d4_uniform", shape,
                                     feature, shift, 4, "uniform", 0.0, 0});
                    cases.push_back({shape + "_f" + f_tag + "_" + s_tag + "_d4_near80", shape,
                                     feature, shift, 4, "near80", 0.8, 0});
                }
            }
        }
    }

    // 2. Deep-corner shifted thin features at depth 4 and depth 5.
    for (const std::string& shape : {"torus", "thin_box", "double_sphere"}) {
        cases.push_back(
            {shape + "_f8_corner_d4_near80", shape, 0.008, deep_corner, 4, "near80", 0.8, 1});
        cases.push_back(
            {shape + "_f8_corner_d5_mixed", shape, 0.008, deep_corner, 5, "mixed", 0.5, 0});
        cases.push_back(
            {shape + "_f12_shifted_d5_mixed", shape, 0.012, off_center, 5, "mixed", 0.5, 0});
    }
    return cases;
}

double relative_gap(double gap, double opt) {
    return opt > 1e-12 ? gap / opt : 0.0;
}

void run_stress(const fs::path& out_dir) {
    if (fs::exists(out_dir)) {
        throw std::invalid_argument("Output directory must not exist");
    }
    fs::create_directories(out_dir);

    auto summary_out = output(out_dir / "stress_cases.csv");
    summary_out
        << "case_id,shape,feature,shifted,depth,sampling,objective,seed,budget,split_cap,"
           "internal_nodes,negative_gain_nodes,increasing_gain_edges,max_upward_jump,"
           "max_ancestor_deficit,total_positive_upward_defect,is_monotone,hull_blocks,"
           "max_block_size,hull_merges,is_exact_breakpoint,lagrangian_lb,integrality_gap_bound,"
           "exact_loss,exact_splits,greedy_best_loss,greedy_spend_loss,lookahead_2_loss,"
           "lookahead_4_loss,lookahead_8_loss,gittins_loss,gittins_splits,greedy_gap,"
           "greedy_rel_gap,gittins_gap,lb_gap,greedy_cert_gap,lookahead_2_gap,lookahead_4_gap,"
           "lookahead_8_gap\n";

    const auto cases = build_stress_cases();
    const std::vector<LossKind> objectives = {LossKind::sse, LossKind::sse_sign,
                                              LossKind::wrong_sign, LossKind::cvar_excess};

    for (const auto& c : cases) {
        TranslatedOracle oracle(c.shape, c.feature, c.shift);
        const Samples fit = sample_queries(oracle, 4096, c.seed, c.surface_fraction, c.feature / 2);
        CandidateTree tree([&](Vec3 p) { return oracle.distance(p); }, fit, c.depth, Box{},
                           CornerEvaluation::deduplicated);
        const auto node_stats = compute_node_objectives(tree, fit, c.feature);
        const bool is_shifted = norm(c.shift) > 0.0;
        const std::vector<std::size_t> budgets =
            c.depth == 4 ? std::vector<std::size_t>{2048, 4096, 8192, 16384, 32768}
                         : std::vector<std::size_t>{4096, 8192, 16384, 32768};

        for (LossKind obj : objectives) {
            apply_objective(tree, node_stats, obj);
            const auto diag = analyze_tree_gains(tree);
            const auto hull = compute_convex_hull(tree);

            for (std::size_t budget : budgets) {
                const std::size_t cap = std::min((budget - AllocatedField::budget_for_splits(0)) /
                                                     (8 * sizeof(AdaptiveField::Node)),
                                                 diag.internal_nodes);
                const auto exact = exact_allocate(tree, budget);
                const auto greedy_best = lookahead_allocate(tree, budget, 1, true);
                const auto greedy_spend = lookahead_allocate(tree, budget, 1, false);
                const auto la2 = lookahead_allocate(tree, budget, 2, true);
                const auto la4 = lookahead_allocate(tree, budget, 4, true);
                const auto la8 = lookahead_allocate(tree, budget, 8, true);
                const auto gittins = gittins_allocate(tree, budget);

                const double lb = hull.lower_bound(cap);
                const double int_bound = hull.integrality_gap_bound(cap);
                const double greedy_gap = std::max(0.0, greedy_best.loss - exact.loss);
                const double gittins_gap = std::max(0.0, gittins.loss - exact.loss);
                const double lb_gap = std::max(0.0, exact.loss - lb);
                const double cert_gap = std::max(0.0, greedy_best.loss - lb);

                summary_out << c.id << ',' << c.shape << ',' << c.feature << ','
                            << (is_shifted ? 1 : 0) << ',' << c.depth << ',' << c.sampling << ','
                            << loss_name(obj) << ',' << c.seed << ',' << budget << ',' << cap << ','
                            << diag.internal_nodes << ',' << diag.negative_gain_nodes << ','
                            << diag.increasing_gain_edges << ',' << diag.max_upward_jump << ','
                            << diag.max_ancestor_deficit << ',' << diag.total_positive_upward_defect
                            << ',' << (diag.is_monotone_nonincreasing ? 1 : 0) << ','
                            << hull.blocks.size() << ',' << hull.max_block_size << ','
                            << hull.merges << ',' << (hull.is_exact_breakpoint(cap) ? 1 : 0) << ','
                            << lb << ',' << int_bound << ',' << exact.loss << ',' << exact.splits
                            << ',' << greedy_best.loss << ',' << greedy_spend.loss << ','
                            << la2.loss << ',' << la4.loss << ',' << la8.loss << ',' << gittins.loss
                            << ',' << gittins.splits << ',' << greedy_gap << ','
                            << relative_gap(greedy_gap, exact.loss) << ',' << gittins_gap << ','
                            << lb_gap << ',' << cert_gap << ','
                            << std::max(0.0, la2.loss - exact.loss) << ','
                            << std::max(0.0, la4.loss - exact.loss) << ','
                            << std::max(0.0, la8.loss - exact.loss) << '\n';
            }
        }
        summary_out.flush();
        std::cout << c.id << " complete\n";
    }
    output(out_dir / "COMPLETE") << "Stress study complete.\n";
}

void run_timing(const fs::path& out_dir, unsigned rounds) {
    if (fs::exists(out_dir)) {
        throw std::invalid_argument("Output directory must not exist");
    }
    fs::create_directories(out_dir);
    auto times_out = output(out_dir / "timing_raw.csv");
    times_out << "depth,nodes,internal_nodes,budget,split_cap,round,method,seconds,loss,splits,"
                 "dp_transitions,hull_merges\n";

    auto oracle = analytic_oracle("torus", 0.02);
    const Samples fit = sample_queries(*oracle, 4096, 0, 0.5, 0.01);
    const std::vector<std::size_t> budgets = {4096, 8192, 16384, 32768, 65536, 131072};
    const std::vector<std::string> methods = {"convex_hull", "gittins", "greedy_best", "exact_dp"};

    volatile double sink = 0.0;
    for (unsigned depth : {4u, 5u}) {
        const CandidateTree tree([&](Vec3 p) { return oracle->distance(p); }, fit, depth, Box{},
                                 CornerEvaluation::deduplicated);
        const std::size_t internal = (tree.nodes.size() - 1) / 8;

        // Warmup passes to stabilize CPU frequency and caches before timing.
        for (unsigned w = 0; w < 3; ++w) {
            const auto h = compute_convex_hull(tree);
            const auto g = gittins_allocate(tree, 32768);
            const auto gr = lookahead_allocate(tree, 32768, 1, true);
            const auto ex = exact_allocate(tree, 32768);
            sink = sink + h.lower_bound(113) + g.loss + gr.loss + ex.loss;
        }

        for (std::size_t budget : budgets) {
            const std::size_t cap = std::min((budget - AllocatedField::budget_for_splits(0)) /
                                                 (8 * sizeof(AdaptiveField::Node)),
                                             internal);
            for (unsigned round = 0; round < rounds; ++round) {
                for (std::size_t m_idx = 0; m_idx < methods.size(); ++m_idx) {
                    const std::size_t idx = (m_idx + round) % methods.size();
                    const std::string& method = methods[idx];
                    double sec = 0.0;
                    double loss = 0.0;
                    std::size_t splits = 0;
                    std::size_t transitions = 0;
                    std::size_t merges = 0;
                    if (method == "convex_hull") {
                        const auto t0 = Clock::now();
                        const auto h = compute_convex_hull(tree);
                        loss = h.lower_bound(cap);
                        sec = seconds(t0);
                        merges = h.merges;
                        splits = cap;
                    } else if (method == "gittins") {
                        const auto t0 = Clock::now();
                        const auto a = gittins_allocate(tree, budget);
                        sec = seconds(t0);
                        loss = a.loss;
                        splits = a.splits;
                        merges = a.transitions;
                    } else if (method == "greedy_best") {
                        const auto t0 = Clock::now();
                        const auto a = lookahead_allocate(tree, budget, 1, true);
                        sec = seconds(t0);
                        loss = a.loss;
                        splits = a.splits;
                        transitions = a.transitions;
                    } else {
                        const auto t0 = Clock::now();
                        const auto a = exact_allocate(tree, budget);
                        sec = seconds(t0);
                        loss = a.loss;
                        splits = a.splits;
                        transitions = a.transitions;
                    }
                    sink = sink + loss;
                    times_out << depth << ',' << tree.nodes.size() << ',' << internal << ','
                              << budget << ',' << cap << ',' << round << ',' << method << ',' << sec
                              << ',' << loss << ',' << splits << ',' << transitions << ',' << merges
                              << '\n';
                }
            }
            times_out.flush();
            std::cout << "timing depth=" << depth << " budget=" << budget << " complete\n";
        }
    }
    output(out_dir / "COMPLETE") << "Timing benchmark complete (sink=" << sink << ").\n";
}

CandidateTree load_candidate_csv(const fs::path& csv_path) {
    std::ifstream in(csv_path);
    if (!in) {
        throw std::runtime_error("Cannot open candidate CSV: " + csv_path.string());
    }
    std::string header;
    if (!std::getline(in, header)) {
        throw std::runtime_error("Empty candidate CSV");
    }
    std::vector<CandidateNode> loaded;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        std::size_t idx = 0;
        std::uint32_t first_child = 0;
        double loss = 0.0;
        if (!(row >> idx >> first_child >> loss) || idx != loaded.size()) {
            throw std::runtime_error("Invalid candidate CSV row");
        }
        CandidateNode node{};
        node.field.first_child = first_child;
        node.loss = loss;
        loaded.push_back(node);
    }
    if (loaded.empty()) {
        throw std::runtime_error("No nodes in candidate CSV");
    }
    // Determine tree depth from total node count.
    unsigned depth = 0;
    std::size_t count = 1;
    while (count < loaded.size() && depth < 5) {
        ++depth;
        count += std::size_t(1) << (3 * depth);
    }
    if (count != loaded.size()) {
        throw std::runtime_error("Candidate CSV node count does not match full octree");
    }
    CandidateTree tree([](Vec3) { return 0.0; }, {{{0.0, 0.0, 0.0}, 0.0}}, depth);
    for (std::size_t v = 0; v < loaded.size(); ++v) {
        if (tree.nodes[v].field.first_child != loaded[v].field.first_child) {
            throw std::runtime_error("Candidate CSV child layout mismatch");
        }
        tree.nodes[v].loss = loaded[v].loss;
    }
    return tree;
}

void run_audit_csv(const fs::path& csv_path, const std::vector<std::size_t>& budgets) {
    const CandidateTree tree = load_candidate_csv(csv_path);
    const auto diag = analyze_tree_gains(tree);
    const auto hull = compute_convex_hull(tree);
    std::cout << std::setprecision(17);
    std::cout << "budget,split_cap,internal_nodes,negative_gain_nodes,increasing_gain_edges,"
                 "max_upward_jump,max_ancestor_deficit,total_positive_upward_defect,is_monotone,"
                 "hull_blocks,max_block_size,hull_merges,is_exact_breakpoint,lagrangian_lb,"
                 "integrality_gap_bound,exact_loss,greedy_best_loss,gittins_loss\n";
    for (std::size_t budget : budgets) {
        const std::size_t cap = std::min((budget - AllocatedField::budget_for_splits(0)) /
                                             (8 * sizeof(AdaptiveField::Node)),
                                         diag.internal_nodes);
        const auto exact = exact_allocate(tree, budget);
        const auto greedy = lookahead_allocate(tree, budget, 1, true);
        const auto gittins = gittins_allocate(tree, budget);
        std::cout << budget << ',' << cap << ',' << diag.internal_nodes << ','
                  << diag.negative_gain_nodes << ',' << diag.increasing_gain_edges << ','
                  << diag.max_upward_jump << ',' << diag.max_ancestor_deficit << ','
                  << diag.total_positive_upward_defect << ','
                  << (diag.is_monotone_nonincreasing ? 1 : 0) << ',' << hull.blocks.size() << ','
                  << hull.max_block_size << ',' << hull.merges << ','
                  << (hull.is_exact_breakpoint(cap) ? 1 : 0) << ',' << hull.lower_bound(cap) << ','
                  << hull.integrality_gap_bound(cap) << ',' << exact.loss << ',' << greedy.loss
                  << ',' << gittins.loss << '\n';
    }
}

std::vector<std::size_t> parse_budgets(const std::string& text) {
    std::vector<std::size_t> out;
    std::stringstream ss(text);
    std::string token;
    while (std::getline(ss, token, ',')) {
        if (!token.empty()) {
            out.push_back(std::stoull(token));
        }
    }
    if (out.empty()) {
        throw std::invalid_argument("Empty budget list");
    }
    return out;
}
} // namespace

int main(int argc, char** argv) {
    try {
        std::string mode = "stress";
        std::string out;
        std::string csv_path;
        std::string budgets_str = "4096,8192,16384,32768";
        unsigned rounds = 7;

        for (int i = 1; i < argc; ++i) {
            const std::string key = argv[i];
            if (i + 1 == argc) {
                throw std::invalid_argument("Missing value for " + key);
            }
            const std::string value = argv[++i];
            if (key == "--mode") {
                mode = value;
            } else if (key == "--out") {
                out = value;
            } else if (key == "--csv") {
                csv_path = value;
            } else if (key == "--budgets") {
                budgets_str = value;
            } else if (key == "--rounds") {
                rounds = static_cast<unsigned>(std::stoul(value));
                if (rounds == 0 || rounds > 100) {
                    throw std::invalid_argument("Rounds must be in [1, 100]");
                }
            } else {
                throw std::invalid_argument("Unknown option: " + key);
            }
        }

        if (mode == "stress") {
            if (out.empty()) {
                throw std::invalid_argument("--mode stress requires --out NEW_DIR");
            }
            run_stress(fs::path(out));
        } else if (mode == "timing") {
            if (out.empty()) {
                throw std::invalid_argument("--mode timing requires --out NEW_DIR");
            }
            run_timing(fs::path(out), rounds);
        } else if (mode == "audit-csv") {
            if (csv_path.empty()) {
                throw std::invalid_argument("--mode audit-csv requires --csv PATH");
            }
            run_audit_csv(fs::path(csv_path), parse_budgets(budgets_str));
        } else {
            throw std::invalid_argument("Unknown mode: " + mode);
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
