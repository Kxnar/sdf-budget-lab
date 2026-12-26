#include "sdf/allocation.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <queue>
#include <utility>

namespace sdf {
namespace {
using Index = std::uint32_t;
constexpr double infinity = std::numeric_limits<double>::infinity();
constexpr Index invalid_index = std::numeric_limits<Index>::max();

struct State {
    double loss = infinity;
    std::array<std::size_t, 8> children{};
};

using Tables = std::vector<std::vector<State>>;

struct TreeStructure {
    std::vector<Index> parent;
    std::vector<double> gains;
    std::size_t internal_nodes{};
};

TreeStructure extract_structure(const CandidateTree& t) {
    if (t.nodes.empty()) {
        throw std::invalid_argument("Empty candidate tree");
    }
    const std::size_t n = t.nodes.size();
    if (n > invalid_index) {
        throw std::invalid_argument("Candidate indices exceed representation");
    }
    TreeStructure s;
    s.parent.assign(n, invalid_index);
    s.gains.assign(n, 0.0);
    for (std::size_t v = 0; v < n; ++v) {
        // All edges point forward, so every non-root must already have one parent.
        if (v && s.parent[v] == invalid_index) {
            throw std::invalid_argument("Disconnected candidate node");
        }
        if (!std::isfinite(t.nodes[v].loss)) {
            throw std::invalid_argument("Non-finite candidate loss");
        }
        const Index first = t.nodes[v].field.first_child;
        if (!first) {
            continue;
        }
        if (first <= v || first >= n || n - first < 8) {
            throw std::invalid_argument("Invalid candidate child index");
        }
        ++s.internal_nodes;
        double child_sum = 0.0;
        for (unsigned c = 0; c < 8; ++c) {
            if (s.parent[first + c] != invalid_index) {
                throw std::invalid_argument("Multiple candidate parents");
            }
            s.parent[first + c] = static_cast<Index>(v);
            child_sum += t.nodes[first + c].loss;
        }
        s.gains[v] = t.nodes[v].loss - child_sum;
        if (!std::isfinite(s.gains[v])) {
            throw std::invalid_argument("Non-finite candidate gain");
        }
    }
    return s;
}

ConvexHull compute_convex_hull_from_structure(const CandidateTree& t, const TreeStructure& s) {
    const std::size_t n = t.nodes.size();
    ConvexHull hull;
    hull.root_loss = t.nodes[0].loss;
    hull.internal_nodes = s.internal_nodes;
    if (s.internal_nodes == 0) {
        return hull;
    }

    std::vector<Index> dsu_parent(n);
    std::iota(dsu_parent.begin(), dsu_parent.end(), Index(0));
    std::vector<std::size_t> dsu_size(n, 1);
    std::vector<Index> block_top(n);
    std::iota(block_top.begin(), block_top.end(), Index(0));
    std::vector<double> block_sum = s.gains;
    std::vector<std::size_t> block_count(n, 1);
    std::vector<Index> block_head(n);
    std::iota(block_head.begin(), block_head.end(), Index(0));
    std::vector<Index> block_tail(n);
    std::iota(block_tail.begin(), block_tail.end(), Index(0));
    std::vector<Index> next_node(n, invalid_index);
    std::vector<std::uint32_t> block_version(n, 0);
    std::vector<unsigned char> active(n, 0);
    std::vector<unsigned char> selected(n, 0);

    auto find_rep = [&](Index x) {
        Index root = x;
        while (dsu_parent[root] != root) {
            root = dsu_parent[root];
        }
        while (dsu_parent[x] != root) {
            const Index next = dsu_parent[x];
            dsu_parent[x] = root;
            x = next;
        }
        return root;
    };

    struct HeapItem {
        double avg;
        Index rep;
        Index top;
        std::uint32_t version;
    };

    struct LowerPriority {
        bool operator()(const HeapItem& a, const HeapItem& b) const {
            if (a.avg != b.avg) {
                return a.avg < b.avg;
            }
            if (a.top != b.top) {
                return a.top > b.top;
            }
            return a.rep > b.rep;
        }
    };

    std::priority_queue<HeapItem, std::vector<HeapItem>, LowerPriority> heap;
    for (std::size_t v = 0; v < n; ++v) {
        if (t.nodes[v].field.first_child) {
            active[v] = 1;
            heap.push({s.gains[v], static_cast<Index>(v), static_cast<Index>(v), 0});
        }
    }

    std::size_t cum_splits = 0;
    double cum_gain = 0.0;
    while (!heap.empty()) {
        const HeapItem item = heap.top();
        heap.pop();
        if (!active[item.rep] || block_version[item.rep] != item.version) {
            continue;
        }
        ++hull.heap_pops;
        if (block_sum[item.rep] <= 0.0) {
            break;
        }
        const Index top_node = block_top[item.rep];
        if (top_node == 0 || selected[s.parent[top_node]]) {
            active[item.rep] = 0;
            HullBlock block;
            block.root = top_node;
            block.size = block_count[item.rep];
            block.nodes.reserve(block.size);
            for (Index u = block_head[item.rep]; u != invalid_index; u = next_node[u]) {
                block.nodes.push_back(u);
                selected[u] = 1;
            }
            block.gain = block_sum[item.rep];
            block.average_gain = block.gain / double(block.size);
            cum_splits += block.size;
            cum_gain += block.gain;
            block.cumulative_splits = cum_splits;
            block.cumulative_loss = hull.root_loss - cum_gain;
            if (!std::isfinite(block.cumulative_loss)) {
                throw std::overflow_error("Non-finite hull loss");
            }
            hull.max_block_size = std::max(hull.max_block_size, block.size);
            hull.blocks.push_back(std::move(block));
        } else {
            const Index c_rep = item.rep;
            const Index p_rep = find_rep(s.parent[top_node]);
            const Index p_top = block_top[p_rep];
            const double merged_sum = block_sum[p_rep] + block_sum[c_rep];
            if (!std::isfinite(merged_sum)) {
                throw std::overflow_error("Non-finite block gain");
            }
            const std::size_t merged_count = block_count[p_rep] + block_count[c_rep];
            const Index merged_head = block_head[p_rep];
            const Index merged_tail = block_tail[c_rep];
            next_node[block_tail[p_rep]] = block_head[c_rep];

            Index new_rep = p_rep;
            Index old_rep = c_rep;
            if (dsu_size[p_rep] < dsu_size[c_rep]) {
                new_rep = c_rep;
                old_rep = p_rep;
            }
            dsu_parent[old_rep] = new_rep;
            dsu_size[new_rep] += dsu_size[old_rep];
            active[old_rep] = 0;
            active[new_rep] = 1;
            block_top[new_rep] = p_top;
            block_sum[new_rep] = merged_sum;
            block_count[new_rep] = merged_count;
            block_head[new_rep] = merged_head;
            block_tail[new_rep] = merged_tail;
            const std::uint32_t ver = ++block_version[new_rep];
            ++hull.merges;
            heap.push({merged_sum / double(merged_count), new_rep, p_top, ver});
        }
    }
    return hull;
}

std::size_t capacity(const CandidateTree& t, std::size_t bytes) {
    if (t.nodes.empty() || bytes < AllocatedField::budget_for_splits(0)) {
        throw std::invalid_argument("Empty candidate or insufficient budget");
    }
    return std::min((bytes - AllocatedField::budget_for_splits(0)) /
                        (8 * sizeof(AdaptiveField::Node)),
                    (t.nodes.size() - 1) / 8);
}

Tables tables(const CandidateTree& t, std::size_t cap, Allocation& stats) {
    Tables dp(t.nodes.size());
    for (std::size_t v = t.nodes.size(); v-- > 0;) {
        dp[v].push_back({t.nodes[v].loss, {}});
        const auto first = t.nodes[v].field.first_child;
        if (first && cap) {
            std::vector<State> previous(1);
            previous[0].loss = 0;
            for (unsigned c = 0; c < 8; ++c) {
                const auto& child = dp[first + c];
                std::vector<State> next(std::min(cap, previous.size() + child.size() - 1));
                for (std::size_t a = 0; a < previous.size(); ++a) {
                    for (std::size_t b = 0; b < child.size() && a + b < next.size(); ++b) {
                        ++stats.transitions;
                        const double loss = previous[a].loss + child[b].loss;
                        if (loss < next[a + b].loss) {
                            next[a + b] = previous[a];
                            next[a + b].loss = loss;
                            next[a + b].children[c] = b;
                        }
                    }
                }
                previous = std::move(next);
            }
            dp[v].insert(dp[v].end(), previous.begin(), previous.end());
        }
        stats.table_states += dp[v].size();
    }
    return dp;
}

void recover(const CandidateTree& t, const Tables& dp, Index v, std::size_t k, Allocation& a) {
    if (!k) {
        return;
    }
    a.split[v] = 1;
    const auto first = t.nodes[v].field.first_child;
    for (unsigned c = 0; c < 8; ++c) {
        recover(t, dp, first + c, dp[v][k].children[c], a);
    }
}

double selected_loss(const CandidateTree& t, const Allocation& a, Index v = 0) {
    if (!a.split[v]) {
        return t.nodes[v].loss;
    }
    double result = 0;
    for (unsigned c = 0; c < 8; ++c) {
        result += selected_loss(t, a, t.nodes[v].field.first_child + c);
    }
    return result;
}

float checked_corner(const Distance& oracle, Vec3 point, std::size_t& calls) {
    const double value = oracle(point);
    ++calls;
    if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<float>::max()) {
        throw std::invalid_argument("Invalid candidate corner");
    }
    return static_cast<float>(value);
}

std::vector<float> corner_lattice(const Distance& oracle, Box box, std::size_t stride,
                                  std::size_t& calls) {
    std::array<std::vector<double>, 3> axes;
    for (int axis = 0; axis < 3; ++axis) {
        auto& coords = axes[axis];
        coords.resize(stride);
        coords.front() = box.lo[axis] + 0.0;
        coords.back() = box.hi[axis] + 0.0;
        for (std::size_t step = stride - 1; step > 0; step >>= 1) {
            for (std::size_t i = 0; i + step < stride; i += step) {
                const double lo = coords[i], hi = coords[i + step];
                // Box::corner reconstructs its upper coordinate via Box::point.
                // On some domains this differs from hi, even at an internal face.
                // Fall back before calling the oracle if any level cannot share corners.
                if (lo + (hi - lo) != hi) {
                    return {};
                }
                if (step > 1) {
                    coords[i + step / 2] = (lo + hi) * 0.5 + 0.0;
                }
            }
        }
    }
    std::vector<float> lattice(stride * stride * stride);
    std::size_t index = 0;
    for (double z : axes[2]) {
        for (double y : axes[1]) {
            for (double x : axes[0]) {
                lattice[index++] = checked_corner(oracle, {x, y, z}, calls);
            }
        }
    }
    return lattice;
}
} // namespace

CandidateTree::CandidateTree(const Distance& oracle, const Samples& samples, unsigned depth,
                             Box box, CornerEvaluation evaluation)
    : domain(box), sample_count(samples.size()) {
    box.validate();
    // Deliberate small-tree safeguard; depth 5 has 37,449 candidate nodes.
    if (depth > 5 || samples.empty()) {
        throw std::invalid_argument("Candidate depth must be <=5 and samples nonempty");
    }
    if (evaluation != CornerEvaluation::legacy && evaluation != CornerEvaluation::deduplicated) {
        throw std::invalid_argument("Invalid corner evaluation mode");
    }
    for (const auto& s : samples) {
        if (!box.contains(s.point) || !std::isfinite(s.distance)) {
            throw std::invalid_argument("Invalid fitting sample");
        }
    }
    std::size_t total_nodes = 0;
    for (unsigned d = 0; d <= depth; ++d) {
        total_nodes += std::size_t(1) << (3 * d);
    }
    nodes.reserve(total_nodes);
    nodes.resize(1);

    const std::size_t stride = (std::size_t(1) << depth) + 1;
    std::vector<float> lattice;
    if (evaluation == CornerEvaluation::deduplicated) {
        lattice = corner_lattice(oracle, box, stride, physical_oracle_calls);
    }

    std::function<void(Index, Box, unsigned, std::size_t, std::size_t, std::size_t,
                       const std::vector<std::size_t>&)>
        build;
    build = [&](Index v, Box b, unsigned d, std::size_t gx, std::size_t gy, std::size_t gz,
                const std::vector<std::size_t>& ids) {
        if (!lattice.empty()) {
            const std::size_t step = std::size_t(1) << (depth - d);
            for (unsigned c = 0; c < 8; ++c) {
                const std::size_t ix = gx + (c & 1u ? step : 0u);
                const std::size_t iy = gy + (c & 2u ? step : 0u);
                const std::size_t iz = gz + (c & 4u ? step : 0u);
                nodes[v].field.values[c] = lattice[(iz * stride + iy) * stride + ix];
            }
        } else {
            for (unsigned c = 0; c < 8; ++c) {
                nodes[v].field.values[c] =
                    checked_corner(oracle, b.corner(c), physical_oracle_calls);
            }
        }
        oracle_calls += 8;
        for (auto id : ids) {
            const auto& s = samples[id];
            const double e =
                (interpolate(nodes[v].field.values, b, s.point) - s.distance) / domain.scale();
            nodes[v].loss += e * e;
        }
        if (!std::isfinite(nodes[v].loss)) {
            throw std::invalid_argument("Fitting loss overflow");
        }
        if (d == depth) {
            return;
        }
        const auto first = static_cast<Index>(nodes.size());
        nodes[v].field.first_child = first;
        nodes.resize(nodes.size() + 8);
        std::array<std::vector<std::size_t>, 8> groups;
        for (auto id : ids) {
            groups[b.octant(samples[id].point)].push_back(id);
        }
        const std::size_t half = std::size_t(1) << (depth - d - 1);
        for (unsigned c = 0; c < 8; ++c) {
            build(first + c, b.child(c), d + 1, gx + (c & 1u ? half : 0u),
                  gy + (c & 2u ? half : 0u), gz + (c & 4u ? half : 0u), groups[c]);
        }
    };
    std::vector<std::size_t> ids(samples.size());
    std::iota(ids.begin(), ids.end(), 0);
    build(0, box, 0, 0, 0, 0, ids);
}

std::size_t AllocatedField::budget_for_splits(std::size_t k) {
    if (k > (std::numeric_limits<std::size_t>::max() - sizeof(AllocatedField) -
             sizeof(AdaptiveField::Node)) /
                (8 * sizeof(AdaptiveField::Node))) {
        throw std::invalid_argument("Budget overflow");
    }
    return sizeof(AllocatedField) + (1 + 8 * k) * sizeof(AdaptiveField::Node);
}

AllocatedField::AllocatedField(const CandidateTree& t, const Allocation& a) : domain_(t.domain) {
    if (a.split.size() != t.nodes.size()) {
        throw std::invalid_argument("Allocation size mismatch");
    }
    extract_structure(t);
    std::vector<AdaptiveField::Node> packed(1);
    std::function<void(Index, Index)> copy = [&](Index src, Index dst) {
        packed[dst].values = t.nodes[src].field.values;
        if (!a.split[src]) {
            return;
        }
        const auto first = t.nodes[src].field.first_child;
        if (!first) {
            throw std::invalid_argument("Cannot split terminal candidate");
        }
        const auto out = static_cast<Index>(packed.size());
        packed[dst].first_child = out;
        packed.resize(packed.size() + 8);
        for (unsigned c = 0; c < 8; ++c) {
            copy(first + c, out + c);
        }
    };
    copy(0, 0);
    count_ = packed.size();
    nodes_ = std::make_unique<AdaptiveField::Node[]>(count_);
    std::copy(packed.begin(), packed.end(), nodes_.get());
}

double AllocatedField::query(Vec3 p) const {
    if (!domain_.contains(p)) {
        throw std::out_of_range("Query outside candidate domain");
    }
    Index v = 0;
    Box b = domain_;
    while (nodes_[v].first_child) {
        v = nodes_[v].first_child + b.descend(p);
    }
    return interpolate(nodes_[v].values, b, p);
}

Allocation exact_allocate(const CandidateTree& t, std::size_t bytes) {
    const auto cap = capacity(t, bytes);
    extract_structure(t);
    Allocation a;
    a.split.resize(t.nodes.size());
    const auto dp = tables(t, cap, a);
    for (std::size_t k = 1; k < dp[0].size(); ++k) {
        if (dp[0][k].loss < dp[0][a.splits].loss) {
            a.splits = k;
        }
    }
    recover(t, dp, 0, a.splits, a);
    a.loss = selected_loss(t, a);
    return a;
}

Allocation lookahead_allocate(const CandidateTree& t, std::size_t bytes, std::size_t horizon,
                              bool best_prefix) {
    if (!horizon || horizon > 64) {
        throw std::invalid_argument("Lookahead horizon must be in [1,64]");
    }
    const auto cap = capacity(t, bytes);
    extract_structure(t);
    Allocation a;
    a.split.resize(t.nodes.size());
    a.loss = t.nodes[0].loss;
    const auto dp = tables(t, std::min(cap, horizon), a);
    Allocation best = a;

    struct Proposal {
        double score;
        Index node;
        std::size_t k;
    };

    struct Lower {
        bool operator()(const Proposal& x, const Proposal& y) const {
            if (x.score != y.score) {
                return x.score < y.score;
            }
            if (x.node != y.node) {
                return x.node > y.node;
            }
            return x.k > y.k;
        }
    };

    std::priority_queue<Proposal, std::vector<Proposal>, Lower> queue;
    auto propose = [&](Index v) {
        for (std::size_t k = 1; k < dp[v].size(); ++k) {
            queue.push(
                {(t.nodes[v].loss - dp[v][k].loss) / double(k * 8 * sizeof(AdaptiveField::Node)), v,
                 k});
        }
    };
    propose(0);
    while (!queue.empty() && a.splits < cap) {
        const auto p = queue.top();
        queue.pop();
        if (a.split[p.node] || p.k > cap - a.splits) {
            continue;
        }
        if (p.score < 0) {
            ++a.negative_steps;
        }
        recover(t, dp, p.node, p.k, a);
        a.splits += p.k;
        a.loss = selected_loss(t, a);
        if (a.loss < best.loss) {
            best = a;
        }
        std::function<void(Index)> frontier = [&](Index v) {
            if (!a.split[v]) {
                propose(v);
                return;
            }
            for (unsigned c = 0; c < 8; ++c) {
                frontier(t.nodes[v].field.first_child + c);
            }
        };
        frontier(p.node);
    }
    if (best_prefix) {
        best.negative_steps = a.negative_steps;
        return best;
    }
    return a;
}

TreeGainDiagnostics analyze_tree_gains(const CandidateTree& tree, double tol) {
    if (!std::isfinite(tol) || tol < 0.0) {
        throw std::invalid_argument("Gain tolerance must be finite and non-negative");
    }
    const TreeStructure s = extract_structure(tree);
    TreeGainDiagnostics d;
    d.internal_nodes = s.internal_nodes;
    d.gains = s.gains;

    for (std::size_t v = 0; v < tree.nodes.size(); ++v) {
        if (!tree.nodes[v].field.first_child) {
            continue;
        }
        if (s.gains[v] < -tol) {
            ++d.negative_gain_nodes;
        }
        if (v > 0 && s.parent[v] != invalid_index) {
            const double diff = s.gains[v] - s.gains[s.parent[v]];
            if (diff > tol) {
                ++d.increasing_gain_edges;
            }
            if (diff > d.max_upward_jump) {
                d.max_upward_jump = diff;
            }
            if (diff > 0.0) {
                d.total_positive_upward_defect += diff;
            }
        }
    }

    if (tree.nodes[0].field.first_child) {
        std::vector<std::pair<Index, double>> stack;
        stack.push_back({0, infinity});
        while (!stack.empty()) {
            const auto [v, min_anc] = stack.back();
            stack.pop_back();
            if (min_anc < infinity) {
                const double deficit = s.gains[v] - min_anc;
                if (deficit > d.max_ancestor_deficit) {
                    d.max_ancestor_deficit = deficit;
                }
            }
            const double next_min = std::min(min_anc, s.gains[v]);
            const Index first = tree.nodes[v].field.first_child;
            for (unsigned c = 0; c < 8; ++c) {
                const Index child = first + c;
                if (tree.nodes[child].field.first_child) {
                    stack.push_back({child, next_min});
                }
            }
        }
    }

    d.is_monotone_nonincreasing = (d.increasing_gain_edges == 0);
    return d;
}

double ConvexHull::lower_bound(std::size_t splits) const {
    if (splits == 0 || blocks.empty()) {
        return root_loss;
    }
    if (splits >= blocks.back().cumulative_splits) {
        return blocks.back().cumulative_loss;
    }
    const auto it =
        std::lower_bound(blocks.begin(), blocks.end(), splits,
                         [](const HullBlock& b, std::size_t k) { return b.cumulative_splits < k; });
    if (it->cumulative_splits == splits) {
        return it->cumulative_loss;
    }
    const std::size_t prev_k = it == blocks.begin() ? 0 : std::prev(it)->cumulative_splits;
    const double prev_loss = it == blocks.begin() ? root_loss : std::prev(it)->cumulative_loss;
    return prev_loss - double(splits - prev_k) * it->average_gain;
}

double ConvexHull::lower_bound_bytes(const CandidateTree& tree, std::size_t bytes) const {
    return lower_bound(capacity(tree, bytes));
}

bool ConvexHull::is_exact_breakpoint(std::size_t splits) const {
    if (splits == 0 || blocks.empty() || splits >= blocks.back().cumulative_splits) {
        return true;
    }
    const auto it =
        std::lower_bound(blocks.begin(), blocks.end(), splits,
                         [](const HullBlock& b, std::size_t k) { return b.cumulative_splits < k; });
    return it->cumulative_splits == splits;
}

double ConvexHull::integrality_gap_bound(std::size_t splits) const {
    if (splits == 0 || blocks.empty() || splits >= blocks.back().cumulative_splits) {
        return 0.0;
    }
    const auto it =
        std::lower_bound(blocks.begin(), blocks.end(), splits,
                         [](const HullBlock& b, std::size_t k) { return b.cumulative_splits < k; });
    if (it->cumulative_splits == splits) {
        return 0.0;
    }
    const std::size_t prev_k = it == blocks.begin() ? 0 : std::prev(it)->cumulative_splits;
    return double(splits - prev_k) * it->average_gain;
}

ConvexHull compute_convex_hull(const CandidateTree& tree) {
    const TreeStructure s = extract_structure(tree);
    return compute_convex_hull_from_structure(tree, s);
}

Allocation gittins_allocate(const CandidateTree& tree, std::size_t bytes) {
    const std::size_t cap = capacity(tree, bytes);
    const TreeStructure s = extract_structure(tree);
    const ConvexHull hull = compute_convex_hull_from_structure(tree, s);

    Allocation base;
    base.split.assign(tree.nodes.size(), 0);
    std::size_t next_block = 0;
    while (next_block < hull.blocks.size() && hull.blocks[next_block].cumulative_splits <= cap) {
        for (const Index u : hull.blocks[next_block].nodes) {
            base.split[u] = 1;
        }
        base.splits = hull.blocks[next_block].cumulative_splits;
        ++next_block;
    }
    base.loss = selected_loss(tree, base);

    auto finalize = [&](Allocation a) {
        a.transitions = hull.merges;
        a.table_states = hull.blocks.size();
        a.negative_steps = 0;
        for (std::size_t v = 0; v < a.split.size(); ++v) {
            if (a.split[v] && s.gains[v] < -1e-12) {
                ++a.negative_steps;
            }
        }
        return a;
    };

    if (base.splits == cap || next_block == hull.blocks.size()) {
        return finalize(std::move(base));
    }

    auto greedy_extend = [&](Allocation start) {
        if (start.splits >= cap) {
            start.loss = selected_loss(tree, start);
            return start;
        }
        struct FrontierItem {
            double gain;
            Index node;
        };

        struct LowerGain {
            bool operator()(const FrontierItem& x, const FrontierItem& y) const {
                if (x.gain != y.gain) {
                    return x.gain < y.gain;
                }
                return x.node > y.node;
            }
        };

        std::priority_queue<FrontierItem, std::vector<FrontierItem>, LowerGain> pq;
        for (std::size_t v = 0; v < tree.nodes.size(); ++v) {
            if (!tree.nodes[v].field.first_child || start.split[v]) {
                continue;
            }
            if (v == 0 || start.split[s.parent[v]]) {
                pq.push({s.gains[v], static_cast<Index>(v)});
            }
        }

        double cur_loss = selected_loss(tree, start);
        double best_loss = cur_loss;
        std::size_t best_added = 0;
        std::vector<Index> added;
        added.reserve(cap - start.splits);

        std::vector<unsigned char> working = start.split;
        std::size_t used = start.splits;
        while (!pq.empty() && used < cap) {
            const FrontierItem top = pq.top();
            pq.pop();
            if (working[top.node]) {
                continue;
            }
            working[top.node] = 1;
            ++used;
            cur_loss -= top.gain;
            added.push_back(top.node);
            if (cur_loss < best_loss) {
                best_loss = cur_loss;
                best_added = added.size();
            }
            const Index first = tree.nodes[top.node].field.first_child;
            for (unsigned c = 0; c < 8; ++c) {
                const Index child = first + c;
                if (tree.nodes[child].field.first_child && !working[child]) {
                    pq.push({s.gains[child], child});
                }
            }
        }

        for (std::size_t i = 0; i < best_added; ++i) {
            start.split[added[i]] = 1;
        }
        start.splits += best_added;
        start.loss = selected_loss(tree, start);
        return start;
    };

    // Candidate 1: skip straddling block(s), pack subsequent feasible Gittins blocks, then greedy.
    Allocation skip_pack = base;
    for (std::size_t j = next_block + 1; j < hull.blocks.size() && skip_pack.splits < cap; ++j) {
        const auto& blk = hull.blocks[j];
        if (blk.size <= cap - skip_pack.splits &&
            (blk.root == 0 || skip_pack.split[s.parent[blk.root]])) {
            for (const Index u : blk.nodes) {
                skip_pack.split[u] = 1;
            }
            skip_pack.splits += blk.size;
        }
    }
    skip_pack = greedy_extend(std::move(skip_pack));

    // Candidate 2: greedy frontier extension directly from S_m (explores prefixes of straddling
    // block and other frontier nodes).
    Allocation greedy_rem = greedy_extend(base);

    auto pick_better = [](Allocation a, Allocation b) {
        if (b.loss < a.loss || (b.loss == a.loss && b.splits < a.splits)) {
            return b;
        }
        return a;
    };
    Allocation best = pick_better(std::move(base), std::move(skip_pack));
    best = pick_better(std::move(best), std::move(greedy_rem));
    return finalize(std::move(best));
}
} // namespace sdf
