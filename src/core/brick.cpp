#include "brick_codec.hpp"
#include <map>

namespace sdf {
using namespace detail;

namespace {
double fitting_loss(const Encoded& encoded, unsigned char kind, double domain, double width,
                    const std::vector<Vec3>& points, const std::vector<Stencil>& stencils,
                    const std::vector<double>& truth) {
    const auto& layout = layouts()[kind];
    const auto header = read_header(encoded.header.data(), layout, domain, width);
    const auto pair = [&](std::uint32_t i) {
        return std::pair<double, double>(encoded.codes[i], encoded.codes[i + 1]);
    };
    double loss = 0;
    for (std::size_t i = 0; i < points.size(); ++i) {
        double value = header.plane(points[i]);
        if (layout.cells) {
            value += header.step * stencils[i].blend(pair);
        }
        const double error = (value - truth[i]) / domain;
        loss += error * error;
    }
    if (!std::isfinite(loss)) {
        throw std::invalid_argument("Brick fitting loss overflow");
    }
    return loss;
}

// Remove any layout that another one matches in loss without costing more.
void keep_undominated(std::vector<BrickCandidate>& leaves) {
    std::sort(leaves.begin(), leaves.end(), [](const BrickCandidate& a, const BrickCandidate& b) {
        return std::make_pair(brick_size(a.kind), a.loss) <
               std::make_pair(brick_size(b.kind), b.loss);
    });
    double best = std::numeric_limits<double>::infinity();
    leaves.erase(std::remove_if(leaves.begin(), leaves.end(),
                                [&](const BrickCandidate& a) {
                                    const bool keep = a.loss < best;
                                    best = std::min(best, a.loss);
                                    return !keep;
                                }),
                 leaves.end());
}

struct Cell {
    std::size_t node{};
    std::array<unsigned, 3> at{};
    std::vector<std::size_t> ids;
    double score{};
};
} // namespace

unsigned brick_kind_count() {
    return kind_count;
}

BrickKind brick_kind(unsigned char kind) {
    if (kind == brick_branch || kind >= kind_count) {
        throw std::invalid_argument("Invalid brick kind");
    }
    return {layouts()[kind].cells, layouts()[kind].bits};
}

std::vector<double> fit_brick_samples(const Distance& oracle, const Box& box, unsigned cells) {
    if (cells == 0 || cells > 128) {
        throw std::invalid_argument("Invalid brick side");
    }
    box.validate();
    return Projection(cells)(gauss_samples(oracle, box, cells));
}

std::size_t brick_size(unsigned char kind) {
    if (kind >= kind_count) {
        throw std::invalid_argument("Invalid brick kind");
    }
    return layouts()[kind].bytes;
}

BrickTree::BrickTree(const Distance& oracle, const Samples& fit, BrickOptions options, Box box)
    : domain(box), sample_count(fit.size()) {
    check_brick_input(fit, options, domain);
    const double scale = domain.scale();
    // Cells at the full depths share lattices, so sample each lattice once.
    std::map<unsigned, std::vector<double>> lattices;
    const auto samples = [&](const Cell& cell, unsigned depth, unsigned cells) {
        if (depth > options.full_depth) {
            oracle_calls += std::size_t(8) * cells * cells * cells;
            return gauss_samples(oracle, nodes[cell.node].box, cells);
        }
        const std::size_t resolution = std::size_t(cells) << depth, side = 2 * resolution;
        auto& lattice = lattices[unsigned(resolution)];
        if (lattice.empty()) {
            lattice = gauss_samples(oracle, domain, unsigned(resolution));
            oracle_calls += lattice.size();
        }
        std::vector<double> values;
        const std::size_t n = 2 * cells;
        values.reserve(n * n * n);
        for (std::size_t z = 0; z < n; ++z) {
            for (std::size_t y = 0; y < n; ++y) {
                const auto row = side * (side * (cell.at[2] * n + z) + cell.at[1] * n + y);
                const auto first = lattice.begin() + std::ptrdiff_t(row + cell.at[0] * n);
                values.insert(values.end(), first, first + std::ptrdiff_t(n));
            }
        }
        return values;
    };
    const auto evaluate = [&](Cell& cell, unsigned depth) {
        auto& node = nodes[cell.node];
        const double width = std::ldexp(scale, -int(depth));
        std::vector<Vec3> points;
        std::vector<double> truth;
        for (auto id : cell.ids) {
            points.push_back(local(node.box, fit[id].point));
            truth.push_back(fit[id].distance);
        }
        for (unsigned kind = first_brick; kind < kind_count; kind += bit_choices) {
            const unsigned cells = layouts()[kind].cells;
            if (!brick_side_allowed(options, depth, cells)) {
                continue;
            }
            const auto leaf = fit_leaf(samples(cell, depth, cells), cells, width);
            std::vector<Stencil> stencils;
            for (auto p : points) {
                stencils.emplace_back(p, cells);
            }
            const auto add = [&](unsigned k) {
                const auto encoded = encode(leaf, static_cast<unsigned char>(k), scale, width);
                if (encoded.fits) {
                    node.leaves.push_back({static_cast<unsigned char>(k),
                                           fitting_loss(encoded, static_cast<unsigned char>(k),
                                                        scale, width, points, stencils, truth)});
                }
            };
            if (cells == 1) {
                add(plane_kind);
            }
            for (unsigned b = 0; b < bit_choices; ++b) {
                add(kind + b);
            }
            if (cells == 1 && !node.leaves.empty()) {
                cell.score = node.leaves.back().loss;
            }
        }
        keep_undominated(node.leaves);
        if (node.leaves.empty()) {
            throw std::invalid_argument("Brick values exceed the header range");
        }
    };

    nodes.push_back({domain, 0, {}});
    std::vector<Cell> level(1);
    level.front().ids.resize(fit.size());
    std::iota(level.front().ids.begin(), level.front().ids.end(), std::size_t{0});
    evaluate(level.front(), 0);
    for (unsigned depth = 0; depth < options.max_depth; ++depth) {
        if (depth >= options.full_depth) {
            lattices.clear();
            level.erase(std::remove_if(level.begin(), level.end(),
                                       [](const Cell& a) { return a.score == 0; }),
                        level.end());
            const auto keep = std::min(options.parents_per_level, level.size());
            std::partial_sort(level.begin(), level.begin() + std::ptrdiff_t(keep), level.end(),
                              [](const Cell& a, const Cell& b) {
                                  return a.score > b.score ||
                                         (a.score == b.score && a.node < b.node);
                              });
            level.resize(keep);
        }
        std::vector<Cell> next;
        next.reserve(8 * level.size());
        for (const auto& parent : level) {
            const auto first = nodes.size();
            const Box parent_box = nodes[parent.node].box;
            nodes[parent.node].first_child = std::uint32_t(first);
            std::array<std::vector<std::size_t>, 8> groups;
            for (auto id : parent.ids) {
                groups[parent_box.octant(fit[id].point)].push_back(id);
            }
            for (unsigned c = 0; c < 8; ++c) {
                nodes.push_back({parent_box.child(c), 0, {}});
                next.push_back({first + c,
                                {2 * parent.at[0] + (c & 1), 2 * parent.at[1] + ((c >> 1) & 1),
                                 2 * parent.at[2] + (c >> 2)},
                                std::move(groups[c])});
                evaluate(next.back(), depth + 1);
            }
        }
        level = std::move(next);
    }
}

namespace {
// Smallest loss + price * bytes over every pruning of each subtree.
struct Relaxed {
    std::vector<double> value;
    std::vector<unsigned char> kind;
    double loss{};
    std::size_t bytes{};
};

Relaxed relax(const BrickTree& tree, double price) {
    const auto n = tree.nodes.size();
    Relaxed r{std::vector<double>(n), std::vector<unsigned char>(n), 0, 1};
    for (auto v = n; v-- > 0;) {
        const auto& node = tree.nodes[v];
        double best = std::numeric_limits<double>::infinity();
        for (const auto& leaf : node.leaves) {
            const double value = leaf.loss + price * double(brick_size(leaf.kind));
            if (value < best) {
                best = value;
                r.kind[v] = leaf.kind;
            }
        }
        if (node.first_child) {
            double value = price * double(branch_bytes);
            for (unsigned c = 0; c < 8; ++c) {
                value += r.value[node.first_child + c];
            }
            if (value < best) {
                best = value;
                r.kind[v] = brick_branch;
            }
        }
        r.value[v] = best;
    }
    std::vector<std::size_t> stack{0};
    while (!stack.empty()) {
        const auto v = stack.back();
        stack.pop_back();
        r.bytes += brick_size(r.kind[v]);
        if (r.kind[v] == brick_branch) {
            for (unsigned c = 0; c < 8; ++c) {
                stack.push_back(tree.nodes[v].first_child + c);
            }
        } else {
            for (const auto& leaf : tree.nodes[v].leaves) {
                if (leaf.kind == r.kind[v]) {
                    r.loss += leaf.loss;
                }
            }
        }
    }
    return r;
}

struct State {
    std::size_t bytes{};
    double loss{};
    unsigned char kind{};
    std::array<std::uint32_t, 8> children{};
};

void prune(std::vector<State>& states) {
    std::sort(states.begin(), states.end(), [](const State& a, const State& b) {
        return a.bytes < b.bytes || (a.bytes == b.bytes && a.loss < b.loss);
    });
    double best = std::numeric_limits<double>::infinity();
    std::size_t kept = 0;
    for (std::size_t i = 0; i < states.size(); ++i) {
        if (states[i].loss < best) {
            best = states[i].loss;
            states[kept++] = states[i];
        }
    }
    states.resize(kept);
}

// Pareto tables of (bytes, loss) for each subtree, without the states whose
// excess over the relaxed optimum is above the gap.
std::vector<std::vector<State>> capped_tables(const BrickTree& tree, const Relaxed& relaxed,
                                              double price, std::size_t payload_bytes, double gap) {
    std::vector<std::vector<State>> tables(tree.nodes.size());
    const auto affordable = [&](double loss, std::size_t bytes, double base) {
        return bytes < payload_bytes && loss + price * double(bytes) - base <= gap;
    };
    // Only nodes whose ancestors can afford to branch need a table.
    std::vector<unsigned char> reachable(tree.nodes.size());
    reachable[0] = 1;
    for (std::size_t v = 0; v < tree.nodes.size(); ++v) {
        const auto& node = tree.nodes[v];
        if (reachable[v] && node.first_child) {
            double value = price * double(branch_bytes);
            for (unsigned c = 0; c < 8; ++c) {
                value += relaxed.value[node.first_child + c];
            }
            if (value - relaxed.value[v] <= gap) {
                std::fill_n(reachable.begin() + node.first_child, 8, 1);
            }
        }
    }
    for (auto v = tree.nodes.size(); v-- > 0;) {
        if (!reachable[v]) {
            continue;
        }
        const auto& node = tree.nodes[v];
        auto& table = tables[v];
        if (node.first_child && reachable[node.first_child]) {
            table.push_back({branch_bytes, 0, brick_branch, {}});
            double base = price * double(branch_bytes);
            for (unsigned c = 0; c < 8; ++c) {
                const auto& child = tables[node.first_child + c];
                base += relaxed.value[node.first_child + c];
                std::vector<State> merged;
                for (const auto& a : table) {
                    for (std::uint32_t i = 0; i < child.size(); ++i) {
                        State s = a;
                        s.bytes += child[i].bytes;
                        s.loss += child[i].loss;
                        s.children[c] = i;
                        if (affordable(s.loss, s.bytes, base)) {
                            merged.push_back(s);
                        }
                    }
                }
                prune(merged);
                table = std::move(merged);
            }
        }
        for (const auto& leaf : node.leaves) {
            const auto bytes = brick_size(leaf.kind);
            if (affordable(leaf.loss, bytes, relaxed.value[v])) {
                table.push_back({bytes, leaf.loss, leaf.kind, {}});
            }
        }
        prune(table);
    }
    return tables;
}
} // namespace

BrickAllocation brick_allocate(const BrickTree& tree, std::size_t payload_bytes) {
    if (tree.nodes.empty()) {
        throw std::invalid_argument("Empty brick tree");
    }
    BrickAllocation result;
    result.kind.resize(tree.nodes.size());
    // Price bytes until the relaxed optimum straddles the cap. The cheaper side
    // is feasible, and every price gives a lower bound on the capped loss.
    double low = 0, high = 1e-12;
    Relaxed best;
    double bound = 0, price = 0;
    bool feasible = false;
    const auto visit = [&](double p) {
        auto r = relax(tree, p);
        const double lower = r.value[0] - p * double(payload_bytes - 1);
        if (lower > bound) {
            bound = lower;
            price = p;
        }
        const bool fits = r.bytes <= payload_bytes;
        if (fits && (!feasible || r.loss < best.loss)) {
            best = std::move(r);
            feasible = true;
        }
        return fits;
    };
    if (payload_bytes < 1 + layouts()[plane_kind].bytes) {
        throw std::invalid_argument("Brick budget too small");
    }
    if (!visit(0)) {
        while (!visit(high)) {
            low = high;
            high *= 8;
            if (high > 1e12) {
                throw std::invalid_argument("Brick budget too small");
            }
        }
        for (int i = 0; i < 60 && high - low > 1e-12 * high; ++i) {
            const double mid = .5 * (low + high);
            (visit(mid) ? high : low) = mid;
        }
    }
    result.lower_bound = bound;
    const auto relaxed = relax(tree, price);
    // Any state whose cost above the relaxed optimum exceeds this gap belongs to
    // a solution no better than the feasible one already in hand.
    const double full_gap = std::max(0., best.loss - bound) + 1e-12 * (1 + best.loss);
    // Try a small gap first. A solution found within it is optimal, because any
    // better one would lie closer to the bound and would have been kept too.
    std::vector<std::vector<State>> tables;
    for (double gap = full_gap / 1024;; gap = std::min(full_gap, 4 * gap)) {
        tables = capped_tables(tree, relaxed, price, payload_bytes, gap);
        for (const auto& table : tables) {
            result.states += table.size();
        }
        if (gap == full_gap || (!tables[0].empty() && tables[0].back().loss - bound <= gap)) {
            break;
        }
    }
    if (tables[0].empty()) {
        throw std::logic_error("Brick bound removed every solution");
    }
    const auto& root = tables[0].back();
    result.loss = root.loss;
    result.bytes = 1 + root.bytes;
    std::vector<std::pair<std::size_t, std::uint32_t>> stack{
        {0, std::uint32_t(tables[0].size() - 1)}};
    while (!stack.empty()) {
        const auto [v, i] = stack.back();
        stack.pop_back();
        const auto& state = tables[v][i];
        result.kind[v] = state.kind;
        if (state.kind == brick_branch) {
            for (unsigned c = 0; c < 8; ++c) {
                stack.push_back({tree.nodes[v].first_child + c, state.children[c]});
            }
        }
    }
    return result;
}

BrickField::BrickField(const Distance& oracle, const BrickTree& tree,
                       const BrickAllocation& allocation)
    : domain_(tree.domain), scale_(tree.domain.scale()) {
    if (tree.nodes.empty() || allocation.kind.size() != tree.nodes.size()) {
        throw std::invalid_argument("Brick allocation does not match its tree");
    }
    const auto write_leaf = [&](std::size_t v, unsigned char kind, std::size_t at) {
        const auto& layout = layouts()[kind];
        const Box& box = tree.nodes[v].box;
        const double width = box.scale();
        const unsigned cells = std::max(1u, layout.cells);
        const auto fit = fit_leaf(gauss_samples(oracle, box, cells), cells, width);
        const auto encoded = encode(fit, kind, scale_, width);
        std::copy_n(encoded.header.begin(), layout.header, data_.begin() + std::ptrdiff_t(at));
        pack_codes(encoded.codes, layout.bits, &data_[at + layout.header]);
    };
    data_.resize(1 + brick_size(allocation.kind[0]));
    data_[0] = allocation.kind[0];
    // Breadth first: a branch's child records are appended when it is reached.
    std::vector<std::pair<std::size_t, std::size_t>> queue{{0, 1}};
    for (std::size_t next = 0; next < queue.size(); ++next) {
        const auto [v, at] = queue[next];
        const auto kind = allocation.kind[v];
        if (kind != brick_branch) {
            write_leaf(v, kind, at);
            continue;
        }
        const auto first = tree.nodes[v].first_child;
        if (!first) {
            throw std::invalid_argument("Brick allocation splits a terminal cell");
        }
        auto offset = data_.size();
        if (offset > std::numeric_limits<std::uint32_t>::max()) {
            throw std::length_error("Brick payload too large");
        }
        for (unsigned c = 0; c < 4; ++c) {
            data_[at + 8 + c] = static_cast<unsigned char>(offset >> (8 * c));
        }
        for (unsigned c = 0; c < 8; ++c) {
            data_[at + c] = allocation.kind[first + c];
            queue.push_back({first + c, offset});
            offset += brick_size(allocation.kind[first + c]);
        }
        data_.resize(offset);
    }
    if (data_.size() != allocation.bytes) {
        throw std::logic_error("Brick payload size mismatch");
    }
}

BrickField::BrickField(std::vector<unsigned char> payload, Box domain)
    : domain_(domain), scale_(domain.scale()), data_(std::move(payload)) {
    domain_.validate();
    const auto reject = [](bool bad) {
        if (bad) {
            throw std::invalid_argument("Malformed brick payload");
        }
    };
    reject(data_.empty() || data_[0] >= kind_count);
    // Records must appear in the writer's order with no gap or overlap. Each
    // branch then consumes fresh bytes, which bounds the walk by the payload.
    std::size_t end = 1 + brick_size(data_[0]);
    reject(end > data_.size());

    struct Record {
        std::size_t at;
        unsigned char kind;
        unsigned depth;
    };

    std::vector<Record> queue{{1, data_[0], 0}};
    for (std::size_t next = 0; next < queue.size(); ++next) {
        const auto [at, kind, depth] = queue[next];
        const auto& layout = layouts()[kind];
        if (kind != brick_branch) {
            const std::size_t used = std::size_t(layout.cells + 1) * (layout.cells + 1) *
                                     (layout.cells + 1) * layout.bits;
            // Padding bits must be zero, so one field has one payload.
            reject(used % 8 && data_[at + layout.bytes - 1] >> (used % 8));
            continue;
        }
        reject(depth >= 32 || read32(&data_[at + 8]) != end);
        for (unsigned c = 0; c < 8; ++c) {
            const auto child = data_[at + c];
            reject(child >= kind_count || brick_size(child) > data_.size() - end);
            queue.push_back({end, child, depth + 1});
            end += brick_size(child);
        }
    }
    reject(end != data_.size());
}

double BrickField::query(Vec3 p) const {
    if (!domain_.contains(p)) {
        throw std::out_of_range("Query outside brick domain");
    }
    const auto& table = layouts();
    Vec3 u = local(domain_, p);
    double width = scale_;
    std::size_t at = 1;
    unsigned char kind = data_[0];
    while (kind == brick_branch) {
        const unsigned child = descend(u);
        const unsigned char* kinds = &data_[at];
        at = read32(kinds + 8);
        for (unsigned c = 0; c < 7; ++c) {
            at += c < child ? table[kinds[c]].bytes : 0;
        }
        kind = kinds[child];
        width *= .5;
    }
    const auto& layout = table[kind];
    const auto header = read_header(&data_[at], layout, scale_, width);
    double value = header.plane(u);
    if (layout.cells) {
        const unsigned char* codes = &data_[at + layout.header];
        const unsigned mask = (1u << layout.bits) - 1;
        // Two neighbours span at most 23 bits. Near the end of the payload, read
        // only the bytes they touch.
        const std::size_t left = data_.size() - (at + layout.header);
        const auto pair = [&](std::uint32_t i) {
            const std::size_t bit = std::size_t(i) * layout.bits, first = bit / 8;
            std::uint32_t word = 0;
            if (first + 4 <= left) {
                word = read32(codes + first);
            } else {
                for (std::size_t b = first; b < left; ++b) {
                    word |= std::uint32_t(codes[b]) << (8 * (b - first));
                }
            }
            word >>= bit % 8;
            return std::pair<double, double>(int(word & mask), int((word >> layout.bits) & mask));
        };
        value += header.step * Stencil(u, layout.cells).blend(pair);
    }
    return value;
}

std::vector<std::pair<Box, BrickKind>> BrickField::leaves() const {
    std::vector<std::pair<Box, BrickKind>> result;

    struct Record {
        std::size_t at;
        unsigned char kind;
        Box box;
    };

    std::vector<Record> queue{{1, data_[0], domain_}};
    for (std::size_t next = 0; next < queue.size(); ++next) {
        const auto [at, kind, box] = queue[next];
        if (kind != brick_branch) {
            result.push_back({box, brick_kind(kind)});
            continue;
        }
        std::size_t child_at = read32(&data_[at + 8]);
        for (unsigned c = 0; c < 8; ++c) {
            const auto child = data_[at + c];
            queue.push_back({child_at, child, box.child(c)});
            child_at += brick_size(child);
        }
    }
    return result;
}
} // namespace sdf
