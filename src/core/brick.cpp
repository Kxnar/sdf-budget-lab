#include "sdf/brick.hpp"
#include <cstring>
#include <limits>
#include <map>
#include <numeric>

namespace sdf {
namespace {
constexpr std::array<unsigned char, 13> cell_menu{1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 0};
constexpr unsigned min_bits = 2, max_bits = 8, bit_choices = max_bits - min_bits + 1;
constexpr unsigned plane_kind = 1, first_brick = 2;
constexpr unsigned kind_count = first_brick + (cell_menu.size() - 1) * bit_choices;
constexpr std::size_t branch_bytes = 12;

// Header units, relative to the domain width or the leaf width.
constexpr double offset_unit = 1. / 8192, slope_unit = 1. / 64, widest_step = 4;
constexpr double steps_per_octave = 12;

const std::array<double, 256>& step_table() {
    static const auto table = [] {
        std::array<double, 256> t{};
        for (unsigned i = 0; i < t.size(); ++i) {
            t[i] = widest_step * std::exp2(-double(i) / steps_per_octave);
        }
        return t;
    }();
    return table;
}

struct Layout {
    unsigned cells{}, bits{}, header{};
    std::size_t bytes{};
};

constexpr std::array<Layout, 256> make_layouts() {
    std::array<Layout, 256> t{};
    t[brick_branch].bytes = branch_bytes;
    t[plane_kind] = {0, 0, 5, 5};
    for (unsigned kind = first_brick; kind < kind_count; ++kind) {
        const unsigned i = kind - first_brick;
        const unsigned cells = cell_menu[i / bit_choices], bits = min_bits + i % bit_choices;
        const std::size_t n = cells + 1, header = cells == 1 ? 3 : 6;
        t[kind] = {cells, bits, unsigned(header), header + (n * n * n * bits + 7) / 8};
    }
    return t;
}

constexpr auto layout_table = make_layouts();

constexpr const std::array<Layout, 256>& layouts() {
    return layout_table;
}

struct Header {
    double offset{}, step{};
    std::array<double, 3> slope{};

    double plane(Vec3 u) const {
        return offset + slope[0] * (u.x - .5) + slope[1] * (u.y - .5) + slope[2] * (u.z - .5);
    }
};

// The eight samples around a point and its position between them.
struct Stencil {
    std::uint32_t base{}, dy{}, dz{};
    Vec3 t;

    Stencil(Vec3 u, unsigned cells) : dy(cells + 1), dz(dy * dy) {
        std::array<std::uint32_t, 3> i;
        for (int k = 0; k < 3; ++k) {
            const double v = u[k] * cells;
            i[k] = std::min(std::uint32_t(v), cells - 1);
            t[k] = v - i[k];
        }
        base = i[0] + dy * i[1] + dz * i[2];
    }

    template <class Pair> double blend(Pair pair) const {
        const auto row = [&](std::uint32_t i) {
            const auto [a, b] = pair(i);
            return a + (b - a) * t.x;
        };
        const double a = row(base), b = row(base + dy), c = row(base + dz), d = row(base + dy + dz);
        const double low = a + (b - a) * t.y, high = c + (d - c) * t.y;
        return low + (high - low) * t.z;
    }
};

std::uint32_t read32(const unsigned char* p) {
    return p[0] | std::uint32_t(p[1]) << 8 | std::uint32_t(p[2]) << 16 | std::uint32_t(p[3]) << 24;
}

Header read_header(const unsigned char* p, const Layout& layout, double domain, double width) {
    Header h;
    h.offset = std::int16_t(p[0] | p[1] << 8) * offset_unit * domain;
    p += 2;
    if (layout.cells) {
        h.step = step_table()[*p++] * domain;
    }
    if (layout.cells != 1) {
        for (int k = 0; k < 3; ++k) {
            h.slope[k] = static_cast<signed char>(p[k]) * slope_unit * width;
        }
    }
    return h;
}

// Position within the current cell, in [0, 1] on each axis. A point on a split
// plane belongs to the upper half, as in Box::octant.
// Written without branches, because the octants of random queries are unpredictable.
unsigned descend(Vec3& u) {
    const Vec3 v = u * 2;
    const unsigned x = v.x >= 1, y = v.y >= 1, z = v.z >= 1;
    u = {v.x - x, v.y - y, v.z - z};
    return x | y << 1 | z << 2;
}

Vec3 local(const Box& box, Vec3 p) {
    return {(p.x - box.lo.x) / (box.hi.x - box.lo.x), (p.y - box.lo.y) / (box.hi.y - box.lo.y),
            (p.z - box.lo.z) / (box.hi.z - box.lo.z)};
}

// Least squares along one axis: samples at the two Gauss points of each cell to
// the cells + 1 nodes of a continuous piecewise-linear function. The tensor
// product of the three axes is the L2 projection onto the brick.
struct Projection {
    unsigned cells;
    std::vector<double> matrix;

    explicit Projection(unsigned n) : cells(n), matrix((n + 1) * 2 * n) {
        const double near = .5 + .5 / std::sqrt(3.), far = 1 - near;
        std::vector<double> diagonal(n + 1, 4. / 3), rhs(n + 1), upper(n + 1);
        diagonal.front() = diagonal.back() = 2. / 3;
        for (unsigned j = 0; j < 2 * n; ++j) {
            std::fill(rhs.begin(), rhs.end(), 0.);
            rhs[j / 2] = j % 2 ? far : near;
            rhs[j / 2 + 1] = j % 2 ? near : far;
            for (unsigned i = 0; i <= n; ++i) {
                const double lower = i ? 1. / 3 : 0;
                const double pivot = diagonal[i] - (i ? lower * upper[i - 1] : 0);
                upper[i] = 1. / 3 / pivot;
                rhs[i] = (rhs[i] - (i ? lower * rhs[i - 1] : 0)) / pivot;
            }
            for (unsigned i = n; i-- > 0;) {
                rhs[i] -= upper[i] * rhs[i + 1];
            }
            for (unsigned i = 0; i <= n; ++i) {
                matrix[i * 2 * n + j] = rhs[i];
            }
        }
    }

    // Each pass contracts the first axis and appends the result as the last.
    std::vector<double> operator()(std::vector<double> values) const {
        const std::size_t from = 2 * cells, to = cells + 1;
        for (int axis = 0; axis < 3; ++axis) {
            const std::size_t rows = values.size() / from;
            std::vector<double> next(rows * to);
            for (std::size_t r = 0; r < rows; ++r) {
                for (std::size_t i = 0; i < to; ++i) {
                    double sum = 0;
                    for (std::size_t j = 0; j < from; ++j) {
                        sum += matrix[i * from + j] * values[r * from + j];
                    }
                    next[i * rows + r] = sum;
                }
            }
            values = std::move(next);
        }
        return values;
    }
};

const Projection& projection(unsigned cells) {
    static const auto table = [] {
        std::map<unsigned, Projection> t;
        for (auto n : cell_menu) {
            if (n) {
                t.emplace(n, Projection(n));
            }
        }
        return t;
    }();
    return table.at(cells);
}

double finite_distance(const Distance& oracle, Vec3 p) {
    const double d = oracle(p);
    if (!std::isfinite(d)) {
        throw std::invalid_argument("Nonfinite brick sample");
    }
    return d;
}

std::vector<double> gauss_samples(const Distance& oracle, const Box& box, unsigned cells) {
    std::vector<double> values;
    values.reserve(std::size_t(8) * cells * cells * cells);
    const auto t = [cells](unsigned i) {
        return (i / 2 + .5 + (i % 2 ? .5 : -.5) / std::sqrt(3.)) / cells;
    };
    for (unsigned z = 0; z < 2 * cells; ++z) {
        for (unsigned y = 0; y < 2 * cells; ++y) {
            for (unsigned x = 0; x < 2 * cells; ++x) {
                values.push_back(finite_distance(oracle, box.point({t(x), t(y), t(z)})));
            }
        }
    }
    return values;
}

struct Fit {
    unsigned cells{};
    std::vector<double> samples;
    std::array<int, 3> slope{};
    double mean{};
};

// Fitted samples and the rounded plane they are stored against.
Fit fit_leaf(const std::vector<double>& gauss, unsigned cells, double width) {
    Fit fit{cells, projection(cells)(gauss), {}, 0};
    fit.mean = std::accumulate(gauss.begin(), gauss.end(), 0.) / gauss.size();
    const std::size_t n = 2 * cells;
    std::array<double, 3> moment{};
    double square = 0;
    std::vector<double> t(n);
    for (std::size_t i = 0; i < n; ++i) {
        t[i] = (i / 2 + .5 + (i % 2 ? .5 : -.5) / std::sqrt(3.)) / cells - .5;
        square += t[i] * t[i] * n * n;
    }
    for (std::size_t i = 0; i < gauss.size(); ++i) {
        moment[0] += gauss[i] * t[i % n];
        moment[1] += gauss[i] * t[i / n % n];
        moment[2] += gauss[i] * t[i / n / n];
    }
    for (int k = 0; k < 3; ++k) {
        const double units = moment[k] / square / (slope_unit * width);
        fit.slope[k] = int(std::clamp(std::round(units), -127., 127.));
    }
    return fit;
}

int round_offset(double value, double domain, bool down) {
    const double units = value / (offset_unit * domain);
    return int(std::clamp(down ? std::floor(units) : std::round(units), -32768., 32767.));
}

struct Encoded {
    std::array<unsigned char, 6> header{};
    std::vector<unsigned char> codes;
    bool fits = true;
};

Encoded encode(const Fit& fit, unsigned char kind, double domain, double width) {
    const auto& layout = layouts()[kind];
    Encoded result;
    auto put = [&](int offset, int step) {
        unsigned at = 0;
        result.header[at++] = static_cast<unsigned char>(offset & 255);
        result.header[at++] = static_cast<unsigned char>((offset >> 8) & 255);
        if (layout.cells) {
            result.header[at++] = static_cast<unsigned char>(step);
        }
        if (layout.cells != 1) {
            for (int s : fit.slope) {
                result.header[at++] = static_cast<unsigned char>(s & 255);
            }
        }
    };
    if (layout.cells == 0) {
        const int offset = round_offset(fit.mean, domain, false);
        put(offset, 0);
        result.fits = std::abs(offset * offset_unit * domain - fit.mean) <= domain * offset_unit;
        return result;
    }
    const unsigned n = layout.cells + 1;
    std::vector<double> residual = fit.samples;
    if (layout.cells != 1) {
        for (std::size_t i = 0; i < residual.size(); ++i) {
            const std::array<std::size_t, 3> at{i % n, i / n % n, i / n / n};
            for (int k = 0; k < 3; ++k) {
                residual[i] -= fit.slope[k] * slope_unit * width * (double(at[k]) / (n - 1) - .5);
            }
        }
    }
    const auto [lo, hi] = std::minmax_element(residual.begin(), residual.end());
    const int offset = round_offset(*lo, domain, true);
    const double base = offset * offset_unit * domain;
    const double top = (1u << layout.bits) - 1;
    // Round the step up so that the range always reaches the largest sample.
    const double needed = (*hi - base) / (top * domain);
    const auto& steps = step_table();
    int step = 255;
    while (step > 0 && steps[step] < needed) {
        --step;
    }
    put(offset, step);
    result.fits = base <= *lo && steps[step] >= needed;
    result.codes.reserve(residual.size());
    for (double r : residual) {
        const double code = std::round((r - base) / (steps[step] * domain));
        result.codes.push_back(static_cast<unsigned char>(std::clamp(code, 0., top)));
    }
    return result;
}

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
    domain.validate();
    if (options.max_depth > 12 || options.full_depth > std::min(5u, options.max_depth) ||
        options.max_resolution < (1u << options.full_depth) || options.max_resolution > 128 ||
        options.parents_per_level > 65536 || fit.empty()) {
        throw std::invalid_argument("Invalid brick settings");
    }
    for (const auto& s : fit) {
        if (!domain.contains(s.point) || !std::isfinite(s.distance)) {
            throw std::invalid_argument("Invalid brick fitting sample");
        }
    }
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
            if (depth <= options.full_depth ? (cells << depth) > options.max_resolution
                                            : cells > 4 || cells == 3) {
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
        std::size_t bit = 8 * (at + layout.header);
        for (unsigned code : encoded.codes) {
            const unsigned value = code << (bit % 8);
            data_[bit / 8] = static_cast<unsigned char>(data_[bit / 8] | (value & 255));
            if (value >> 8) {
                data_[bit / 8 + 1] = static_cast<unsigned char>(value >> 8);
            }
            bit += layout.bits;
        }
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
