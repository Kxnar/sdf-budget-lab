#include "sdf/brick_solver.hpp"
#include "brick_codec.hpp"
#include <map>
#include <tuple>

namespace sdf {
using namespace detail;

namespace {
constexpr unsigned lanes = 8, side_count = cell_menu.size() - 1;
constexpr double infinity = std::numeric_limits<double>::infinity();
constexpr std::uint32_t none = 0xffffffffu;

using Lanes = std::array<double, lanes>;

// Tensor least squares, with every sum in the order of Projection::operator().
// Working on a whole output row at a time lets the compiler use vector code.
class Projector {
    std::size_t from_, to_;
    std::vector<double> columns_;
    std::vector<double> scratch_;

    template <std::size_t From, std::size_t To>
    void pass(const double* in, std::size_t rows, double* out) const {
        const std::size_t from = From ? From : from_, to = To ? To : to_;
        std::array<double, To ? To : 65> sum;
        for (std::size_t r = 0; r < rows; ++r) {
            std::fill_n(sum.begin(), to, 0.);
            for (std::size_t j = 0; j < from; ++j) {
                const double v = in[r * from + j];
                const double* column = &columns_[j * to];
                for (std::size_t i = 0; i < to; ++i) {
                    sum[i] += column[i] * v;
                }
            }
            for (std::size_t i = 0; i < to; ++i) {
                out[i * rows + r] = sum[i];
            }
        }
    }

    template <std::size_t From, std::size_t To> void run(const double* in, double* out) {
        pass<From, To>(in, from_ * from_, scratch_.data());
        double* second = scratch_.data() + from_ * from_ * to_;
        pass<From, To>(scratch_.data(), from_ * to_, second);
        pass<From, To>(second, to_ * to_, out);
    }

  public:
    explicit Projector(unsigned cells)
        : from_(2 * cells), to_(cells + 1), columns_(from_ * to_),
          scratch_(from_ * to_ * (from_ + to_)) {
        const auto& matrix = projection(cells).matrix;
        for (std::size_t j = 0; j < from_; ++j) {
            for (std::size_t i = 0; i < to_; ++i) {
                columns_[j * to_ + i] = matrix[i * from_ + j];
            }
        }
    }

    void operator()(const double* in, double* out) {
        switch (to_) {
        case 2:
            return run<2, 2>(in, out);
        case 3:
            return run<4, 3>(in, out);
        case 5:
            return run<8, 5>(in, out);
        default:
            return run<0, 0>(in, out);
        }
    }
};

struct Quantized {
    int offset{};
    std::array<int, lanes> step{};
    std::array<bool, lanes> fits{};
};

struct Node {
    Box box;
    std::array<std::uint32_t, 3> at{};
    std::uint32_t first_child{}, start{}, count{};
    // Index of this node's first entry in the slot table, one per brick side.
    std::uint32_t slots{};
    double plane_loss = infinity, score{};
    unsigned char depth{};
};

// All bit depths of one side at one node.
struct Layouts {
    std::array<double, bit_choices> loss{};
    std::uint32_t node{};
    unsigned side{};
    // The fit that the payload is written from.
    std::vector<double> samples;
    std::array<int, 3> slope{};
    double mean{};
};

struct State {
    std::uint32_t bytes{};
    double loss{};
    // For a partial branch, the state it extends and the child state it adds.
    std::uint32_t previous = none, child = none;
    unsigned char kind{};
};
} // namespace

struct BrickSolver::Impl {
    Distance oracle;
    BrickOptions options;
    Box domain;
    double scale;
    std::vector<Vec3> points;
    std::vector<double> truth;
    // Fitting samples of each node, in the caller's order.
    std::vector<std::vector<std::uint32_t>> ids;
    std::vector<Node> nodes;
    std::vector<std::uint32_t> slot_table;
    std::vector<Layouts> fitted;
    std::map<unsigned, std::vector<double>> lattices;
    std::vector<std::vector<unsigned>> sides;
    std::vector<Projector> projectors;
    std::array<std::vector<double>, side_count> nodes_1d;
    std::size_t calls{}, available{};
    std::vector<double> gauss, codes;
    std::vector<Vec3> local_points;

    // The relaxed optimum at one price, computed only where it is asked for.
    double price{};
    std::uint32_t epoch{};
    std::vector<double> value;
    std::vector<std::uint32_t> seen;
    std::vector<unsigned char> choice;

    // Prices already tried, with the size and loss of their relaxed optimum.
    struct Point {
        double price{}, loss{};
        std::size_t bytes{};
    };

    std::vector<Point> history;

    static unsigned side_kind(unsigned side) {
        return first_brick + side * bit_choices;
    }

    static double smallest(unsigned side) {
        return double(layout_table[side_kind(side)].bytes);
    }

    Impl(Distance f, const Samples& fit, BrickOptions o, Box box)
        : oracle(std::move(f)), options(o), domain(box), scale(box.scale()) {
        check_brick_input(fit, options, domain);
        for (const auto& s : fit) {
            points.push_back(s.point);
            truth.push_back(s.distance);
        }
        for (unsigned side = 0; side < side_count; ++side) {
            const unsigned cells = cell_menu[side];
            projectors.emplace_back(cells);
            for (unsigned i = 0; i < 2 * cells; ++i) {
                nodes_1d[side].push_back((i / 2 + .5 + (i % 2 ? .5 : -.5) / std::sqrt(3.)) / cells);
            }
        }
        for (unsigned depth = 0; depth <= options.max_depth; ++depth) {
            sides.emplace_back();
            for (unsigned side = 0; side < side_count; ++side) {
                if (brick_side_allowed(options, depth, cell_menu[side])) {
                    sides.back().push_back(side);
                }
            }
        }
        split_levels();
        value.resize(nodes.size());
        seen.resize(nodes.size());
        choice.resize(nodes.size());
    }

    void split_levels() {
        ids.emplace_back(points.size());
        std::iota(ids[0].begin(), ids[0].end(), 0u);
        Node root;
        root.box = domain;
        root.count = std::uint32_t(points.size());
        std::vector<std::uint32_t> level{add(root)};
        for (unsigned depth = 0; depth < options.max_depth; ++depth) {
            if (depth >= options.full_depth) {
                keep_largest_scores(level);
            }
            std::vector<std::uint32_t> next, order;
            next.reserve(8 * level.size());
            order.reserve(ids[depth].size());
            for (const auto v : level) {
                const Node parent = nodes[v];
                nodes[v].first_child = std::uint32_t(nodes.size());
                const auto* first = ids[depth].data() + parent.start;
                std::array<std::uint32_t, 8> count{};
                std::vector<unsigned char>& octants = octant_scratch;
                octants.resize(parent.count);
                for (std::uint32_t i = 0; i < parent.count; ++i) {
                    octants[i] = static_cast<unsigned char>(parent.box.octant(points[first[i]]));
                    ++count[octants[i]];
                }
                std::array<std::uint32_t, 8> at{};
                auto start = std::uint32_t(order.size());
                for (unsigned c = 0; c < 8; ++c) {
                    at[c] = start;
                    start += count[c];
                }
                order.resize(start);
                const auto starts = at;
                for (std::uint32_t i = 0; i < parent.count; ++i) {
                    order[at[octants[i]]++] = first[i];
                }
                pending.clear();
                for (unsigned c = 0; c < 8; ++c) {
                    Node child;
                    child.box = parent.box.child(c);
                    child.at = {2 * parent.at[0] + (c & 1), 2 * parent.at[1] + ((c >> 1) & 1),
                                2 * parent.at[2] + (c >> 2)};
                    child.depth = static_cast<unsigned char>(depth + 1);
                    child.start = starts[c];
                    child.count = count[c];
                    pending.push_back(child);
                }
                for (const auto& child : pending) {
                    next.push_back(std::uint32_t(nodes.size()));
                    nodes.push_back(child);
                }
            }
            ids.push_back(std::move(order));
            for (const auto v : next) {
                prepare(v);
            }
            level = std::move(next);
        }
    }

    std::vector<unsigned char> octant_scratch;
    std::vector<Node> pending;

    std::uint32_t add(const Node& node) {
        nodes.push_back(node);
        prepare(std::uint32_t(nodes.size() - 1));
        return std::uint32_t(nodes.size() - 1);
    }

    void keep_largest_scores(std::vector<std::uint32_t>& level) const {
        level.erase(
            std::remove_if(level.begin(), level.end(), [&](auto v) { return nodes[v].score == 0; }),
            level.end());
        const auto keep = std::min(options.parents_per_level, level.size());
        std::partial_sort(level.begin(), level.begin() + std::ptrdiff_t(keep), level.end(),
                          [&](auto a, auto b) {
                              const double x = nodes[a].score, y = nodes[b].score;
                              return x > y || (x == y && a < b);
                          });
        level.resize(keep);
    }

    // Reserve the node's slots and fit the single cell that ranks it.
    void prepare(std::uint32_t v) {
        auto& node = nodes[v];
        node.slots = std::uint32_t(slot_table.size());
        slot_table.resize(slot_table.size() + sides[node.depth].size(), none);
        available += sides[node.depth].size();
        if (!node.count) {
            return;
        }
        const auto& single = layouts_at(v, 0);
        nodes[v].score = nodes[v].plane_loss < infinity ? nodes[v].plane_loss : 0;
        for (double loss : single.loss) {
            if (loss < infinity) {
                nodes[v].score = loss;
            }
        }
    }

    void sample_box(const Box& box, unsigned side) {
        const auto& t = nodes_1d[side];
        const auto n = t.size();
        gauss.resize(n * n * n);
        const Vec3 d = box.hi - box.lo;
        std::size_t i = 0;
        for (std::size_t z = 0; z < n; ++z) {
            for (std::size_t y = 0; y < n; ++y) {
                for (std::size_t x = 0; x < n; ++x) {
                    gauss[i++] =
                        finite_distance(oracle, {box.lo.x + d.x * t[x], box.lo.y + d.y * t[y],
                                                 box.lo.z + d.z * t[z]});
                }
            }
        }
        calls += gauss.size();
    }

    // The full depths share lattices, exactly as BrickTree samples them.
    void sample_lattice(const Node& node, unsigned side) {
        const unsigned cells = cell_menu[side], resolution = cells << node.depth;
        auto& lattice = lattices[resolution];
        if (lattice.empty()) {
            lattice = gauss_samples(oracle, domain, resolution);
            calls += lattice.size();
        }
        const std::size_t n = 2 * cells, width = 2 * resolution;
        gauss.resize(n * n * n);
        for (std::size_t z = 0; z < n; ++z) {
            for (std::size_t y = 0; y < n; ++y) {
                const auto row = width * (width * (node.at[2] * n + z) + node.at[1] * n + y);
                std::copy_n(&lattice[row + node.at[0] * n], n, &gauss[n * (n * z + y)]);
            }
        }
    }

    // The plane of fit_leaf, with the same order of additions.
    void fit_plane(Layouts& result, unsigned side, double width) const {
        const std::size_t n = 2 * cell_menu[side];
        std::array<double, 128> t;
        double square = 0;
        for (std::size_t i = 0; i < n; ++i) {
            t[i] = nodes_1d[side][i] - .5;
            square += t[i] * t[i] * n * n;
        }
        double x = 0, y = 0, z = 0, sum = 0;
        for (std::size_t i = 0, c = 0; c < n; ++c) {
            for (std::size_t b = 0; b < n; ++b) {
                for (std::size_t a = 0; a < n; ++a, ++i) {
                    const double g = gauss[i];
                    sum += g;
                    x += g * t[a];
                    y += g * t[b];
                    z += g * t[c];
                }
            }
        }
        result.mean = sum / double(gauss.size());
        const std::array<double, 3> moment{x, y, z};
        for (int k = 0; k < 3; ++k) {
            const double units = moment[k] / square / (slope_unit * width);
            result.slope[k] = int(std::clamp(std::round(units), -127., 127.));
        }
    }

    // encode() for every bit depth at once. Codes stay as doubles, one lane each.
    Quantized quantize(const Layouts& fit, double width) {
        const unsigned cells = cell_menu[fit.side];
        const std::size_t n = cells + 1;
        codes.resize(fit.samples.size() * lanes);
        residual.assign(fit.samples.begin(), fit.samples.end());
        if (cells != 1) {
            std::array<std::array<double, 65>, 3> drop;
            for (int k = 0; k < 3; ++k) {
                for (std::size_t i = 0; i < n; ++i) {
                    drop[k][i] = fit.slope[k] * slope_unit * width * (double(i) / (n - 1) - .5);
                }
            }
            for (std::size_t i = 0, z = 0; z < n; ++z) {
                for (std::size_t y = 0; y < n; ++y) {
                    for (std::size_t x = 0; x < n; ++x, ++i) {
                        residual[i] = residual[i] - drop[0][x] - drop[1][y] - drop[2][z];
                    }
                }
            }
        }
        const auto [lo, hi] = std::minmax_element(residual.begin(), residual.end());
        Quantized q;
        q.offset = round_offset(*lo, scale, true);
        const double base = q.offset * offset_unit * scale;
        Lanes unit, top;
        const auto& steps = step_table();
        for (unsigned l = 0; l < lanes; ++l) {
            const unsigned bits = std::min(max_bits, min_bits + l);
            top[l] = (1u << bits) - 1;
            const double needed = (*hi - base) / (top[l] * scale);
            // The table decreases, so this is the last step that is large enough.
            const auto end = std::partition_point(steps.begin() + 1, steps.end(),
                                                  [&](double s) { return !(s < needed); });
            q.step[l] = int(end - steps.begin()) - 1;
            q.fits[l] = base <= *lo && steps[q.step[l]] >= needed;
            unit[l] = steps[q.step[l]] * scale;
        }
        if (q.fits == std::array<bool, lanes>{}) {
            return q;
        }
        for (std::size_t i = 0; i < residual.size(); ++i) {
            const double r = residual[i] - base;
            double* out = &codes[i * lanes];
            for (unsigned l = 0; l < lanes; ++l) {
                // Round half up, which is std::round for values from zero to 256.
                const double exact = std::min(r / unit[l], 256.);
                const double whole = double(int(exact));
                out[l] = std::min(whole + (exact - whole >= .5 ? 1. : 0.), top[l]);
            }
        }
        return q;
    }

    std::vector<double> residual;

    // The summed squared error of every bit depth, as fitting_loss() adds it.
    void measure(Layouts& result, const Quantized& q, double width) {
        const auto& node = nodes[result.node];
        const unsigned cells = cell_menu[result.side];
        Header header;
        header.offset = std::int16_t(q.offset) * offset_unit * scale;
        if (cells != 1) {
            for (int k = 0; k < 3; ++k) {
                header.slope[k] = result.slope[k] * slope_unit * width;
            }
        }
        Lanes unit, loss{};
        for (unsigned l = 0; l < lanes; ++l) {
            unit[l] = step_table()[q.step[l]] * scale;
        }
        const auto* id = ids[node.depth].data() + node.start;
        const Vec3 d = node.box.hi - node.box.lo;
        for (std::uint32_t i = 0; i < node.count; ++i) {
            const Vec3 p = points[id[i]];
            const Vec3 u{(p.x - node.box.lo.x) / d.x, (p.y - node.box.lo.y) / d.y,
                         (p.z - node.box.lo.z) / d.z};
            const Stencil s(u, cells);
            const double plane = header.plane(u), want = truth[id[i]];
            const double *a = &codes[s.base * lanes], *b = a + std::size_t(s.dy) * lanes;
            const double *c = a + std::size_t(s.dz) * lanes, *e = b + std::size_t(s.dz) * lanes;
            for (unsigned l = 0; l < lanes; ++l) {
                const double r0 = a[l] + (a[l + lanes] - a[l]) * s.t.x;
                const double r1 = b[l] + (b[l + lanes] - b[l]) * s.t.x;
                const double r2 = c[l] + (c[l + lanes] - c[l]) * s.t.x;
                const double r3 = e[l] + (e[l + lanes] - e[l]) * s.t.x;
                const double low = r0 + (r1 - r0) * s.t.y, high = r2 + (r3 - r2) * s.t.y;
                const double blended = low + (high - low) * s.t.z;
                const double error = (plane + unit[l] * blended - want) / scale;
                loss[l] += error * error;
            }
        }
        for (unsigned b = 0; b < bit_choices; ++b) {
            result.loss[b] = q.fits[b] ? loss[b] : infinity;
            if (q.fits[b] && !std::isfinite(loss[b])) {
                throw std::invalid_argument("Brick fitting loss overflow");
            }
        }
    }

    double plane_loss(const Layouts& single, double width) const {
        const auto& node = nodes[single.node];
        Header header;
        const int offset = round_offset(single.mean, scale, false);
        header.offset = std::int16_t(offset) * offset_unit * scale;
        if (std::abs(header.offset - single.mean) > scale * offset_unit) {
            return infinity;
        }
        for (int k = 0; k < 3; ++k) {
            header.slope[k] = single.slope[k] * slope_unit * width;
        }
        double loss = 0;
        const auto* id = ids[node.depth].data() + node.start;
        for (std::uint32_t i = 0; i < node.count; ++i) {
            const double error =
                (header.plane(local(node.box, points[id[i]])) - truth[id[i]]) / scale;
            loss += error * error;
        }
        return loss;
    }

    double width_of(const Node& node) const {
        return std::ldexp(scale, -int(node.depth));
    }

    // Fit one side at a node, or return the fit already made.
    const Layouts& layouts_at(std::uint32_t v, std::size_t index) {
        const auto slot = nodes[v].slots + index;
        if (slot_table[slot] != none) {
            return fitted[slot_table[slot]];
        }
        const Node& node = nodes[v];
        const unsigned side = sides[node.depth][index];
        const bool shared = node.depth <= options.full_depth;
        const double width = width_of(node);
        Layouts result;
        result.node = v;
        result.side = side;
        if (shared) {
            sample_lattice(node, side);
        } else {
            sample_box(node.box, side);
        }
        const std::size_t n = cell_menu[side] + 1;
        result.samples.resize(n * n * n);
        projectors[side](gauss.data(), result.samples.data());
        fit_plane(result, side, width);
        measure(result, quantize(result, width), width);
        if (side == 0) {
            nodes[v].plane_loss = plane_loss(result, width);
        }
        if (shared) {
            // BrickField samples the cell itself, which can round differently.
            // Refit from there if this layout is ever written.
            result.samples.clear();
            result.samples.shrink_to_fit();
        }
        slot_table[slot] = std::uint32_t(fitted.size());
        fitted.push_back(std::move(result));
        return fitted.back();
    }

    // Without fitting points every layout has zero loss. BrickTree then keeps
    // whichever five-byte layout its sort leaves first: the plane if ties are
    // ordered. Otherwise that is the plane in lists of up to sixteen layouts and
    // the two-bit single cell in longer ones.
    unsigned char empty_kind(const Node& node) const {
        const auto count = 1 + sides[node.depth].size() * bit_choices;
        return count > 16 && !options.ordered_ties ? static_cast<unsigned char>(first_brick)
                                                   : static_cast<unsigned char>(plane_kind);
    }

    // Smallest loss + price * bytes over the prunings of v. The loss is never
    // negative, so a layout whose bytes alone cost too much need not be fitted.
    double relaxed(std::uint32_t v) {
        if (seen[v] == epoch) {
            return value[v];
        }
        const Node node = nodes[v];
        double best = infinity;
        unsigned char kind = 0;
        if (!node.count) {
            best = price * double(plane_bytes);
            kind = empty_kind(node);
        } else {
            const auto consider = [&](std::size_t index) {
                const unsigned side = sides[node.depth][index];
                if (price * smallest(side) >= best) {
                    return;
                }
                const auto& fit = layouts_at(v, index);
                for (unsigned b = 0; b < bit_choices; ++b) {
                    const unsigned k = side_kind(side) + b;
                    const double cost = fit.loss[b] + price * double(layout_table[k].bytes);
                    if (cost < best) {
                        best = cost;
                        kind = static_cast<unsigned char>(k);
                    }
                }
            };
            best = node.plane_loss + price * double(plane_bytes);
            kind = plane_kind;
            consider(0);
            const auto split = [&] {
                const double cost = node.first_child ? branch(node.first_child, best) : infinity;
                if (cost < best) {
                    best = cost;
                    kind = brick_branch;
                }
            };
            // Try the cheaper source of a good value first. Deep bricks need new
            // distance samples, while their children were fitted already.
            const bool deep = node.depth > options.full_depth;
            if (deep) {
                split();
            }
            for (std::size_t i = 1; i < sides[node.depth].size(); ++i) {
                consider(i);
            }
            if (!deep) {
                split();
            }
            if (!(best < infinity)) {
                throw std::invalid_argument("Brick values exceed the header range");
            }
        }
        seen[v] = epoch;
        value[v] = best;
        choice[v] = kind;
        return best;
    }

    // Cost of splitting into these eight children, or infinity above the limit.
    double branch(std::uint32_t first, double limit) {
        const double least = price * double(plane_bytes);
        double cost = price * double(branch_bytes);
        for (unsigned c = 0; c < 8; ++c) {
            if (cost + (8 - c) * least > limit) {
                return infinity;
            }
            cost += relaxed(first + c);
        }
        return cost;
    }

    double loss_of(std::uint32_t v, unsigned char kind) {
        if (!nodes[v].count) {
            return 0;
        }
        if (kind == plane_kind) {
            return nodes[v].plane_loss;
        }
        const unsigned side = (kind - first_brick) / bit_choices;
        const auto& list = sides[nodes[v].depth];
        const auto index = std::size_t(std::find(list.begin(), list.end(), side) - list.begin());
        return layouts_at(v, index).loss[(kind - first_brick) % bit_choices];
    }

    Point relax_at(double p) {
        price = p;
        ++epoch;
        relaxed(0);
        Point point{p, 0, 1};
        std::vector<std::uint32_t> stack{0};
        while (!stack.empty()) {
            const auto v = stack.back();
            stack.pop_back();
            point.bytes += layout_table[choice[v]].bytes;
            if (choice[v] == brick_branch) {
                for (unsigned c = 0; c < 8; ++c) {
                    stack.push_back(nodes[v].first_child + c);
                }
            } else {
                point.loss += loss_of(v, choice[v]);
            }
        }
        const auto at = std::lower_bound(history.begin(), history.end(), p,
                                         [](const Point& a, double x) { return a.price < x; });
        history.insert(at, point);
        return point;
    }

    // Tables of the capped knapsack. Each lists undominated (bytes, loss) pairs.
    struct Table {
        std::array<std::vector<State>, 8> partial;
        std::vector<State> states;
        std::uint32_t node{};
        std::array<std::uint32_t, 8> children{};
    };

    std::vector<Table> tables;
    std::vector<State> merged;

    void undominated(std::vector<State>& states) const {
        const bool ordered = options.ordered_ties;
        std::sort(states.begin(), states.end(), [=](const State& a, const State& b) {
            if (a.bytes != b.bytes || a.loss != b.loss || !ordered) {
                return a.bytes < b.bytes || (a.bytes == b.bytes && a.loss < b.loss);
            }
            return std::tie(a.kind, a.previous, a.child) < std::tie(b.kind, b.previous, b.child);
        });
        double best = infinity;
        std::size_t kept = 0;
        for (const auto& s : states) {
            if (s.loss < best) {
                best = s.loss;
                states[kept++] = s;
            }
        }
        states.resize(kept);
    }

    // States of v whose cost above its relaxed optimum is at most the slack.
    // Anything above it belongs to a solution outside the current gap.
    std::uint32_t tabulate(std::uint32_t v, double slack, std::size_t cap) {
        const Node node = nodes[v];
        const double base = relaxed(v), limit = base + slack;
        Table table;
        table.node = v;
        if (!node.count) {
            table.states.push_back({std::uint32_t(plane_bytes), 0, none, none, empty_kind(node)});
        } else {
            if (node.first_child) {
                const double cost = branch(node.first_child, limit);
                if (cost <= limit) {
                    split(table, node.first_child, limit - cost, cap);
                }
            }
            const auto add = [&](unsigned kind, double loss) {
                const auto bytes = layout_table[kind].bytes;
                if (bytes < cap && loss + price * double(bytes) <= limit) {
                    table.states.push_back(
                        {std::uint32_t(bytes), loss, none, none, static_cast<unsigned char>(kind)});
                }
            };
            add(plane_kind, node.plane_loss);
            for (std::size_t i = 0; i < sides[node.depth].size(); ++i) {
                const unsigned side = sides[node.depth][i];
                if (price * smallest(side) <= limit) {
                    const auto& fit = layouts_at(v, i);
                    for (unsigned b = 0; b < bit_choices; ++b) {
                        add(side_kind(side) + b, fit.loss[b]);
                    }
                }
            }
            undominated(table.states);
        }
        tables.push_back(std::move(table));
        return std::uint32_t(tables.size() - 1);
    }

    void split(Table& table, std::uint32_t first, double slack, std::size_t cap) {
        for (unsigned c = 0; c < 8; ++c) {
            table.children[c] = tabulate(first + c, slack, cap);
        }
        std::vector<State> current{{std::uint32_t(branch_bytes), 0, none, none, brick_branch}};
        double base = price * double(branch_bytes);
        for (unsigned c = 0; c < 8; ++c) {
            const auto& child = tables[table.children[c]].states;
            base += relaxed(first + c);
            merged.clear();
            for (std::uint32_t i = 0; i < current.size(); ++i) {
                for (std::uint32_t j = 0; j < child.size(); ++j) {
                    const auto bytes = current[i].bytes + child[j].bytes;
                    const double loss = current[i].loss + child[j].loss;
                    if (bytes < cap && loss + price * double(bytes) - base <= slack) {
                        merged.push_back({bytes, loss, i, j, brick_branch});
                    }
                }
            }
            undominated(merged);
            current = merged;
            table.partial[c] = merged;
        }
        table.states = std::move(current);
        for (std::uint32_t i = 0; i < table.states.size(); ++i) {
            table.states[i].previous = i;
        }
    }

    // Bracket the cap between two prices, then walk the lower hull of the
    // relaxed trade-off until no vertex lies between them.
    std::pair<Point, Point> bracket(std::size_t cap) {
        const Point* over = nullptr;
        const Point* under = nullptr;
        const auto search = [&] {
            over = under = nullptr;
            for (const auto& p : history) {
                if (p.bytes > cap) {
                    over = &p;
                } else if (!under) {
                    under = &p;
                }
            }
        };
        if (history.empty()) {
            relax_at(nodes[0].plane_loss < infinity ? nodes[0].plane_loss / 1024 + 1e-12 : 1.);
        }
        for (search(); !under; search()) {
            const double next = history.back().price * 4;
            if (!(next < 1e12)) {
                throw std::invalid_argument("Brick budget too small");
            }
            relax_at(next);
        }
        for (; !over && history.front().price > 0; search()) {
            // The size falls roughly as a power of the price. Aim a little past.
            const auto& p = history.front();
            const double ratio = double(p.bytes) / double(cap);
            const double next = p.price * std::clamp(.8 * ratio * ratio, .05, .8);
            relax_at(next < 1e-18 ? 0 : next);
        }
        if (!over) {
            return {history.front(), history.front()};
        }
        for (;;) {
            const Point a = *over, b = *under;
            const double next = (b.loss - a.loss) / (double(a.bytes) - double(b.bytes));
            if (!(next > a.price && next < b.price)) {
                return {a, b};
            }
            const auto middle = relax_at(next);
            const double line = a.loss + next * double(a.bytes);
            search();
            if (middle.bytes == a.bytes || middle.bytes == b.bytes ||
                middle.loss + next * double(middle.bytes) >= line * (1 - 1e-13)) {
                return {a, b};
            }
        }
    }

    // Payload writing. The records and their order match BrickField's writer.
    std::map<std::pair<std::uint32_t, unsigned>, Layouts> written;

    const Layouts& fit_to_write(std::uint32_t v, unsigned side) {
        const Node& node = nodes[v];
        const auto& list = sides[node.depth];
        const auto index = std::size_t(std::find(list.begin(), list.end(), side) - list.begin());
        const auto slot = slot_table[node.slots + index];
        if (slot != none && !fitted[slot].samples.empty()) {
            return fitted[slot];
        }
        const auto found = written.find({v, side});
        if (found != written.end()) {
            return found->second;
        }
        Layouts fit;
        fit.node = v;
        fit.side = side;
        sample_box(node.box, side);
        const std::size_t n = cell_menu[side] + 1;
        fit.samples.resize(n * n * n);
        projectors[side](gauss.data(), fit.samples.data());
        fit_plane(fit, side, node.box.scale());
        return written.emplace(std::make_pair(v, side), std::move(fit)).first->second;
    }

    void write_leaf(std::uint32_t v, unsigned char kind, unsigned char* out) {
        const auto& layout = layout_table[kind];
        const unsigned side = kind == plane_kind ? 0 : (kind - first_brick) / bit_choices;
        const auto& stored = fit_to_write(v, side);
        const double width = nodes[v].box.scale();
        const Fit fit{layout.cells, stored.samples, stored.slope, stored.mean};
        const auto encoded = encode(fit, kind, scale, width);
        std::copy_n(encoded.header.begin(), layout.header, out);
        pack_codes(encoded.codes, layout.bits, out + layout.header);
    }

    std::vector<unsigned char> write(const std::vector<std::pair<std::uint32_t, unsigned char>>& at,
                                     std::size_t bytes) {
        std::vector<unsigned char> data(bytes);
        data[0] = at[0].second;
        std::size_t record = 1, end = 1 + layout_table[at[0].second].bytes, child = 1;
        for (const auto& [v, kind] : at) {
            if (kind == brick_branch) {
                for (unsigned c = 0; c < 4; ++c) {
                    data[record + 8 + c] = static_cast<unsigned char>(end >> (8 * c));
                }
                for (unsigned c = 0; c < 8; ++c, ++child) {
                    data[record + c] = at[child].second;
                    end += layout_table[at[child].second].bytes;
                }
            } else {
                write_leaf(v, kind, &data[record]);
            }
            record += layout_table[kind].bytes;
        }
        return data;
    }

    BrickSolution solve(std::size_t payload_bytes) {
        if (payload_bytes < 1 + plane_bytes) {
            throw std::invalid_argument("Brick budget too small");
        }
        const auto cap = std::min<std::size_t>(payload_bytes, none / 2);
        const auto [over, under] = bracket(cap);
        // The two hull vertices around the cap lie on one line. Its price gives
        // the best lower bound.
        price = over.bytes > under.bytes
                    ? (under.loss - over.loss) / (double(over.bytes) - double(under.bytes))
                    : under.price;
        ++epoch;
        const double bound = relaxed(0) - price * double(cap - 1);
        const double full_gap = std::max(0., under.loss - bound) + 1e-12 * (1 + under.loss);
        std::size_t states = 0;
        std::uint32_t root = 0;
        const double start = price > 0 ? std::min(full_gap, first_gap * price) : full_gap;
        for (double gap = start;; gap = std::min(full_gap, 4 * gap)) {
            tables.clear();
            root = tabulate(0, gap, cap);
            for (const auto& table : tables) {
                states += table.states.size();
            }
            // A solution within the gap is optimal: a better one would lie closer
            // to the bound and would have been kept too.
            const auto& found = tables[root].states;
            if (gap == full_gap || (!found.empty() && found.back().loss - bound <= gap)) {
                break;
            }
        }
        if (tables[root].states.empty()) {
            throw std::logic_error("Brick bound removed every solution");
        }
        const auto best = tables[root].states.back();
        // Breadth first, as the payload is stored.
        std::vector<std::pair<std::uint32_t, unsigned char>> order;
        std::vector<std::pair<std::uint32_t, std::uint32_t>> queue{
            {root, std::uint32_t(tables[root].states.size() - 1)}};
        for (std::size_t next = 0; next < queue.size(); ++next) {
            const auto [t, i] = queue[next];
            const auto& table = tables[t];
            const auto& state = table.states[i];
            order.push_back({table.node, state.kind});
            if (state.kind == brick_branch) {
                std::array<std::uint32_t, 8> picked;
                for (unsigned c = 8, at = state.previous; c-- > 0;) {
                    picked[c] = table.partial[c][at].child;
                    at = table.partial[c][at].previous;
                }
                for (unsigned c = 0; c < 8; ++c) {
                    queue.push_back({table.children[c], picked[c]});
                }
            }
        }
        return {BrickField(write(order, 1 + best.bytes), domain), best.loss, bound, states};
    }

    // Initial gap in bytes at the current price. Any positive value is correct.
    static constexpr double first_gap = 1;
};

BrickSolver::BrickSolver(Distance oracle, const Samples& fit, BrickOptions options, Box box)
    : impl_(std::make_unique<Impl>(std::move(oracle), fit, options, box)) {}

BrickSolver::~BrickSolver() = default;
BrickSolver::BrickSolver(BrickSolver&&) noexcept = default;
BrickSolver& BrickSolver::operator=(BrickSolver&&) noexcept = default;

BrickSolution BrickSolver::solve(std::size_t payload_bytes) {
    return impl_->solve(payload_bytes);
}

void BrickSolver::prepare(std::size_t smallest, std::size_t largest) {
    if (smallest > largest) {
        throw std::invalid_argument("Invalid brick budget range");
    }
    for (double cap = double(largest);; cap /= 1.5) {
        impl_->solve(std::max(smallest, std::size_t(cap)));
        if (cap <= double(smallest)) {
            break;
        }
    }
}

BrickSolverStats BrickSolver::stats() const {
    return {impl_->nodes.size(), impl_->calls, impl_->fitted.size(), impl_->available};
}
} // namespace sdf
