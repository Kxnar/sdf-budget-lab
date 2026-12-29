#include "sdf/brick_reader.hpp"
#include "brick_codec.hpp"
#include <type_traits>

namespace sdf {
using namespace detail;

namespace {
constexpr std::array<double, max_payload_depth + 1> make_powers() {
    std::array<double, max_payload_depth + 1> t{};
    double power = 1;
    for (auto& p : t) {
        p = power;
        power *= 2;
    }
    return t;
}

constexpr auto powers = make_powers();
constexpr std::uint64_t half = std::uint64_t{1} << 63;

constexpr std::array<double, 256> make_fade_slopes() {
    std::array<double, 256> t{};
    for (unsigned kind = plane_kind; kind < kind_count; ++kind) {
        t[kind] = .5 / reach_table[kind];
    }
    return t;
}

constexpr auto fade_slope = make_fade_slopes();
} // namespace

// Fixed-point coordinates in units of 2^-64 beside the real ones. The first bit is
// the side taken at the root, the next one the side taken in that child, and so on.
struct BrickReader::Point {
    Vec3 u;
    std::array<std::uint64_t, 3> path;

    static std::uint64_t fixed(double u) {
        return std::uint64_t(std::min(std::int64_t(u * 0x1p62), (std::int64_t{1} << 62) - 1)) << 2;
    }
};

// The weighted sum over the leaves in reach, and the last leaf that joined it.
struct BrickReader::Blend {
    double sum{}, total{};
    std::uint32_t at{};
    unsigned char kind{}, depth{};
};

// Derivatives of the numerator and denominator in unit-box coordinates.
struct BrickReader::GradientBlend : Blend {
    Vec3 dsum{}, dtotal{};
};

// A leaf and its place: `index` counts leaves of its own size from the domain's corner.
struct BrickReader::Leaf {
    Vec3 index;
    double power{}, width{};
    std::uint32_t at{};
    unsigned char kind{}, depth{};

    std::uint64_t corner(int k) const {
        return std::uint64_t(index[k]) << 1 << (63 - depth);
    }

    Vec3 inside(Vec3 u) const {
        return {u.x * power - index.x, u.y * power - index.y, u.z * power - index.z};
    }
};

BrickReader::BrickReader(BrickField field)
    : field_(std::move(field)), scale_(field_.domain().scale()) {
    const auto& data = field_.payload();
    if (data[0] != brick_branch) {
        return;
    }
    std::vector<std::size_t> records{1};
    for (std::size_t b = 0; b < records.size(); ++b) {
        const unsigned char* kinds = &data[records[b]];
        std::size_t at = read32(kinds + 8);
        Branch branch;
        for (unsigned c = 0; c < 8; ++c) {
            const bool split = kinds[c] == brick_branch;
            branch.child[c].kind = kinds[c];
            branch.child[c].at = std::uint32_t(split ? records.size() : at);
            if (split) {
                records.push_back(at);
            }
            at += layout_table[kinds[c]].bytes;
        }
        branches_.push_back(branch);
    }
    // From the leaves up: the largest reach across each of a node's six faces, in
    // units of its own width.
    using Faces = std::array<double, 6>;
    std::vector<Faces> faces(branches_.size());
    for (std::size_t b = branches_.size(); b-- > 0;) {
        auto& branch = branches_[b];
        Faces& own = faces[b];
        own.fill(0);
        for (unsigned c = 0; c < 8; ++c) {
            auto& child = branch.child[c];
            Faces reach;
            reach.fill(reach_table[child.kind]);
            if (child.kind == brick_branch) {
                reach = faces[child.at];
            }
            for (unsigned k = 0; k < 3; ++k) {
                const unsigned side = c >> k & 1;
                own[2 * k + side] = std::max(own[2 * k + side], reach[2 * k + side] / 2);
                // Rounded up, and one more because the point is rounded too.
                child.reach[k] = std::uint16_t(std::ceil(reach[2 * k + 1 - side] * 32768) + 1);
                branch.reach[k] = std::max(branch.reach[k], child.reach[k]);
            }
        }
    }
}

namespace {
inline double fade(Vec3 u, unsigned char kind, Vec3* gradient = nullptr) {
    // One well inside the leaf, a half on its faces, zero at the end of its reach.
    const double slope = fade_slope[kind];
    Vec3 w;
    for (int k = 0; k < 3; ++k) {
        w[k] = std::clamp(.5 + std::min(u[k], 1 - u[k]) * slope, 0., 1.);
    }
    if (gradient) {
        const auto derivative = [&](int k) {
            if (w[k] == 0 || w[k] == 1) {
                return 0.;
            }
            return u[k] < .5 ? slope : -slope;
        };
        *gradient = {derivative(0) * w.y * w.z, derivative(1) * w.x * w.z,
                     derivative(2) * w.x * w.y};
    }
    return w.x * w.y * w.z;
}
} // namespace

// Adds the leaves in reach, in the order of BrickField::gather, so that sums round
// in the same way: neighbours that split off first, then the leaf the point is in.
template <class Accumulator>
void BrickReader::gather(const Point& p, unsigned depth, std::uint32_t at, unsigned char kind,
                         Accumulator& blend) const {
    struct Turn {
        std::uint32_t at;
        unsigned depth, home, near;
        std::array<std::uint32_t, 3> out;
    };

    std::array<Turn, max_payload_depth> turns;
    unsigned count = 0;
    std::uint64_t x = p.path[0] << depth, y = p.path[1] << depth, z = p.path[2] << depth;
    while (kind == brick_branch) {
        const Branch& branch = branches_[at];
        // Distance to each middle plane.
        const auto distance = [](std::uint64_t v) {
            return std::uint32_t(std::abs(std::int32_t(v >> 48) - 32768));
        };
        const std::uint32_t ox = distance(x), oy = distance(y), oz = distance(z);
        const unsigned near = unsigned(ox < branch.reach[0]) | unsigned(oy < branch.reach[1]) << 1 |
                              unsigned(oz < branch.reach[2]) << 2;
        const unsigned home = unsigned(x >> 63) | unsigned(y >> 63) << 1 | unsigned(z >> 63) << 2;
        turns[count] = {at, depth, home, near, {ox, oy, oz}};
        count += near != 0;
        at = branch.child[home].at;
        kind = branch.child[home].kind;
        x <<= 1;
        y <<= 1;
        z <<= 1;
        ++depth;
    }
    for (unsigned i = 0; i < count; ++i) {
        const Turn& turn = turns[i];
        for (unsigned flip = turn.near; flip; flip = (flip - 1) & turn.near) {
            const Child& child = branches_[turn.at].child[turn.home ^ flip];
            bool reached = true;
            for (unsigned k = 0; k < 3; ++k) {
                reached &= !(flip >> k & 1) | (turn.out[k] < child.reach[k]);
            }
            if (reached) {
                // Continue from the nearest point across the middle planes.
                Point next = p;
                const std::uint64_t bit = half >> turn.depth;
                for (unsigned k = 0; k < 3; ++k) {
                    if (flip >> k & 1) {
                        const auto middle = (p.path[k] & ~(bit - 1)) | bit;
                        next.path[k] = turn.home >> k & 1 ? middle - 1 : middle;
                    }
                }
                gather(next, turn.depth + 1, child.at, child.kind, blend);
            }
        }
    }
    // Scaling by a power of two and removing the leading bits are both exact, so
    // these are the coordinates that a walk in floating point would reach.
    const auto inside = [&](unsigned k) {
        return p.u[int(k)] * powers[depth] - double(std::int64_t(p.path[k] >> 1 >> (63 - depth)));
    };
    const Vec3 u{inside(0), inside(1), inside(2)};
    constexpr bool gradient = std::is_same_v<Accumulator, GradientBlend>;
    Vec3 dw, dv;
    const double weight = fade(u, kind, gradient ? &dw : nullptr);
    if (weight > 0) {
        const double value = leaf_value<gradient>(field_.payload(), at, kind, u, scale_,
                                                  scale_ / powers[depth], gradient ? &dv : nullptr);
        blend.sum += weight * value;
        blend.total += weight;
        if constexpr (gradient) {
            // A unit displacement in the box is 2^depth units in this leaf.
            blend.dsum = blend.dsum + (dv * weight + dw * value) * powers[depth];
            blend.dtotal = blend.dtotal + dw * powers[depth];
        }
    }
    blend.at = at;
    blend.kind = kind;
    blend.depth = static_cast<unsigned char>(depth);
}

BrickReader::Point BrickReader::locate(Vec3 p) const {
    if (!field_.domain().contains(p)) {
        throw std::out_of_range("Query outside brick domain");
    }
    const Vec3 u = local(field_.domain(), p);
    return {u, {Point::fixed(u.x), Point::fixed(u.y), Point::fixed(u.z)}};
}

BrickReader::Blend BrickReader::blend(const Point& p) const {
    Blend blend;
    const unsigned char kind = field_.payload()[0];
    gather(p, 0, kind == brick_branch ? 0 : 1, kind, blend);
    return blend;
}

double BrickReader::query_blended(Vec3 p) const {
    const Blend found = blend(locate(p));
    return found.sum / found.total;
}

BrickReader::Sample BrickReader::sample_blended(Vec3 p) const {
    GradientBlend found;
    const unsigned char kind = field_.payload()[0];
    gather(locate(p), 0, kind == brick_branch ? 0 : 1, kind, found);
    const double value = found.sum / found.total;
    // Differentiate the normalized blend, including the changing sum of weights.
    Vec3 gradient = (found.dsum - found.dtotal * value) * (1 / found.total);
    const Vec3 extent = field_.domain().hi - field_.domain().lo;
    for (int k = 0; k < 3; ++k) {
        gradient[k] /= extent[k];
    }
    return {value, gradient};
}

// A leaf and every leaf that can reach into it, with the box each one reaches.
struct BrickReader::Surroundings {
    // A leaf with more neighbours than this is read without a list.
    static constexpr std::size_t most = 64;

    Leaf home;
    // Any point in the leaf.
    std::array<std::uint64_t, 3> path{};
    std::size_t count = 0;
    std::array<std::array<std::int32_t, most>, 3> lo, hi;
    // The part of the leaf that no other one reaches.
    std::array<std::int32_t, 3> from, to;
    std::array<Leaf, most> leaves;
};

// Boxes are in units of 2^-31 and rounded outwards.
void BrickReader::list_neighbours(Surroundings& s, std::uint32_t at, Vec3 corner,
                                  unsigned char depth) const {
    const double width = 1 / powers[depth];
    const double size = 1 / s.home.power;
    for (unsigned c = 0; c < 8 && s.count <= s.most; ++c) {
        const Child& child = branches_[at].child[c];
        const Vec3 from{corner.x + (c & 1) * width, corner.y + (c >> 1 & 1) * width,
                        corner.z + (c >> 2) * width};
        const double reach = reach_table[child.kind] * width;
        bool meets = true;
        for (int k = 0; k < 3; ++k) {
            const double start = s.home.index[k] * size;
            meets &= from[k] - reach < start + size && from[k] + width + reach > start;
        }
        if (!meets) {
            continue;
        }
        if (child.kind == brick_branch) {
            list_neighbours(s, child.at, from, static_cast<unsigned char>(depth + 1));
        } else if (child.at != s.home.at) {
            if (s.count < s.most) {
                for (int k = 0; k < 3; ++k) {
                    const double lo = std::floor((from[k] - reach) * 0x1p31) - 1;
                    const double hi = std::ceil((from[k] + width + reach) * 0x1p31) + 1;
                    s.lo[std::size_t(k)][s.count] = std::int32_t(lo);
                    s.hi[std::size_t(k)][s.count] = std::int32_t(std::min(hi, 0x1p31 - 1));
                }
                s.leaves[s.count] = {from * (1 / width), 1 / width,  scale_ * width,
                                     child.at,           child.kind, depth};
            }
            ++s.count;
        }
    }
}

// Lists the neighbours of the leaf that a walk to p ended in.
void BrickReader::surround(Surroundings& s, const Point& p, const Blend& walked) const {
    const auto cell = [&](std::size_t k) { return double(p.path[k] >> 1 >> (63 - walked.depth)); };
    const double power = powers[walked.depth];
    s.home = {
        {cell(0), cell(1), cell(2)}, power, scale_ / power, walked.at, walked.kind, walked.depth};
    s.path = p.path;
    s.count = 0;
    if (!branches_.empty()) {
        list_neighbours(s, 0, {}, 1);
    }
    for (std::size_t k = 0; k < 3; ++k) {
        const std::uint64_t corner = s.home.corner(int(k));
        s.from[k] = std::int32_t(corner >> 33);
        s.to[k] = std::int32_t((corner + (~std::uint64_t{0} >> s.home.depth)) >> 33);
    }
    // Cut each neighbour off along the axis where that costs least.
    for (std::size_t i = 0; i < std::min(s.count, s.most); ++i) {
        double best = 0;
        std::size_t axis = 0;
        bool above = false;
        for (std::size_t k = 0; k < 3; ++k) {
            const double size = double(s.to[k]) - s.from[k] + 1;
            const double under = (double(s.lo[k][i]) - s.from[k]) / size;
            const double over = (double(s.to[k]) - s.hi[k][i]) / size;
            for (bool side : {false, true}) {
                if ((side ? over : under) > best) {
                    best = side ? over : under;
                    axis = k;
                    above = side;
                }
            }
        }
        if (best == 0) {
            s.to[0] = s.from[0] - 1; // No such part.
        } else if (above) {
            s.from[axis] = std::max(s.from[axis], s.hi[axis][i] + 1);
        } else {
            s.to[axis] = std::min(s.to[axis], s.lo[axis][i] - 1);
        }
    }
}

namespace {
// Whether gather() adds leaf a before leaf b: at the branch where they part,
// the last axis that separates them decides, and the side of the point comes last.
template <class Leaf, class Path> bool added_before(const Leaf& a, const Leaf& b, const Path& p) {
    std::uint64_t most = 0;
    int axis = 0;
    for (int k = 0; k < 3; ++k) {
        const std::uint64_t apart = a.corner(k) ^ b.corner(k);
        // Skip an axis whose highest bit is lower.
        if (apart && !(apart < most && apart < (apart ^ most))) {
            axis = k;
            most = apart;
        }
    }
    const bool upper = b.corner(axis) > a.corner(axis);
    std::uint64_t bit = most;
    for (unsigned shift = 1; shift < 64; shift *= 2) {
        bit |= bit >> shift;
    }
    const std::uint64_t middle = std::max(a.corner(axis), b.corner(axis)) & ~(bit >> 1);
    return (p[std::size_t(axis)] >= middle) == upper;
}
} // namespace

double BrickReader::query_listed(const Surroundings& s, const Point& p) const {
    const auto x = std::int32_t(p.path[0] >> 33), y = std::int32_t(p.path[1] >> 33),
               z = std::int32_t(p.path[2] >> 33);
    // Without branches, so that the loop below runs on several neighbours at once.
    const auto within = [](std::int32_t v, std::int32_t lo, std::int32_t hi) {
        return int(v >= lo) & int(v <= hi);
    };
    std::array<const Leaf*, Surroundings::most + 1> near;
    std::size_t met = 0;
    if (!(within(x, s.from[0], s.to[0]) & within(y, s.from[1], s.to[1]) &
          within(z, s.from[2], s.to[2]))) {
        std::array<std::int32_t, Surroundings::most> close;
        for (std::size_t i = 0; i < s.count; ++i) {
            close[i] = within(x, s.lo[0][i], s.hi[0][i]) & within(y, s.lo[1][i], s.hi[1][i]) &
                       within(z, s.lo[2][i], s.hi[2][i]);
        }
        for (std::size_t i = 0; i < s.count; ++i) {
            near[met] = &s.leaves[i];
            met += std::size_t(close[i]);
        }
    }
    // Keep the ones with any weight, in the order in which gather() adds them.
    std::array<double, Surroundings::most> weights;
    std::size_t found = 0;
    for (std::size_t i = 0; i < met; ++i) {
        const Leaf* leaf = near[i];
        const double weight = fade(leaf->inside(p.u), leaf->kind);
        if (weight > 0) {
            std::size_t j = found++;
            for (; j > 0 && added_before(*leaf, *near[j - 1], p.path); --j) {
                near[j] = near[j - 1];
                weights[j] = weights[j - 1];
            }
            near[j] = leaf;
            weights[j] = weight;
        }
    }
    double sum = 0, total = 0;
    const auto add = [&](const Leaf& leaf, double weight) {
        sum += weight * leaf_value(field_.payload(), leaf.at, leaf.kind, leaf.inside(p.u), scale_,
                                   leaf.width);
        total += weight;
    };
    for (std::size_t j = 0; j < found; ++j) {
        add(*near[j], weights[j]);
    }
    add(s.home, fade(s.home.inside(p.u), s.home.kind));
    return sum / total;
}

void BrickReader::query_blended(const Vec3* points, double* values, std::size_t count) const {
    // A list costs as much as several walks, so a leaf earns one by being walked to
    // often in a short time. Scattered points then hardly ever make one. `walks` holds
    // where a leaf starts and how often it was walked to.
    constexpr std::size_t kept = 8, slots = 8;
    constexpr unsigned enough = 8;
    std::array<std::pair<std::uint32_t, unsigned>, slots> walks{};
    std::vector<Surroundings> lists;
    std::size_t recent = 0, oldest = 0;
    for (std::size_t i = 0; i < count; ++i) {
        const Point p = locate(points[i]);
        const auto in = [&](std::size_t j) {
            const auto& s = lists[j];
            const std::uint64_t moved =
                (p.path[0] ^ s.path[0]) | (p.path[1] ^ s.path[1]) | (p.path[2] ^ s.path[2]);
            return moved >> 1 >> (63 - s.home.depth) == 0;
        };
        std::size_t found = recent;
        if (!lists.empty() && !in(recent)) {
            for (found = 0; found < lists.size() && !in(found); ++found) {
            }
        }
        if (found < lists.size()) {
            recent = found;
            if (lists[found].count <= Surroundings::most) {
                values[i] = query_listed(lists[found], p);
                continue;
            }
        }
        const Blend walked = blend(p);
        values[i] = walked.sum / walked.total;
        auto& [leaf, times] = walks[walked.at * 0x9e3779b1u >> 16 & (slots - 1)];
        times = leaf == walked.at ? times + 1 : 1;
        leaf = walked.at;
        if (times >= enough && found == lists.size()) {
            if (lists.size() < kept) {
                recent = lists.size();
                lists.emplace_back();
            } else {
                recent = oldest;
                oldest = (oldest + 1) % kept;
            }
            surround(lists[recent], p, walked);
            times = 0;
        }
    }
}
} // namespace sdf
