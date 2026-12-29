#pragma once
// Internal pieces of the brick format shared by the builder, solver and decoder.
#include "sdf/brick.hpp"
#include <cstring>
#include <limits>
#include <map>
#include <numeric>

namespace sdf {
namespace detail {
constexpr std::array<unsigned char, 13> cell_menu{1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 0};
constexpr unsigned min_bits = 2, max_bits = 8, bit_choices = max_bits - min_bits + 1;
constexpr unsigned plane_kind = 1, first_brick = 2;
constexpr unsigned kind_count = first_brick + (cell_menu.size() - 1) * bit_choices;
constexpr std::size_t branch_bytes = 12, plane_bytes = 5;

// Header units, relative to the domain width or the leaf width.
constexpr double offset_unit = 1. / 8192, slope_unit = 1. / 64, widest_step = 4;
constexpr double steps_per_octave = 12;

// Blended queries: how far a leaf reaches past its faces, in its own cells. The
// deepest branch in a valid payload has max_payload_depth - 1 ancestors.
constexpr double blend_reach = .25;
constexpr unsigned max_payload_depth = 32;

inline const std::array<double, 256>& step_table() {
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
    t[plane_kind] = {0, 0, 5, plane_bytes};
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

// The eight samples around a point and its position between them. Less than one
// cell outside the brick, the outermost cell is extended.
struct Stencil {
    std::uint32_t base{}, dy{}, dz{};
    Vec3 t;

    Stencil(Vec3 u, unsigned cells) : dy(cells + 1), dz(dy * dy) {
        std::array<std::uint32_t, 3> i;
        for (int k = 0; k < 3; ++k) {
            const double v = u[k] * cells;
            i[k] = std::min(std::uint32_t(std::int32_t(v)), cells - 1);
            t[k] = v - i[k];
        }
        base = i[0] + dy * i[1] + dz * i[2];
    }

    template <class Pair> double blend(Pair pair, Vec3* gradient = nullptr) const {
        const auto row = [&](std::uint32_t i) {
            const auto [a, b] = pair(i);
            return std::pair<double, double>{a + (b - a) * t.x, b - a};
        };
        const auto [a, ax] = row(base);
        const auto [b, bx] = row(base + dy);
        const auto [c, cx] = row(base + dz);
        const auto [d, dx] = row(base + dy + dz);
        const double low = a + (b - a) * t.y, high = c + (d - c) * t.y;
        if (gradient) {
            // Reuse the four decoded rows. These derivatives are with respect to t.
            const double lx = ax + (bx - ax) * t.y, hx = cx + (dx - cx) * t.y;
            *gradient = {lx + (hx - lx) * t.z, (b - a) + ((d - c) - (b - a)) * t.z, high - low};
        }
        return low + (high - low) * t.z;
    }
};

inline std::uint32_t read32(const unsigned char* p) {
    return p[0] | std::uint32_t(p[1]) << 8 | std::uint32_t(p[2]) << 16 | std::uint32_t(p[3]) << 24;
}

inline Header read_header(const unsigned char* p, const Layout& layout, double domain,
                          double width) {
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

// The value and optional derivative of one leaf in its own coordinates.
template <bool Differentiate = false>
inline double leaf_value(const std::vector<unsigned char>& data, std::size_t at, unsigned char kind,
                         Vec3 u, double domain, double width, Vec3* gradient = nullptr) {
    const auto& layout = layouts()[kind];
    const auto header = read_header(&data[at], layout, domain, width);
    double value = header.plane(u);
    if constexpr (Differentiate) {
        *gradient = {header.slope[0], header.slope[1], header.slope[2]};
    }
    if (layout.cells) {
        const unsigned char* codes = &data[at + layout.header];
        const unsigned mask = (1u << layout.bits) - 1;
        // Two neighbours span at most 23 bits. Near the end of the payload, read
        // only the bytes they touch.
        const std::size_t left = data.size() - (at + layout.header);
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
        Vec3 residual;
        value +=
            header.step * Stencil(u, layout.cells).blend(pair, Differentiate ? &residual : nullptr);
        if constexpr (Differentiate) {
            *gradient = *gradient + residual * (header.step * layout.cells);
        }
    }
    return value;
}

// How far a node reaches past its faces, in units of its own width. A leaf below
// a branch is at most half as wide.
constexpr std::array<double, 256> make_reach() {
    std::array<double, 256> t{};
    t[brick_branch] = blend_reach / 2;
    for (unsigned kind = plane_kind; kind < kind_count; ++kind) {
        t[kind] = blend_reach / std::max(1u, layout_table[kind].cells);
    }
    return t;
}

constexpr auto reach_table = make_reach();

// Position within the current cell, in [0, 1] on each axis. A point on a split
// plane belongs to the upper half, as in Box::octant.
// Written without branches, because the octants of random queries are unpredictable.
inline unsigned descend(Vec3& u) {
    const Vec3 v = u * 2;
    const unsigned x = v.x >= 1, y = v.y >= 1, z = v.z >= 1;
    u = {v.x - x, v.y - y, v.z - z};
    return x | y << 1 | z << 2;
}

inline Vec3 local(const Box& box, Vec3 p) {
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

inline const Projection& projection(unsigned cells) {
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

inline double finite_distance(const Distance& oracle, Vec3 p) {
    const double d = oracle(p);
    if (!std::isfinite(d)) {
        throw std::invalid_argument("Nonfinite brick sample");
    }
    return d;
}

inline std::vector<double> gauss_samples(const Distance& oracle, const Box& box, unsigned cells) {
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
inline Fit fit_leaf(const std::vector<double>& gauss, unsigned cells, double width) {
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

inline int round_offset(double value, double domain, bool down) {
    const double units = value / (offset_unit * domain);
    return int(std::clamp(down ? std::floor(units) : std::round(units), -32768., 32767.));
}

struct Encoded {
    std::array<unsigned char, 6> header{};
    std::vector<unsigned char> codes;
    bool fits = true;
};

inline Encoded encode(const Fit& fit, unsigned char kind, double domain, double width) {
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

// Append codes of `bits` each to a zeroed buffer, lowest bits first.
inline void pack_codes(const std::vector<unsigned char>& codes, unsigned bits, unsigned char* out) {
    std::size_t bit = 0;
    for (unsigned code : codes) {
        const unsigned value = code << (bit % 8);
        out[bit / 8] = static_cast<unsigned char>(out[bit / 8] | (value & 255));
        if (value >> 8) {
            out[bit / 8 + 1] = static_cast<unsigned char>(value >> 8);
        }
        bit += bits;
    }
}

inline void check_brick_input(const Samples& fit, const BrickOptions& options, const Box& domain) {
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
}

// Brick sides offered to a cell at this depth.
inline bool brick_side_allowed(const BrickOptions& options, unsigned depth, unsigned cells) {
    return depth <= options.full_depth ? (cells << depth) <= options.max_resolution
                                       : cells <= 4 && cells != 3;
}
} // namespace detail
} // namespace sdf
