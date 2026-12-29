#include "brick_codec.hpp"
#include "sdf/brick_surface.hpp"
#include <unordered_map>

namespace sdf {
namespace {
using namespace detail;

struct Range {
    unsigned begin, end;
};

struct Coordinate {
    double u, weight, t;
    unsigned cell;
};

// The part of a leaf visited together, with a run of precomputed coordinates
// for each axis. A leaf reaching below one of its lower faces can have several
// tiles because the required order of summation changes across that face.
struct Tile {
    Header header;
    std::size_t codes;
    unsigned side;
    std::array<Range, 3> range;
    std::array<std::size_t, 3> coords;
};

template <bool Grid>
void paint(const Tile& tile, const Coordinate* coordinates, const unsigned char* codes, unsigned n,
           unsigned z, double* sum, double* total) {
    const auto& r = tile.range;
    const auto& w = coordinates[tile.coords[2] + z - r[2].begin];
    const auto* xs = coordinates + tile.coords[0];
    const auto dy = tile.side, dz = dy * dy;
    for (unsigned y = r[1].begin; y < r[1].end; ++y) {
        const auto& v = coordinates[tile.coords[1] + y - r[1].begin];
        const auto base = v.cell * dy + w.cell * dz;
        const unsigned at = y * n + r[0].begin;
        for (unsigned x = 0; x < r[0].end - r[0].begin; ++x) {
            const auto& u = xs[x];
            const double weight = u.weight * v.weight * w.weight;
            double value = tile.header.plane({u.u, v.u, w.u});
            if constexpr (Grid) {
                const auto* p = codes + base + u.cell;
                const auto row = [&](unsigned i) { return p[i] + (p[i + 1] - p[i]) * u.t; };
                const double a = row(0), b = row(dy), c = row(dz), d = row(dz + dy);
                const double low = a + (b - a) * v.t, high = c + (d - c) * v.t;
                value += tile.header.step * (low + (high - low) * w.t);
            }
            sum[at + x] += weight * value;
            total[at + x] += weight;
        }
    }
}

struct Builder {
    const std::vector<unsigned char>& data;
    const double scale;
    std::array<std::vector<double>, 3> axis;
    std::vector<Tile>& tiles;
    std::vector<Coordinate>& coords;
    std::vector<unsigned char>& codes;
    std::vector<std::vector<unsigned>>& slices;

    // A coordinate only depends on the axis, dyadic interval and brick
    // resolution. Share it across bits, leaves and the cuts of a single leaf.
    struct Line {
        unsigned first;
        std::size_t offset;
    };

    std::array<std::unordered_map<std::uint64_t, Line>, 3> lines{};
    std::unordered_map<std::size_t, std::size_t> decoded{};

    std::size_t line(int k, double index, double power, unsigned char kind, unsigned begin) {
        const unsigned cells = layout_table[kind].cells;
        // power + index is the heap index of this dyadic interval.
        const auto key = (std::uint64_t(power + index) << 7) | cells;
        const auto found = lines[k].find(key);
        if (found != lines[k].end()) {
            return found->second.offset + (begin - found->second.first);
        }
        const double slope = .5 / reach_table[kind];
        const auto weight = [&](double u) {
            return std::clamp(.5 + std::min(u, 1 - u) * slope, 0., 1.);
        };
        unsigned first = begin;
        const auto local_at = [&](unsigned i) { return axis[k][i] * power - index; };
        while (first && weight(local_at(first - 1)) > 0) {
            --first;
        }
        const auto offset = coords.size();
        lines[k].emplace(key, Line{first, offset});
        for (unsigned i = first; i < axis[k].size(); ++i) {
            const double u = local_at(i), v = u * cells;
            const double w = weight(u);
            if (w == 0) {
                break;
            }
            const unsigned cell = cells ? unsigned(std::clamp(int(v), 0, int(cells) - 1)) : 0;
            coords.push_back({u, w, v - cell, cell});
        }
        return offset + (begin - first);
    }

    // Unpack each contributing brick once. Eight residuals are then just
    // byte loads in the inner loop, including for unaligned 3- and 5-bit codes.
    std::size_t unpack(std::size_t at, const Layout& layout) {
        if (!layout.cells) {
            return 0;
        }
        auto [it, fresh] = decoded.emplace(at, codes.size());
        if (fresh) {
            const auto* p = &data[at + layout.header];
            const auto mask = (1u << layout.bits) - 1;
            const unsigned n = layout.cells + 1;
            for (unsigned i = 0; i < n * n * n; ++i) {
                const auto bit = i * layout.bits;
                unsigned word = p[bit / 8];
                if (bit % 8 + layout.bits > 8) {
                    word |= unsigned(p[bit / 8 + 1]) << 8;
                }
                codes.push_back(static_cast<unsigned char>((word >> (bit % 8)) & mask));
            }
        }
        return it->second;
    }

    void visit(std::size_t at, unsigned char kind, Vec3 index, double power,
               std::array<Range, 3> ranges) {
        for (auto r : ranges) {
            if (r.begin == r.end) {
                return;
            }
        }
        // Power-of-two scaling and removing the leading bits give the same
        // local coordinates as successive descents in the point decoder.
        const auto local_at = [&](int k, unsigned i) { return axis[k][i] * power - index[k]; };
        const double slope = .5 / reach_table[kind];
        const auto fade = [&](double t) { return std::clamp(.5 + t * slope, 0., 1.); };
        for (int k = 0; k < 3; ++k) {
            auto& r = ranges[k];
            while (r.begin < r.end && fade(local_at(k, r.begin)) == 0) {
                ++r.begin;
            }
            while (r.begin < r.end && fade(1 - local_at(k, r.end - 1)) == 0) {
                --r.end;
            }
            if (r.begin == r.end) {
                return;
            }
        }

        if (kind == brick_branch) {
            std::array<std::size_t, 8> child;
            child[0] = read32(&data[at + 8]);
            for (unsigned c = 1; c < 8; ++c) {
                child[c] = child[c - 1] + layout_table[data[at + c - 1]].bytes;
            }
            // On each axis, visit the upper child's spill below the split,
            // the entire lower child, then the rest of the upper child.
            // Thus every point sees the opposite side before its own. Nesting
            // z, y, x reproduces gather's descending XOR mask, even at ties.
            std::array<std::array<Range, 3>, 3> parts;
            for (int k = 0; k < 3; ++k) {
                auto [lo, hi] = ranges[k];
                const auto& a = axis[k];
                const auto mid = unsigned(
                    std::lower_bound(a.begin() + lo, a.begin() + hi, (index[k] + .5) / power) -
                    a.begin());
                parts[k] = {Range{lo, mid}, Range{lo, hi}, Range{mid, hi}};
            }
            for (unsigned z = 0; z < 3; ++z) {
                for (unsigned y = 0; y < 3; ++y) {
                    for (unsigned x = 0; x < 3; ++x) {
                        const unsigned c =
                            unsigned(x != 1) | unsigned(y != 1) << 1 | unsigned(z != 1) << 2;
                        const Vec3 offset{double(x != 1), double(y != 1), double(z != 1)};
                        visit(child[c], data[at + c], index * 2 + offset, power * 2,
                              {parts[0][x], parts[1][y], parts[2][z]});
                    }
                }
            }
            return;
        }

        const auto layout = layout_table[kind];
        const auto header = read_header(&data[at], layout, scale, scale / power);
        Tile tile{header, unpack(at, layout), layout.cells + 1, ranges, {}};
        for (int k = 0; k < 3; ++k) {
            tile.coords[k] = line(k, index[k], power, kind, ranges[k].begin);
        }
        for (unsigned z = ranges[2].begin; z < ranges[2].end; ++z) {
            slices[z].push_back(unsigned(tiles.size()));
        }
        tiles.push_back(tile);
    }
};
} // namespace

struct BrickLattice::Plan {
    std::vector<Tile> tiles;
    std::vector<Coordinate> coords;
    std::vector<unsigned char> codes;
    std::vector<std::vector<unsigned>> slices;
    std::vector<double> total;
};

BrickLattice::BrickLattice(const BrickField& field, unsigned cells)
    : plan_(std::make_unique<Plan>()) {
    if (cells < 2 || cells > 512) {
        throw std::invalid_argument("Extraction cells must be 2..512");
    }
    const unsigned n = cells + 1;
    auto& p = *plan_;
    p.slices.resize(n);
    p.total.resize(n * n);
    const auto& box = field.domain();
    Builder b{field.payload(), box.scale(), {}, p.tiles, p.coords, p.codes, p.slices};
    for (unsigned i = 0; i < n; ++i) {
        const double t = double(i) / cells;
        const Vec3 u = detail::local(box, box.point({t, t, t}));
        for (int k = 0; k < 3; ++k) {
            b.axis[k].push_back(std::clamp(u[k], 0., 1.));
        }
    }
    const Range all{0, n};
    b.visit(1, b.data[0], {}, 1, {all, all, all});
}

BrickLattice::~BrickLattice() = default;

void BrickLattice::sample_slice(unsigned z, double* values) {
    auto& p = *plan_;
    const auto& slice = p.slices.at(z);
    std::fill_n(values, p.total.size(), 0.);
    std::fill(p.total.begin(), p.total.end(), 0.);
    for (auto i : slice) {
        const auto& tile = p.tiles[i];
        if (tile.side == 1) {
            paint<false>(tile, p.coords.data(), nullptr, unsigned(p.slices.size()), z, values,
                         p.total.data());
        } else {
            paint<true>(tile, p.coords.data(), p.codes.data() + tile.codes,
                        unsigned(p.slices.size()), z, values, p.total.data());
        }
    }
    for (std::size_t i = 0; i < p.total.size(); ++i) {
        values[i] /= p.total[i];
    }
}

std::size_t BrickLattice::workspace_bytes() const {
    const auto bytes = [](const auto& v) { return v.capacity() * sizeof(v[0]); };
    const auto& p = *plan_;
    std::size_t size = sizeof(*this) + sizeof(p) + bytes(p.tiles) + bytes(p.coords) +
                       bytes(p.codes) + bytes(p.slices) + bytes(p.total);
    for (const auto& slice : p.slices) {
        size += bytes(slice);
    }
    return size;
}
} // namespace sdf
