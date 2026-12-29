#include "sdf/brick_topology.hpp"

namespace sdf {
namespace {
unsigned side(unsigned cells) {
    if (cells < 2 || cells > 512) {
        throw std::invalid_argument("Extraction cells must be 2..512");
    }
    return cells + 1;
}

// At an interior lattice node the incident edges of the six-tet split
// point along +/- every nonempty subset of axes. Two neighbours share a
// triangle with the node iff their difference is also such an edge.
constexpr int step(unsigned direction, int axis) {
    const int bit = ((direction % 7 + 1) >> axis) & 1;
    return direction < 7 ? bit : -bit;
}

constexpr auto link_graph() {
    std::array<unsigned, 14> graph{};
    for (unsigned i = 0; i < 14; ++i) {
        for (unsigned j = 0; j < 14; ++j) {
            int lo = 0, hi = 0;
            for (int k = 0; k < 3; ++k) {
                const int d = step(i, k) - step(j, k);
                lo = std::min(lo, d);
                hi = std::max(hi, d);
            }
            if (hi - lo == 1) {
                graph[i] |= 1u << j;
            }
        }
    }
    return graph;
}

bool connected(unsigned mask) {
    constexpr auto graph = link_graph();
    if (!mask) {
        return false;
    }
    unsigned seen = mask & -mask;
    for (;;) {
        const unsigned before = seen;
        for (unsigned i = 0; i < 14; ++i) {
            if (seen & (1u << i)) {
                seen |= graph[i] & mask;
            }
        }
        if (before == seen) {
            return seen == mask;
        }
    }
}

bool simple(const std::vector<unsigned char>& inside, unsigned i, unsigned n) {
    const unsigned x = i % n, y = i / n % n, z = i / (n * n);
    // A boundary link is not a sphere. Keep every boundary disagreement.
    if (!x || !y || !z || x == n - 1 || y == n - 1 || z == n - 1) {
        return false;
    }
    unsigned mask = 0;
    const int width = int(n);
    for (unsigned j = 0; j < 14; ++j) {
        const int offset = step(j, 0) + width * (step(j, 1) + width * step(j, 2));
        mask |= unsigned(inside[int(i) + offset]) << j;
    }
    // Exactly one contour on the link sphere. Either sign at the centre
    // spans that same contour by a disk in the star of the node.
    return connected(mask) && connected(mask ^ 0x3fff);
}
} // namespace

BrickSignTarget::BrickSignTarget(const Distance& source, unsigned cells, Box domain)
    : domain_(domain), cells_(cells) {
    domain.validate();
    const auto n = side(cells);
    inside_.reserve(n * n * n);
    for (unsigned z = 0; z < n; ++z) {
        for (unsigned y = 0; y < n; ++y) {
            for (unsigned x = 0; x < n; ++x) {
                const double d =
                    source(domain.point({double(x) / cells, double(y) / cells, double(z) / cells}));
                if (!std::isfinite(d)) {
                    throw std::invalid_argument("Nonfinite source sample");
                }
                inside_.push_back(d < 0);
            }
        }
    }
}

std::vector<unsigned char> BrickSignTarget::encode(const BrickField& field,
                                                   SignPolicy policy) const {
    for (int k = 0; k < 3; ++k) {
        if (domain_.lo[k] != field.domain().lo[k] || domain_.hi[k] != field.domain().hi[k]) {
            throw std::invalid_argument("Sign target and field domains differ");
        }
    }
    BrickLattice lattice(field, cells_);
    const unsigned n = cells_ + 1;
    std::vector<double> plane(n * n);
    std::vector<std::uint32_t> pending;
    for (unsigned z = 0; z < n; ++z) {
        lattice.sample_slice(z, plane.data());
        for (unsigned j = 0; j < n * n; ++j) {
            const unsigned i = z * n * n + j;
            if ((plane[j] < 0) != inside_[i]) {
                pending.push_back(i);
            }
        }
    }
    if (policy == SignPolicy::Topology) {
        auto inside = inside_;
        // Test sequentially against the current signs. A rejected flip may
        // become safe after a neighbour changes. Bound work even on noisy data.
        for (unsigned sweep = 0; sweep < 4; ++sweep) {
            std::size_t kept = 0;
            for (auto i : pending) {
                if (simple(inside, i, n)) {
                    inside[i] ^= 1;
                } else {
                    pending[kept++] = i;
                }
            }
            if (kept == pending.size()) {
                break;
            }
            pending.resize(kept);
        }
    }

    // Little-endian cells and count, then unsigned base-128 skip lengths.
    std::vector<unsigned char> bytes{static_cast<unsigned char>(cells_),
                                     static_cast<unsigned char>(cells_ >> 8)};
    for (int shift = 0; shift < 32; shift += 8) {
        bytes.push_back(static_cast<unsigned char>(pending.size() >> shift));
    }
    unsigned next = 0;
    for (auto i : pending) {
        unsigned skip = i - next;
        while (skip >= 128) {
            bytes.push_back(static_cast<unsigned char>(128 | (skip & 127)));
            skip >>= 7;
        }
        bytes.push_back(static_cast<unsigned char>(skip));
        next = i + 1;
    }
    return bytes;
}

BrickSignPatch::BrickSignPatch(const std::vector<unsigned char>& bytes) {
    if (bytes.size() < 6) {
        throw std::invalid_argument("Missing sign patch header");
    }
    cells_ = bytes[0] | (unsigned(bytes[1]) << 8);
    const auto n = side(cells_);
    unsigned count = 0;
    for (int i = 0; i < 4; ++i) {
        count |= unsigned(bytes[2 + i]) << (8 * i);
    }
    if (count > n * n * n || count > bytes.size() - 6) {
        throw std::invalid_argument("Invalid sign patch count");
    }
    flips_.reserve(count);
    std::size_t at = 6;
    unsigned next = 0;
    while (flips_.size() < count) {
        unsigned skip = 0, shift = 0;
        for (;;) {
            // Even 513^3 fits in four groups of seven bits.
            if (at == bytes.size() || shift == 28) {
                throw std::invalid_argument("Invalid sign patch gap");
            }
            const auto byte = bytes[at++];
            skip |= unsigned(byte & 127) << shift;
            if (byte < 128) {
                if (shift && !byte) {
                    throw std::invalid_argument("Noncanonical sign patch gap");
                }
                break;
            }
            shift += 7;
        }
        next += skip;
        if (next >= n * n * n) {
            throw std::invalid_argument("Sign patch index outside lattice");
        }
        flips_.push_back(next++);
    }
    if (at != bytes.size()) {
        throw std::invalid_argument("Trailing sign patch bytes");
    }
}
} // namespace sdf
