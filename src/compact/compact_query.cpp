#include "compact_exact.hpp"
#include "compact_layout.hpp"
#include "sdf/compact_mesh.hpp"
#include <algorithm>
#include <cstring>
#include <limits>

namespace sdf {
namespace {
using namespace compact_detail;

// Binary64 successor/predecessor, exactly std::nextafter(x,+/-infinity).
// Bit stepping avoids a CRT call for each interval operation. Signed zero and
// infinities are explicit; memcpy preserves aliasing rules.
inline double down(double x) {
    std::uint64_t word = double_bits(x);
    const std::uint64_t abs_word = word & 0x7fffffffffffffffULL;
    if ((abs_word - 1ULL) < 0x7fefffffffffffffULL) {
        word += (word >> 63) ? 1ULL : ~std::uint64_t{0};
        std::memcpy(&x, &word, 8);
        return x;
    }
    if (abs_word == 0) {
        return -std::numeric_limits<double>::denorm_min();
    }
    if (word == 0x7ff0000000000000ULL) {
        word -= 1ULL;
        std::memcpy(&x, &word, 8);
        return x;
    }
    return x;
}

inline double up(double x) {
    std::uint64_t word = double_bits(x);
    const std::uint64_t abs_word = word & 0x7fffffffffffffffULL;
    if ((abs_word - 1ULL) < 0x7fefffffffffffffULL) {
        word += (word >> 63) ? ~std::uint64_t{0} : 1ULL;
        std::memcpy(&x, &word, 8);
        return x;
    }
    if (abs_word == 0) {
        return std::numeric_limits<double>::denorm_min();
    }
    if (word == 0xfff0000000000000ULL) {
        word -= 1ULL;
        std::memcpy(&x, &word, 8);
        return x;
    }
    return x;
}

struct QueryView {
    const unsigned char* base;
    const unsigned char* verts;
    const unsigned char* tris;
    const unsigned char* nodes;
    Box domain;
    Vec3 width;
    double q_lo[3]{};
    double q_scale[3]{};
    MeshCodec codec;
    std::uint8_t idx_width;

    explicit QueryView(const unsigned char* p)
        : base(p), verts(p + section_offset(p, 0)), tris(p + section_offset(p, 1)),
          nodes(p + section_offset(p, 2)), domain(mesh_domain(p)),
          width{domain.hi.x - domain.lo.x, domain.hi.y - domain.lo.y, domain.hi.z - domain.lo.z},
          codec(MeshCodec(p[6])), idx_width(p[7]) {
        if (codec == MeshCodec::q24 || codec == MeshCodec::q28) {
            for (unsigned a = 0; a < 3; ++a) {
                q_lo[a] = read_double_le(verts + 8 * a);
                q_scale[a] = read_double_le(verts + 24 + 8 * a);
            }
        }
    }

    inline const unsigned char* node_rec(std::uint32_t index) const {
        return nodes + std::size_t{20} * index;
    }

    inline Box node_box(std::uint32_t index) const {
        const unsigned char* n = node_rec(index);
        Box b;
        for (unsigned a = 0; a < 3; ++a) {
            const double lo = domain.lo[a], w = width[a];
            const double lower = down(w * read_u16_le(n + 2 * a) / 65535.);
            const double upper = up(w * read_u16_le(n + 6 + 2 * a) / 65535.);
            b.lo[a] = down(lo + lower);
            b.hi[a] = up(lo + upper);
        }
        return b;
    }

    inline std::array<std::uint32_t, 3> triangle(std::uint32_t index) const {
        if (idx_width == 2) {
            const unsigned char* p = tris + std::size_t(index) * 6;
            return {read_u16_le(p), read_u16_le(p + 2), read_u16_le(p + 4)};
        }
        const unsigned char* p = tris + std::size_t(index) * 12;
        return {read_u32_le(p), read_u32_le(p + 4), read_u32_le(p + 8)};
    }

    inline Vec3 vertex(std::uint32_t index) const {
        if (codec == MeshCodec::f32) {
            const unsigned char* p = verts + std::size_t(index) * 12;
            return {read_float_le_fast(p), read_float_le_fast(p + 4), read_float_le_fast(p + 8)};
        }
        if (codec == MeshCodec::q24) {
            const unsigned char* p = verts + 48 + std::size_t(index) * 9;
            const std::uint32_t qx =
                std::uint32_t(p[0]) | (std::uint32_t(p[1]) << 8) | (std::uint32_t(p[2]) << 16);
            const std::uint32_t qy =
                std::uint32_t(p[3]) | (std::uint32_t(p[4]) << 8) | (std::uint32_t(p[5]) << 16);
            const std::uint32_t qz =
                std::uint32_t(p[6]) | (std::uint32_t(p[7]) << 8) | (std::uint32_t(p[8]) << 16);
            return {q_lo[0] + q_scale[0] * double(qx), q_lo[1] + q_scale[1] * double(qy),
                    q_lo[2] + q_scale[2] * double(qz)};
        }
        if (codec == MeshCodec::q28) {
            const unsigned char* bits = verts + 48;
            const std::size_t base_bit = std::size_t(index) * 84;
            auto read28 = [&](std::size_t bit_pos) -> std::uint32_t {
                const std::size_t bo = bit_pos >> 3;
                const unsigned sh = static_cast<unsigned>(bit_pos & 7u);
                std::uint64_t acc = 0;
                const unsigned nbytes = (sh + 28u + 7u) >> 3;
                for (unsigned k = 0; k < nbytes; ++k) {
                    acc |= std::uint64_t(bits[bo + k]) << (8u * k);
                }
                return static_cast<std::uint32_t>((acc >> sh) & 0x0fffffffULL);
            };
            const std::uint32_t qx = read28(base_bit);
            const std::uint32_t qy = read28(base_bit + 28);
            const std::uint32_t qz = read28(base_bit + 56);
            return {q_lo[0] + q_scale[0] * double(qx), q_lo[1] + q_scale[1] * double(qy),
                    q_lo[2] + q_scale[2] * double(qz)};
        }
        if (codec == MeshCodec::f64) {
            const unsigned char* p = verts + std::size_t(index) * 24;
            return {read_double_le(p), read_double_le(p + 8), read_double_le(p + 16)};
        }
        // xor32
        const std::uint32_t block = index >> 5;
        const std::uint32_t local = index & 31u;
        const unsigned char* q = verts + read_u32_le(verts + 4 * block);
        if (q[0] == 0) {
            const unsigned char* p = q + 2 + 24 * local;
            return {read_double_le(p), read_double_le(p + 8), read_double_le(p + 16)};
        }
        const std::uint64_t b0 = read_u64_le(q + 2), b1 = read_u64_le(q + 10),
                            b2 = read_u64_le(q + 18);
        if (local == 0) {
            Vec3 r;
            std::memcpy(&r.x, &b0, 8);
            std::memcpy(&r.y, &b1, 8);
            std::memcpy(&r.z, &b2, 8);
            return r;
        }
        const unsigned w0 = q[26], w1 = q[27], w2 = q[28];
        std::size_t cursor = std::size_t(local - 1) * std::size_t(w0 + w1 + w2);
        auto read_bits = [&](unsigned w) -> std::uint64_t {
            std::uint64_t v = 0;
            unsigned written = 0;
            while (written < w) {
                const unsigned off = static_cast<unsigned>(cursor & 7u);
                const unsigned take = std::min(8u - off, w - written);
                const unsigned chunk = (q[29 + (cursor >> 3)] >> off) & ((1u << take) - 1u);
                v |= std::uint64_t(chunk) << written;
                cursor += take;
                written += take;
            }
            return v;
        };
        const std::uint64_t v0 = b0 ^ read_bits(w0);
        const std::uint64_t v1 = b1 ^ read_bits(w1);
        const std::uint64_t v2 = b2 ^ read_bits(w2);
        Vec3 r;
        std::memcpy(&r.x, &v0, 8);
        std::memcpy(&r.y, &v1, 8);
        std::memcpy(&r.z, &v2, 8);
        return r;
    }
};

Box node_box(const unsigned char* p, std::uint32_t index) {
    return QueryView(p).node_box(index);
}

// Each elementary operation encloses its exact real result by directed one-step
// widening under IEEE round-to-nearest. No empirical epsilon decides a sign.
struct Interval {
    double lo, hi;
};

inline Interval operator+(Interval a, Interval b) {
    return {down(a.lo + b.lo), up(a.hi + b.hi)};
}

inline Interval operator-(Interval a, Interval b) {
    return {down(a.lo - b.hi), up(a.hi - b.lo)};
}

inline Interval operator*(Interval a, Interval b) {
    const double p0 = a.lo * b.lo, p1 = a.lo * b.hi, p2 = a.hi * b.lo, p3 = a.hi * b.hi;
    const double lo = std::min(std::min(p0, p1), std::min(p2, p3));
    const double hi = std::max(std::max(p0, p1), std::max(p2, p3));
    return {down(lo), up(hi)};
}

inline Interval sub_exact(double a, double b) {
    const double d = a - b;
    return {down(d), up(d)};
}

inline bool uncertain(Interval x) {
    return !(x.lo > 0 || x.hi < 0);
}

struct IVec {
    Interval x, y, z;
};

inline IVec interval(Vec3 p) {
    return {{p.x, p.x}, {p.y, p.y}, {p.z, p.z}};
}

inline IVec sub_exact_vec(Vec3 a, Vec3 b) {
    return {sub_exact(a.x, b.x), sub_exact(a.y, b.y), sub_exact(a.z, b.z)};
}

inline IVec operator-(IVec a, IVec b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}

inline IVec cross_interval(IVec a, IVec b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

inline Interval dot_interval(IVec a, IVec b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

bool boundary_exact(Vec3 p, Vec3 a, Vec3 b, Vec3 c) {
    auto ar = rational(a), br = rational(b), cr = rational(c), pr = rational(p);
    auto ab = subtract(br, ar), ac = subtract(cr, ar), ap = subtract(pr, ar),
         n = cross_exact(ab, ac);
    Rational height = dot_exact(ap, n);
    if (height != 0) {
        return false;
    }
    return dot_exact(cross_exact(ab, ap), n) >= 0 &&
           dot_exact(cross_exact(subtract(cr, br), subtract(pr, br)), n) >= 0 &&
           dot_exact(cross_exact(subtract(ar, cr), subtract(pr, cr)), n) >= 0;
}

double exact_squared(Vec3 p, Vec3 a, Vec3 b, Vec3 c, double& upper) {
    auto pr = rational(p), ar = rational(a), br = rational(b), cr = rational(c);
    auto ab = subtract(br, ar), ac = subtract(cr, ar), ap = subtract(pr, ar),
         n = cross_exact(ab, ac);
    Rational nn = dot_exact(n, n), height = dot_exact(ap, n);
    Rational best = -1;
    if (nn != 0) {
        RVec projection{pr.x - n.x * height / nn, pr.y - n.y * height / nn,
                        pr.z - n.z * height / nn};
        if (dot_exact(cross_exact(ab, subtract(projection, ar)), n) >= 0 &&
            dot_exact(cross_exact(subtract(cr, br), subtract(projection, br)), n) >= 0 &&
            dot_exact(cross_exact(subtract(ar, cr), subtract(projection, cr)), n) >= 0) {
            best = height * height / nn;
        }
    }
    for (const auto& edge : std::array<std::pair<RVec, RVec>, 3>{{{ar, br}, {br, cr}, {cr, ar}}}) {
        auto e = subtract(edge.second, edge.first), s = subtract(pr, edge.first);
        Rational length = dot_exact(e, e),
                 t = length != 0 ? Rational(dot_exact(s, e) / length) : Rational(0);
        if (t < 0) {
            t = 0;
        }
        if (t > 1) {
            t = 1;
        }
        RVec delta{s.x - t * e.x, s.y - t * e.y, s.z - t * e.z};
        Rational d = dot_exact(delta, delta);
        if (best < 0 || d < best) {
            best = d;
        }
    }
    auto rounded = best.convert_to<double>();
    upper = up(rounded);
    while (exact(upper) < best) {
        upper = up(upper);
    }
    return rounded;
}

inline Interval square(Interval x) {
    auto lo = uncertain(x) ? 0. : std::min(std::abs(x.lo), std::abs(x.hi));
    auto hi = std::max(std::abs(x.lo), std::abs(x.hi));
    return {std::max(0., down(lo * lo)), up(hi * hi)};
}

double squared_triangle(Vec3 p, Vec3 a, Vec3 b, Vec3 c, double prune_upper, double best_so_far,
                        std::uint64_t& fallbacks, double& upper) {
    const auto ab = b - a, ac = c - a, n = cross(ab, ac);
    const double nn = dot(n, n), height = dot(p - a, n);
    const auto abi = sub_exact_vec(b, a), aci = sub_exact_vec(c, a), api = sub_exact_vec(p, a);
    const auto ni = cross_interval(abi, aci);
    const auto hi = dot_interval(api, ni);
    if (!uncertain(hi)) {
        const auto normal_sq = square(ni.x) + square(ni.y) + square(ni.z);
        if (normal_sq.hi > 0 && std::isfinite(normal_sq.hi)) {
            const double h_lo = std::min(std::abs(hi.lo), std::abs(hi.hi));
            const double plane_lb =
                std::max(0., down(std::max(0., down(h_lo * h_lo)) / normal_sq.hi));
            if (plane_lb > prune_upper && plane_lb > best_so_far) {
                upper = std::numeric_limits<double>::infinity();
                return std::numeric_limits<double>::infinity();
            }
        }
    }
    const auto scale = std::max({dot(ab, ab), dot(ac, ac), dot(c - b, c - b)});
    // Conditioning is a performance choice only: uncertain signs always use exact
    // arithmetic, and skinny triangles bypass the unstable projection formula.
    if (nn <= 1e-12 * scale * scale || uncertain(hi)) {
        ++fallbacks;
        return exact_squared(p, a, b, c, upper);
    }
    const Interval side[3] = {
        dot_interval(cross_interval(abi, api), ni),
        dot_interval(cross_interval(sub_exact_vec(c, b), sub_exact_vec(p, b)), ni),
        dot_interval(cross_interval(sub_exact_vec(a, c), sub_exact_vec(p, c)), ni)};
    for (auto value : side) {
        if (uncertain(value)) {
            ++fallbacks;
            return exact_squared(p, a, b, c, upper);
        }
    }
    double best = std::numeric_limits<double>::infinity();
    upper = std::numeric_limits<double>::infinity();
    if (side[0].lo > 0 && side[1].lo > 0 && side[2].lo > 0) {
        best = height * height / nn;
        auto normal_squared = square(ni.x) + square(ni.y) + square(ni.z);
        if (normal_squared.lo <= 0) {
            ++fallbacks;
            return exact_squared(p, a, b, c, upper);
        }
        upper = up(square(hi).hi / normal_squared.lo);
        return best;
    }
    Vec3 chosen_a{}, chosen_b{};
    double chosen_t = 0;
    const Vec3 edges[3][2] = {{a, b}, {b, c}, {c, a}};
    for (const auto& edge : edges) {
        const auto e = edge[1] - edge[0];
        const auto t = std::clamp(dot(p - edge[0], e) / dot(e, e), 0., 1.);
        const auto delta = p - edge[0] - e * t;
        const auto distance = dot(delta, delta);
        if (distance < best) {
            best = distance;
            chosen_a = edge[0];
            chosen_b = edge[1];
            chosen_t = t;
        }
    }
    const auto ei = sub_exact_vec(chosen_b, chosen_a);
    const auto si = sub_exact_vec(p, chosen_a);
    const Interval ti{chosen_t, chosen_t};
    const IVec di{si.x - ei.x * ti, si.y - ei.y * ti, si.z - ei.z * ti};
    upper = (square(di.x) + square(di.y) + square(di.z)).hi;
    return best;
}

inline double box_squared(Box b, Vec3 p) {
    double result = 0;
    for (unsigned a = 0; a < 3; ++a) {
        const double d0 = b.lo[a] - p[a];
        const double d1 = p[a] - b.hi[a];
        if (d0 > 0) {
            const double dl = std::max(0., down(d0));
            result = std::max(0., down(result + std::max(0., down(dl * dl))));
        } else if (d1 > 0) {
            const double dl = std::max(0., down(d1));
            result = std::max(0., down(result + std::max(0., down(dl * dl))));
        }
    }
    return result;
}

struct RayInv {
    Vec3 dir;
    double inv_lo[3];
    double inv_hi[3];

    explicit RayInv(Vec3 d) : dir(d) {
        for (unsigned a = 0; a < 3; ++a) {
            if (d[a] != 0) {
                const double inv = 1.0 / d[a];
                inv_lo[a] = down(inv);
                inv_hi[a] = up(inv);
            } else {
                inv_lo[a] = 0;
                inv_hi[a] = 0;
            }
        }
    }
};

inline bool ray_box_inv(Box b, Vec3 origin, const RayInv& r, double low, double high) {
    for (unsigned a = 0; a < 3; ++a) {
        const double d = r.dir[a];
        if (d == 0) {
            if (origin[a] < b.lo[a] || origin[a] > b.hi[a]) {
                return false;
            }
        } else {
            const double dl = down(b.lo[a] - origin[a]);
            const double dh = up(b.hi[a] - origin[a]);
            double lo, hi;
            if (d > 0) {
                lo = down(dl >= 0 ? dl * r.inv_lo[a] : dl * r.inv_hi[a]);
                hi = up(dh >= 0 ? dh * r.inv_hi[a] : dh * r.inv_lo[a]);
            } else {
                lo = down(dh >= 0 ? dh * r.inv_lo[a] : dh * r.inv_hi[a]);
                hi = up(dl >= 0 ? dl * r.inv_hi[a] : dl * r.inv_lo[a]);
            }
            if (lo > low) {
                low = lo;
            }
            if (hi < high) {
                high = hi;
            }
            if (high < low) {
                return false;
            }
        }
    }
    return high >= low;
}

bool ray_box(Box b, Vec3 origin, Vec3 direction, double low, double high) {
    for (unsigned a = 0; a < 3; ++a) {
        if (direction[a] == 0) {
            if (origin[a] < b.lo[a] || origin[a] > b.hi[a]) {
                return false;
            }
        } else {
            double lo, hi;
            if (direction[a] > 0) {
                lo = down(down(b.lo[a] - origin[a]) / direction[a]);
                hi = up(up(b.hi[a] - origin[a]) / direction[a]);
            } else {
                lo = down(up(b.hi[a] - origin[a]) / direction[a]);
                hi = up(down(b.lo[a] - origin[a]) / direction[a]);
            }
            low = std::max(low, lo);
            high = std::min(high, hi);
        }
    }
    return high >= low;
}

struct ExactHit {
    bool hit{}, edge{}, coplanar{};
    Rational t{};
};

ExactHit triangle_hit_rational(const RVec& origin, const RVec& direction, Vec3 a, Vec3 b, Vec3 c) {
    auto ar = rational(a), e1 = subtract(rational(b), ar), e2 = subtract(rational(c), ar),
         d = direction, s = subtract(origin, ar), h = cross_exact(d, e2);
    Rational det = dot_exact(e1, h);
    if (det == 0) {
        return {false, false, dot_exact(s, cross_exact(e1, e2)) == 0, {}};
    }
    Rational u = dot_exact(s, h) / det;
    auto q = cross_exact(s, e1);
    Rational v = dot_exact(d, q) / det;
    if (u < 0 || v < 0 || u + v > 1) {
        return {};
    }
    Rational t = dot_exact(e2, q) / det;
    return {true, u == 0 || v == 0 || u + v == 1, false, t};
}

ExactHit triangle_hit_exact(Vec3 origin, Vec3 direction, Vec3 a, Vec3 b, Vec3 c) {
    return triangle_hit_rational(rational(origin), rational(direction), a, b, c);
}

// In a coplanar case clip the parameter interval against all three exact
// triangle halfplanes. An unrelated supporting plane cannot trigger a retry.
bool coplanar_overlap(const RVec& o, const RVec& d, Vec3 a, Vec3 b, Vec3 c, Rational low,
                      const Rational* high, Rational* touch = nullptr) {
    auto ar = rational(a), br = rational(b), cr = rational(c);
    auto n = cross_exact(subtract(br, ar), subtract(cr, ar));
    Rational upper = high ? *high : Rational(0);
    bool bounded = high != nullptr;
    for (const auto& edge : std::array<std::pair<RVec, RVec>, 3>{{{ar, br}, {br, cr}, {cr, ar}}}) {
        auto e = subtract(edge.second, edge.first);
        Rational value = dot_exact(cross_exact(e, subtract(o, edge.first)), n);
        Rational slope = dot_exact(cross_exact(e, d), n);
        if (slope == 0) {
            if (value < 0) {
                return false;
            }
        } else {
            Rational t = -value / slope;
            if (slope > 0) {
                if (t > low) {
                    low = t;
                }
            } else {
                if (!bounded || t < upper) {
                    upper = t;
                }
                bounded = true;
            }
        }
        if (bounded && upper < low) {
            return false;
        }
    }
    if (touch && bounded && upper == low) {
        *touch = low;
    }
    return !bounded || upper >= low;
}

struct FilterHit {
    bool hit{}, degenerate{}, boundary{};
};

FilterHit parity_hit(Vec3 origin, const RayInv& ray, Vec3 a, Vec3 b, Vec3 c,
                     std::uint64_t& fallbacks) {
    const Box tb{{std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}), std::min({a.z, b.z, c.z})},
                 {std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}), std::max({a.z, b.z, c.z})}};
    if (!ray_box_inv(tb, origin, ray, 0, std::numeric_limits<double>::infinity())) {
        return {};
    }
    const Vec3 direction = ray.dir;
    const auto e1i = sub_exact_vec(b, a), e2i = sub_exact_vec(c, a), si = sub_exact_vec(origin, a);
    const auto di = interval(direction), hi = cross_interval(di, e2i);
    const auto deti = dot_interval(e1i, hi);
    if (!uncertain(deti)) {
        const bool pos_det = deti.lo > 0;
        const auto ui = dot_interval(si, hi);
        if (!uncertain(ui)) {
            if (pos_det ? (ui.hi < 0) : (ui.lo > 0)) {
                return {};
            }
            const auto qi = cross_interval(si, e1i);
            const auto vi = dot_interval(di, qi);
            if (!uncertain(vi)) {
                if (pos_det ? (vi.hi < 0) : (vi.lo > 0)) {
                    return {};
                }
                const auto wi = deti - ui - vi;
                if (!uncertain(wi)) {
                    if (pos_det ? (wi.hi < 0) : (wi.lo > 0)) {
                        return {};
                    }
                    const auto ti = dot_interval(e2i, qi);
                    if (!uncertain(ti)) {
                        const bool hit = pos_det ? (ti.lo > 0) : (ti.hi < 0);
                        return {hit, false, false};
                    }
                }
            }
        }
    }
    ++fallbacks;
    auto hit = triangle_hit_exact(origin, direction, a, b, c);
    if (hit.coplanar) {
        return {false,
                coplanar_overlap(rational(origin), rational(direction), a, b, c, 0, nullptr)};
    }
    if (hit.hit && hit.t == 0) {
        return {false, false, true};
    }
    if (!hit.hit || hit.t < 0) {
        return {};
    }
    return {!hit.edge, hit.edge};
}

constexpr std::array<Vec3, 12> directions{{{.738179, .521087, .429771},
                                           {.193337, .834731, .515219},
                                           {-.623911, .270113, .733879},
                                           {.449213, -.781137, .434129},
                                           {.873119, .337871, -.351731},
                                           {-.271913, -.576187, .770731},
                                           {.311729, .922177, .229731},
                                           {-.912131, .179119, -.368177},
                                           {.537113, -.281831, -.794719},
                                           {-.151373, .638291, -.754111},
                                           {.713179, -.649771, .262331},
                                           {-.491719, -.337117, -.803129}}};
} // namespace

MeshQuery CompactMeshField::evaluate(Vec3 point) const {
    if (!std::isfinite(point.x) || !std::isfinite(point.y) || !std::isfinite(point.z)) {
        throw std::invalid_argument("Nonfinite query");
    }
    ++statistics_.queries;
    const QueryView view(data_.get());
    double best = std::numeric_limits<double>::infinity();
    double prune_upper = best;

    struct Pending {
        std::uint32_t index;
        double lb;
    };

    Pending stack[128];
    std::size_t sp = 0;
    std::vector<Pending> overflow;
    auto push = [&](std::uint32_t idx, double lb) {
        if (sp < 128) {
            stack[sp++] = {idx, lb};
        } else {
            overflow.push_back({idx, lb});
        }
    };
    auto empty = [&]() { return sp == 0 && overflow.empty(); };
    auto pop = [&]() {
        if (!overflow.empty()) {
            auto e = overflow.back();
            overflow.pop_back();
            return e;
        }
        return stack[--sp];
    };

    push(0, box_squared(view.node_box(0), point));
    while (!empty()) {
        const auto entry = pop();
        ++statistics_.nearest_nodes;
        // A decoded vertex is a genuine mesh point. This upper bound is independent
        // of the rounded triangle-distance result and cannot prune the nearest
        // face.
        if (entry.lb > prune_upper) {
            continue;
        }
        const auto [first, leaf_size] = node_range(view.node_rec(entry.index));
        if (!leaf_size) {
            const auto left = entry.index + 1, right = first;
            const auto a = box_squared(view.node_box(left), point),
                       b = box_squared(view.node_box(right), point);
            if (a < b) {
                if (b <= prune_upper) {
                    push(right, b);
                }
                if (a <= prune_upper) {
                    push(left, a);
                }
            } else {
                if (a <= prune_upper) {
                    push(left, a);
                }
                if (b <= prune_upper) {
                    push(right, b);
                }
            }
        } else {
            for (auto i = first; i < first + leaf_size; ++i) {
                const auto indices = view.triangle(i);
                const auto a = view.vertex(indices[0]), b = view.vertex(indices[1]),
                           c = view.vertex(indices[2]);
                ++statistics_.distance_triangles;
                const Box tb{{std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}),
                              std::min({a.z, b.z, c.z})},
                             {std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}),
                              std::max({a.z, b.z, c.z})}};
                const double tlb = box_squared(tb, point);
                if (tlb > prune_upper && tlb > best) {
                    continue;
                }
                double triangle_upper;
                const auto d = squared_triangle(point, a, b, c, prune_upper, best,
                                                statistics_.exact_fallbacks, triangle_upper);
                if (triangle_upper < prune_upper) {
                    prune_upper = triangle_upper;
                }
                if (d == 0) {
                    ++statistics_.exact_fallbacks;
                    if (boundary_exact(point, a, b, c)) {
                        return {0, true, true};
                    }
                }
                if (d < best) {
                    best = d;
                }
            }
        }
    }
    auto side = parity(point);
    if (!side.resolved || side.boundary) {
        return side;
    }
    return {std::sqrt(best) * side.distance, true, false};
}

MeshQuery CompactMeshField::classify(Vec3 point) const {
    if (!std::isfinite(point.x) || !std::isfinite(point.y) || !std::isfinite(point.z)) {
        throw std::invalid_argument("Nonfinite classification");
    }
    ++statistics_.classification_queries;
    return parity(point);
}

MeshQuery CompactMeshField::parity(Vec3 point) const {
    const QueryView view(data_.get());
    std::uint32_t stack[128];
    std::vector<std::uint32_t> overflow;
    for (std::size_t attempt = 0; attempt < directions.size(); ++attempt) {
        if (attempt) {
            ++statistics_.direction_retries;
        }
        const RayInv ray(directions[attempt]);
        std::size_t intersections = 0;
        bool degeneracy = false;
        std::size_t sp = 1;
        stack[0] = 0;
        overflow.clear();
        while ((sp > 0 || !overflow.empty()) && !degeneracy) {
            std::uint32_t index;
            if (!overflow.empty()) {
                index = overflow.back();
                overflow.pop_back();
            } else {
                index = stack[--sp];
            }
            ++statistics_.parity_nodes;
            if (!ray_box_inv(view.node_box(index), point, ray, 0,
                             std::numeric_limits<double>::infinity())) {
                continue;
            }
            const auto [first, leaf_size] = node_range(view.node_rec(index));
            if (!leaf_size) {
                if (sp + 2 <= 128) {
                    stack[sp++] = first;
                    stack[sp++] = index + 1;
                } else {
                    overflow.push_back(first);
                    overflow.push_back(index + 1);
                }
            } else {
                for (auto i = first; i < first + leaf_size; ++i) {
                    const auto indices = view.triangle(i);
                    ++statistics_.parity_triangles;
                    const auto hit =
                        parity_hit(point, ray, view.vertex(indices[0]), view.vertex(indices[1]),
                                   view.vertex(indices[2]), statistics_.exact_fallbacks);
                    if (hit.boundary) {
                        return {0, true, true};
                    }
                    if (hit.degenerate) {
                        degeneracy = true;
                        break;
                    }
                    intersections += hit.hit;
                }
            }
        }
        if (!degeneracy) {
            return {intersections % 2 ? -1. : 1., true, false};
        }
    }
    ++statistics_.unresolved;
    return {std::numeric_limits<double>::quiet_NaN(), false, false};
}

double CompactMeshField::query(Vec3 point) const {
    auto result = evaluate(point);
    if (!result.resolved) {
        throw std::runtime_error(
            "Compact parity direction retries exhausted: numerical_unresolved");
    }
    return result.distance;
}

MeshRayEvents CompactMeshField::ray(Vec3 origin, Vec3 direction, double low, double high) const {
    if (!(high > low) || !std::isfinite(low) || !std::isfinite(high) || !std::isfinite(origin.x) ||
        !std::isfinite(origin.y) || !std::isfinite(origin.z) || !std::isfinite(direction.x) ||
        !std::isfinite(direction.y) || !std::isfinite(direction.z) ||
        !std::isfinite(norm(direction)) || norm(direction) == 0) {
        throw std::invalid_argument("Invalid mesh measurement ray");
    }
    MeshRayEvents result;
    std::vector<Rational> events;
    auto lower = exact(low), upper = exact(high);
    std::vector<std::uint32_t> candidates, pending{0};
    while (!pending.empty()) {
        auto node = pending.back();
        pending.pop_back();
        if (!ray_box(node_box(data_.get(), node), origin, direction, low, high)) {
            continue;
        }
        const auto [first, count] = node_range(node_record(data_.get(), node));
        if (count) {
            for (auto i = first; i < first + count; ++i) {
                candidates.push_back(i);
            }
        } else {
            pending.push_back(first);
            pending.push_back(node + 1);
        }
    }
    for (auto i : candidates) {
        auto indices = triangle(i);
        ++result.triangle_tests;
        auto hit = triangle_hit_exact(origin, direction, vertex(indices[0]), vertex(indices[1]),
                                      vertex(indices[2]));
        if (hit.coplanar) {
            Rational touch = lower - 1;
            if (coplanar_overlap(rational(origin), rational(direction), vertex(indices[0]),
                                 vertex(indices[1]), vertex(indices[2]), lower, &upper, &touch)) {
                result.coplanar = true;
                if (touch >= lower && touch <= upper) {
                    if (touch > lower && touch < upper) {
                        events.push_back(touch);
                    }
                } else {
                    result.unresolved = true;
                }
            }
            continue;
        }
        if (hit.hit && hit.t > lower && hit.t < upper) {
            events.push_back(hit.t);
        }
    }
    if (result.unresolved) {
        return result;
    }
    std::sort(events.begin(), events.end());
    auto end = std::unique(events.begin(), events.end());
    result.exact_shared_events = events.end() - end;
    events.erase(end, events.end());
    std::vector<double> times{low};
    for (const auto& t : events) {
        auto value = t.convert_to<double>();
        if (value <= times.back() || value >= high) {
            result.unresolved = true;
            return result;
        }
        times.push_back(value);
    }
    times.push_back(high);
    std::vector<int> signs;
    auto ro = rational(origin), rd = rational(direction);
    std::vector<Rational> cuts{lower};
    cuts.insert(cuts.end(), events.begin(), events.end());
    cuts.push_back(upper);
    for (std::size_t i = 1; i < cuts.size(); ++i) {
        Rational mid = (cuts[i - 1] + cuts[i]) / 2;
        RVec point{ro.x + rd.x * mid, ro.y + rd.y * mid, ro.z + rd.z * mid};
        Vec3 rounded{point.x.convert_to<double>(), point.y.convert_to<double>(),
                     point.z.convert_to<double>()};
        auto rp = rational(rounded);
        Vec3 error{};
        Rational delta[3] = {point.x - rp.x, point.y - rp.y, point.z - rp.z};
        for (unsigned a = 0; a < 3; ++a) {
            if (delta[a] < 0) {
                delta[a] = -delta[a];
            }
            error[a] = up(delta[a].convert_to<double>());
            while (exact(error[a]) < delta[a]) {
                error[a] = up(error[a]);
            }
        }
        bool resolved = false;
        for (auto parity_direction : directions) {
            std::size_t crossings = 0;
            bool degenerate = false;
            auto d = rational(parity_direction);
            pending = {0};
            candidates.clear();
            while (!pending.empty()) {
                auto node = pending.back();
                pending.pop_back();
                auto box = node_box(data_.get(), node);
                for (unsigned a = 0; a < 3; ++a) {
                    box.lo[a] = down(box.lo[a] - error[a]);
                    box.hi[a] = up(box.hi[a] + error[a]);
                }
                if (!ray_box(box, rounded, parity_direction, 0,
                             std::numeric_limits<double>::infinity())) {
                    continue;
                }
                const auto [first, count] = node_range(node_record(data_.get(), node));
                if (count) {
                    for (auto j = first; j < first + count; ++j) {
                        candidates.push_back(j);
                    }
                } else {
                    pending.push_back(first);
                    pending.push_back(node + 1);
                }
            }
            for (auto j : candidates) {
                auto ids = triangle(j);
                auto a = vertex(ids[0]), b = vertex(ids[1]), c = vertex(ids[2]);
                auto hit = triangle_hit_rational(point, d, a, b, c);
                if (hit.coplanar) {
                    if (coplanar_overlap(point, d, a, b, c, 0, nullptr)) {
                        degenerate = true;
                        break;
                    }
                } else if (hit.hit && hit.t == 0) {
                    result.unresolved = true;
                    return result;
                } else if (hit.hit && hit.t > 0) {
                    if (hit.edge) {
                        degenerate = true;
                        break;
                    }
                    ++crossings;
                }
            }
            if (!degenerate) {
                signs.push_back(crossings % 2 ? -1 : 1);
                resolved = true;
                break;
            }
        }
        if (!resolved) {
            result.unresolved = true;
            return result;
        }
    }
    for (std::size_t i = 1; i < times.size() - 1; ++i) {
        if (signs[i - 1] != signs[i]) {
            result.transitions.push_back(times[i]);
        } else {
            result.tangencies.push_back(times[i]);
        }
    }
    return result;
}
} // namespace sdf
