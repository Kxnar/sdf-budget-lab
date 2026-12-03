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
double down(double x) {
    if (std::isnan(x) || x == -std::numeric_limits<double>::infinity()) {
        return x;
    }
    if (x == 0) {
        return -std::numeric_limits<double>::denorm_min();
    }
    auto word = double_bits(x);
    word = x > 0 ? word - 1 : word + 1;
    std::memcpy(&x, &word, 8);
    return x;
}

double up(double x) {
    if (std::isnan(x) || x == std::numeric_limits<double>::infinity()) {
        return x;
    }
    if (x == 0) {
        return std::numeric_limits<double>::denorm_min();
    }
    auto word = double_bits(x);
    word = x > 0 ? word + 1 : word - 1;
    std::memcpy(&x, &word, 8);
    return x;
}

Box node_box(const unsigned char* p, std::uint32_t index) {
    auto b = mesh_domain(p);
    auto n = node_record(p, index);
    for (unsigned a = 0; a < 3; ++a) {
        auto lo = b.lo[a], width = b.hi[a] - lo;
        // The declared domain is exactly [-1,1], so the product 2*q is exact.
        auto lower = down(width * read_uint_le(n + 2 * a, 2) / 65535.);
        auto upper = up(width * read_uint_le(n + 6 + 2 * a, 2) / 65535.);
        b.lo[a] = down(lo + lower);
        b.hi[a] = up(lo + upper);
    }
    return b;
}

// Each elementary operation encloses its exact real result by directed one-step
// widening under IEEE round-to-nearest. No empirical epsilon decides a sign.
struct Interval {
    double lo, hi;
};

Interval operator+(Interval a, Interval b) {
    return {down(a.lo + b.lo), up(a.hi + b.hi)};
}

Interval operator-(Interval a, Interval b) {
    return {down(a.lo - b.hi), up(a.hi - b.lo)};
}

Interval operator*(Interval a, Interval b) {
    double p[4] = {a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi};
    return {down(*std::min_element(p, p + 4)), up(*std::max_element(p, p + 4))};
}

bool uncertain(Interval x) {
    return !(x.lo > 0 || x.hi < 0);
}

struct IVec {
    Interval x, y, z;
};

IVec interval(Vec3 p) {
    return {{p.x, p.x}, {p.y, p.y}, {p.z, p.z}};
}

IVec operator-(IVec a, IVec b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}

IVec cross_interval(IVec a, IVec b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

Interval dot_interval(IVec a, IVec b) {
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

Interval square(Interval x) {
    auto lo = uncertain(x) ? 0. : std::min(std::abs(x.lo), std::abs(x.hi));
    auto hi = std::max(std::abs(x.lo), std::abs(x.hi));
    return {std::max(0., down(lo * lo)), up(hi * hi)};
}

double squared_triangle(Vec3 p, Vec3 a, Vec3 b, Vec3 c, std::uint64_t& fallbacks, double& upper) {
    auto ab = b - a, ac = c - a, n = cross(ab, ac);
    double nn = dot(n, n), height = dot(p - a, n);
    auto ai = interval(a), bi = interval(b), ci = interval(c), pi = interval(p);
    auto ni = cross_interval(bi - ai, ci - ai);
    auto hi = dot_interval(pi - ai, ni);
    auto scale = std::max({dot(ab, ab), dot(ac, ac), dot(c - b, c - b)});
    // Conditioning is a performance choice only: uncertain signs always use exact
    // arithmetic, and skinny triangles bypass the unstable projection formula.
    if (nn <= 1e-12 * scale * scale || uncertain(hi)) {
        ++fallbacks;
        return exact_squared(p, a, b, c, upper);
    }
    Interval side[3] = {dot_interval(cross_interval(bi - ai, pi - ai), ni),
                        dot_interval(cross_interval(ci - bi, pi - bi), ni),
                        dot_interval(cross_interval(ai - ci, pi - ci), ni)};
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
    for (const auto& edge : std::array<std::pair<Vec3, Vec3>, 3>{{{a, b}, {b, c}, {c, a}}}) {
        auto e = edge.second - edge.first;
        auto t = std::clamp(dot(p - edge.first, e) / dot(e, e), 0., 1.);
        auto delta = p - edge.first - e * t;
        auto distance = dot(delta, delta);
        if (distance < best) {
            best = distance;
            chosen_a = edge.first;
            chosen_b = edge.second;
            chosen_t = t;
        }
    }
    auto ei = interval(chosen_b) - interval(chosen_a);
    auto si = interval(p) - interval(chosen_a);
    Interval ti{chosen_t, chosen_t};
    IVec di{si.x - ei.x * ti, si.y - ei.y * ti, si.z - ei.z * ti};
    upper = (square(di.x) + square(di.y) + square(di.z)).hi;
    return best;
}

double box_squared(Box b, Vec3 p) {
    double result = 0;
    for (unsigned a = 0; a < 3; ++a) {
        auto d = std::max({down(b.lo[a] - p[a]), down(p[a] - b.hi[a]), 0.});
        result = std::max(0., down(result + std::max(0., down(d * d))));
    }
    return result;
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

FilterHit parity_hit(Vec3 origin, Vec3 direction, Vec3 a, Vec3 b, Vec3 c,
                     std::uint64_t& fallbacks) {
    auto e1 = b - a, e2 = c - a, s = origin - a, h = cross(direction, e2), q = cross(s, e1);
    auto det = dot(e1, h), u = dot(s, h), v = dot(direction, q), t = dot(e2, q), w = det - u - v;
    auto e1i = interval(b) - interval(a), e2i = interval(c) - interval(a),
         si = interval(origin) - interval(a);
    auto di = interval(direction), hi = cross_interval(di, e2i), qi = cross_interval(si, e1i);
    auto deti = dot_interval(e1i, hi), ui = dot_interval(si, hi), vi = dot_interval(di, qi),
         ti = dot_interval(e2i, qi);
    auto wi = deti - ui - vi;
    if (!uncertain(deti) && !uncertain(ui) && !uncertain(vi) && !uncertain(wi) && !uncertain(ti)) {
        if (det < 0) {
            u = -u;
            v = -v;
            w = -w;
            t = -t;
        }
        return {u > 0 && v > 0 && w > 0 && t > 0, false};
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
    double best = std::numeric_limits<double>::infinity();
    double prune_upper = best;
    std::vector<std::uint32_t> pending{0};
    while (!pending.empty()) {
        auto index = pending.back();
        pending.pop_back();
        ++statistics_.nearest_nodes;
        // A decoded vertex is a genuine mesh point. This upper bound is independent
        // of the rounded triangle-distance result and cannot prune the nearest
        // face.
        if (box_squared(node_box(data_.get(), index), point) > prune_upper) {
            continue;
        }
        const auto [first, leaf_size] = node_range(node_record(data_.get(), index));
        if (!leaf_size) {
            auto left = index + 1, right = first;
            auto a = box_squared(node_box(data_.get(), left), point),
                 b = box_squared(node_box(data_.get(), right), point);
            if (a < b) {
                pending.push_back(right);
                pending.push_back(left);
            } else {
                pending.push_back(left);
                pending.push_back(right);
            }
        } else {
            for (auto i = first; i < first + leaf_size; ++i) {
                auto indices = triangle(i);
                auto a = vertex(indices[0]), b = vertex(indices[1]), c = vertex(indices[2]);
                ++statistics_.distance_triangles;
                double triangle_upper;
                auto d =
                    squared_triangle(point, a, b, c, statistics_.exact_fallbacks, triangle_upper);
                prune_upper = std::min(prune_upper, triangle_upper);
                if (d == 0) {
                    ++statistics_.exact_fallbacks;
                    if (boundary_exact(point, a, b, c)) {
                        return {0, true, true};
                    }
                }
                best = std::min(best, d);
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
    std::vector<std::uint32_t> pending;
    for (std::size_t attempt = 0; attempt < directions.size(); ++attempt) {
        if (attempt) {
            ++statistics_.direction_retries;
        }
        std::size_t intersections = 0;
        bool degeneracy = false;
        pending = {0};
        while (!pending.empty() && !degeneracy) {
            auto index = pending.back();
            pending.pop_back();
            ++statistics_.parity_nodes;
            if (!ray_box(node_box(data_.get(), index), point, directions[attempt], 0,
                         std::numeric_limits<double>::infinity())) {
                continue;
            }
            const auto [first, leaf_size] = node_range(node_record(data_.get(), index));
            if (!leaf_size) {
                pending.push_back(first);
                pending.push_back(index + 1);
            } else {
                for (auto i = first; i < first + leaf_size; ++i) {
                    auto indices = triangle(i);
                    ++statistics_.parity_triangles;
                    auto hit = parity_hit(point, directions[attempt], vertex(indices[0]),
                                          vertex(indices[1]), vertex(indices[2]),
                                          statistics_.exact_fallbacks);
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
