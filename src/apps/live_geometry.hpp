#pragma once
#include "live_sampling.hpp"
#include "sdf/surface.hpp"
#include <map>
#include <set>

namespace live {
using namespace sdf;

inline double squared(Vec3 v) {
    return dot(v, v);
}

inline double segment_squared(Vec3 p, Vec3 a, Vec3 b) {
    const auto edge = b - a;
    return squared(p - a - edge * std::clamp(dot(p - a, edge) / squared(edge), 0., 1.));
}

struct Primitive {
    Vec3 a, b, c;

    double distance_squared(Vec3 p, bool curve) const {
        if (curve) {
            return segment_squared(p, a, b);
        }
        // Find which corner, edge or side of the triangle is nearest (Ericson,
        // Real-Time Collision Detection, section 5.1.5).
        const Vec3 ab = b - a, ac = c - a, ap = p - a, bp = p - b, cp = p - c;
        const double d1 = dot(ab, ap), d2 = dot(ac, ap);
        if (d1 <= 0 && d2 <= 0) {
            return squared(ap);
        }
        const double d3 = dot(ab, bp), d4 = dot(ac, bp);
        if (d3 >= 0 && d4 <= d3) {
            return squared(bp);
        }
        if (d1 * d4 <= d3 * d2 && d1 >= 0 && d3 <= 0) {
            return squared(ap - ab * (d1 / (d1 - d3)));
        }
        const double d5 = dot(ab, cp), d6 = dot(ac, cp);
        if (d6 >= 0 && d5 <= d6) {
            return squared(cp);
        }
        if (d5 * d2 <= d1 * d6 && d2 >= 0 && d6 <= 0) {
            return squared(ap - ac * (d2 / (d2 - d6)));
        }
        const double u = d4 - d3, v = d5 - d6;
        if (d3 * d6 <= d5 * d4 && u >= 0 && v >= 0) {
            return squared(bp - (c - b) * (u / (u + v)));
        }
        const Vec3 n = cross(ab, ac);
        const double h = dot(ap, n);
        return h * h / squared(n);
    }

    // Half-open edges in projection give one crossing on shared edges.
    bool crosses(Vec3 p) const {
        bool inside = false;
        const auto edge = [&](Vec3 u, Vec3 v) {
            if (u.z > v.z) {
                std::swap(u, v);
            }
            if (u.z <= p.z && p.z < v.z && (p.y - u.y) * (v.z - u.z) < (v.y - u.y) * (p.z - u.z)) {
                inside = !inside;
            }
        };
        edge(a, b);
        edge(b, c);
        edge(c, a);
        const auto n = cross(b - a, c - a);
        return inside && n.x != 0 && dot(n, a - p) / n.x > 0;
    }
};

// A small, floating-point reference for the interactive demo. Closed meshes use
// odd/even ray crossings. Curves use the distance to a union of equal-radius capsules.
class Geometry {
    struct Node {
        Vec3 lo{1, 1, 1}, hi{-1, -1, -1};
        unsigned start{}, end{}, left{}, right{};

        double bound(Vec3 p) const {
            double d = 0;
            for (int i = 0; i < 3; ++i) {
                const double delta = std::max({0., lo[i] - p[i], p[i] - hi[i]});
                d += delta * delta;
            }
            return d;
        }
    };

    std::vector<Primitive> faces;
    std::vector<Node> nodes;
    double radius;

    unsigned build(unsigned start, unsigned end) {
        const unsigned index = nodes.size();
        nodes.emplace_back();
        Node n;
        n.start = start;
        n.end = end;
        for (unsigned i = start; i < end; ++i) {
            for (auto p : {faces[i].a, faces[i].b, faces[i].c}) {
                for (int j = 0; j < 3; ++j) {
                    n.lo[j] = std::min(n.lo[j], p[j]);
                    n.hi[j] = std::max(n.hi[j], p[j]);
                }
            }
        }
        if (end - start > 6) {
            const auto d = n.hi - n.lo;
            const int axis = d.x > d.y && d.x > d.z ? 0 : (d.y > d.z ? 1 : 2);
            const auto mid = (start + end) / 2;
            std::nth_element(faces.begin() + start, faces.begin() + mid, faces.begin() + end,
                             [axis](const Primitive& a, const Primitive& b) {
                                 return (a.a + a.b + a.c)[axis] < (b.a + b.b + b.c)[axis];
                             });
            n.left = build(start, mid);
            n.right = build(mid, end);
        }
        nodes[index] = n;
        return index;
    }

    void nearest(unsigned index, Vec3 p, double& best) const {
        const auto& node = nodes[index];
        if (!node.left) {
            for (auto i = node.start; i < node.end; ++i) {
                best = std::min(best, faces[i].distance_squared(p, radius > 0));
            }
            return;
        }
        auto a = node.left, b = node.right;
        double da = nodes[a].bound(p), db = nodes[b].bound(p);
        if (da > db) {
            std::swap(a, b);
            std::swap(da, db);
        }
        if (da < best) {
            nearest(a, p, best);
        }
        if (db < best) {
            nearest(b, p, best);
        }
    }

    bool inside(unsigned index, Vec3 p) const {
        const auto& n = nodes[index];
        if (p.x > n.hi.x || p.y < n.lo.y || p.y > n.hi.y || p.z < n.lo.z || p.z > n.hi.z) {
            return false;
        }
        if (n.left) {
            return inside(n.left, p) != inside(n.right, p);
        }
        bool parity = false;
        for (auto i = n.start; i < n.end; ++i) {
            parity ^= faces[i].crosses(p);
        }
        return parity;
    }

  public:
    Geometry(std::vector<Primitive> primitives, double r)
        : faces(std::move(primitives)), radius(r) {
        build(0, faces.size());
    }

    double operator()(Vec3 p) const {
        double best = 16;
        nearest(0, p, best);
        const auto d = std::sqrt(best);
        return radius > 0 ? d - radius : (inside(0, p) ? -d : d);
    }
};

// A distance, a draw from its surface and known points along its thin parts.
struct Shape {
    Distance distance;
    Sampler surface;
    std::vector<Vec3> centres;
};

inline Shape mesh(const double* coords, unsigned count) {
    Surface surface;
    std::map<std::array<double, 3>, unsigned> ids;
    std::map<std::pair<unsigned, unsigned>, int> winding;
    std::set<std::array<std::uint32_t, 3>> seen;
    std::vector<Primitive> faces;
    for (unsigned i = 0; i < count; ++i) {
        std::array<std::uint32_t, 3> tri;
        for (auto& id : tri) {
            const Vec3 v{coords[0], coords[1], coords[2]};
            coords += 3;
            if (!Box{}.contains(v)) {
                throw std::invalid_argument("Invalid mesh coordinates.");
            }
            const auto entry = ids.emplace(std::array<double, 3>{v.x, v.y, v.z}, ids.size());
            if (entry.second) {
                surface.vertices.push_back(v);
            }
            id = entry.first->second;
        }
        auto sorted = tri;
        std::sort(sorted.begin(), sorted.end());
        if (!seen.insert(sorted).second) {
            throw std::invalid_argument("Remove duplicate faces from the mesh.");
        }
        const auto& v = surface.vertices;
        Primitive t{v[tri[0]], v[tri[1]], v[tri[2]]};
        if (squared(cross(t.b - t.a, t.c - t.a)) < 1e-24) {
            throw std::invalid_argument("Remove zero-area or very small triangles.");
        }
        for (int j = 0; j < 3; ++j) {
            const auto a = tri[j], b = tri[(j + 1) % 3];
            winding[std::minmax(a, b)] += a < b ? 1 : -1;
        }
        faces.push_back(t);
        surface.triangles.push_back(tri);
    }
    if (!surface_topology(surface).closed_manifold()) {
        throw std::invalid_argument(
            "Open or non-manifold mesh. Close holes and remove duplicate faces.");
    }
    for (const auto& edge : winding) {
        if (edge.second) {
            throw std::invalid_argument(
                "Inconsistent face directions. Recalculate outward normals.");
        }
    }
    // Uniform by area, in input order. Geometry may reorder its own copy.
    std::vector<double> areas;
    double total = 0;
    for (const auto& t : faces) {
        total += .5 * norm(cross(t.b - t.a, t.c - t.a));
        areas.push_back(total);
    }
    const auto draw = [faces, areas](std::mt19937_64& rng) {
        const auto at = std::upper_bound(areas.begin(), areas.end(), unit(rng) * areas.back());
        const auto& t = faces[std::min<std::size_t>(at - areas.begin(), faces.size() - 1)];
        const double u = std::sqrt(unit(rng)), v = unit(rng);
        return t.a * (1 - u) + t.b * (u * (1 - v)) + t.c * (u * v);
    };
    // An import has no known centre lines, so nothing to count as a thin part.
    return {Geometry(std::move(faces), 0), draw, {}};
}

inline double planar(double x, double y) {
    return std::sqrt(x * x + y * y);
}

inline double gear(Vec3 p) {
    const double r = planar(p.x, p.y);
    // Fold the profile into a 30 degree sector for the teeth and a 60 degree
    // sector for the lightening holes.
    const double a = std::abs(p.x), b = std::abs(p.y);
    constexpr double k = 0.8660254037844386;
    const double x = std::max({a, b, k * a + .5 * b, k * b + .5 * a});
    const double y = std::sqrt(std::max(0., r * r - x * x));
    const double teeth = std::max(x - .86, y + .22 * (x - .73) - .094);
    const double hole = std::min(planar(a - .46, b), planar(a - .23, b - .46 * k));
    const double plate = std::max({std::min(r - .7, teeth), .126 - hole, std::abs(p.z) - .119});
    const double boss = std::max(r - .266, std::abs(p.z) - .21);
    return std::max(std::min(plate, boss), .124 - r);
}

inline double orbits(Vec3 p) {
    const auto ring = [](double x, double y, double z, double r) {
        return planar(planar(x, y) - r, z) - .046;
    };
    return std::min({norm(p) - .23, ring(p.x, p.y, p.z, .84), ring(p.y, p.z, p.x, .66),
                     ring(p.z, p.x, p.y, .48)});
}

inline double lattice(Vec3 p) {
    const auto hole = [](double v) { return std::min(std::abs(v), std::abs(std::abs(v) - .4)); };
    const double x = hole(p.x), y = hole(p.y), z = hole(p.z);
    const double bore = std::min({planar(x, y), planar(y, z), planar(z, x)});
    const double box = norm({std::max(std::abs(p.x) - .5, 0.), std::max(std::abs(p.y) - .5, 0.),
                             std::max(std::abs(p.z) - .5, 0.)}) -
                       .106;
    return std::max(box, .146 - bore);
}

inline Distance formula(unsigned id) {
    if (id == 1) {
        return gear;
    }
    if (id == 3) {
        return lattice;
    }
    const auto path = [id](double s) -> Vec3 {
        const double t = s * 6.283185307179586;
        if (id == 0) {
            return {.245 * (std::sin(t) + 2 * std::sin(2 * t)),
                    .245 * (std::cos(t) - 2 * std::cos(2 * t)), -.245 * std::sin(3 * t)};
        }
        return {.54 * std::cos(4 * t), 1.45 * (s - .5), .54 * std::sin(4 * t)};
    };
    std::vector<Primitive> edges;
    auto a = path(0);
    for (int i = 1; i <= 192; ++i) {
        auto b = path(i / 192.);
        // Keep the same polyline across native and browser libm implementations.
        for (int j = 0; j < 3; ++j) {
            b[j] = std::round(b[j] * 1e9) * 1e-9;
        }
        edges.push_back({a, b, b});
        a = b;
    }
    return Geometry(std::move(edges), id == 0 ? .156 : .088);
}

constexpr unsigned orbits_id = 2;
constexpr unsigned cube_id = 3;
constexpr unsigned ring_id = 5;
constexpr unsigned mesh_id = 6;
constexpr double tau = 6.283185307179586;

// Points inside the thin parts of each built-in shape. A field that gives one
// of them a value of zero or more has lost that part.
inline std::vector<Vec3> centre_points(unsigned id) {
    std::vector<Vec3> result;
    if (id == 1) {
        for (int i = 0; i < 12; ++i) {
            const double a = tau * i / 12;
            for (int j = 0; j < 24; ++j) {
                const double r = .70 + .16 * (j + .5) / 24;
                result.push_back({r * std::cos(a), r * std::sin(a), 0});
            }
        }
        return result;
    }
    if (id == 3) {
        for (double a : {-.2, .2}) {
            for (double b : {-.2, .2}) {
                for (int j = 0; j < 64; ++j) {
                    const double t = (j + .5) / 64. - .5;
                    result.push_back({t, a, b});
                    result.push_back({b, t, a});
                    result.push_back({a, b, t});
                }
            }
        }
        return result;
    }
    for (int i = 0; i < 256; ++i) {
        const double u = i / 256., a = u * tau;
        const double c = std::cos(a), s = std::sin(a);
        if (id == 0) {
            result.push_back({.245 * (s + 2 * std::sin(2 * a)), .245 * (c - 2 * std::cos(2 * a)),
                              -.245 * std::sin(3 * a)});
        } else if (id == 2) {
            result.push_back({.84 * c, .84 * s, 0});
            result.push_back({0, .66 * c, .66 * s});
            result.push_back({.48 * s, 0, .48 * c});
        } else if (id == 4) {
            result.push_back({.54 * std::cos(4 * a), 1.45 * (u - .5), .54 * std::sin(4 * a)});
        } else {
            result.push_back({.55 * c, .55 * s, 0});
        }
    }
    return result;
}

// The same shape after a rigid motion. `back` undoes `there`.
template <class There, class Back> Shape moved(const Shape& shape, There there, Back back) {
    const Distance distance = [source = shape.distance, back](Vec3 p) { return source(back(p)); };
    Shape result{distance, CrossingSampler(distance), shape.centres};
    for (auto& p : result.centres) {
        p = there(p);
        // Rounding errors must not decide which side of a split at zero a point is on.
        for (int k = 0; k < 3; ++k) {
            p[k] = std::round(p[k] * 1e9) * 1e-9;
        }
    }
    return result;
}

inline Shape upright_orbits() {
    return {orbits, CrossingSampler(orbits), centre_points(orbits_id)};
}

inline Shape shape(unsigned id) {
    if (id == orbits_id) {
        // Turned by 30 degrees about y. How many points an 8 KiB grid keeps depends on
        // the position, and this one is typical of those in tests/live_positions.csv.
        constexpr double c = .8660254037844386, s = .5;
        return moved(
            upright_orbits(),
            [=](Vec3 p) -> Vec3 { return {c * p.x + s * p.z, p.y, c * p.z - s * p.x}; },
            [=](Vec3 p) -> Vec3 { return {c * p.x - s * p.z, p.y, c * p.z + s * p.x}; });
    }
    if (id == ring_id) {
        const std::shared_ptr<Oracle> ring = analytic_oracle("torus", .04);
        return {[ring](Vec3 p) { return ring->distance(p); },
                [ring](std::mt19937_64& rng) { return ring->surface(rng); }, centre_points(id)};
    }
    const Distance distance = formula(id);
    return {distance, CrossingSampler(distance), centre_points(id)};
}
} // namespace live
