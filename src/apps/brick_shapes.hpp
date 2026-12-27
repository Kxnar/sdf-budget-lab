#pragma once
#include "fair_shapes.hpp"
#include "sdf/field.hpp"
#include <algorithm>
#include <functional>
#include <numeric>

namespace brick {
using namespace sdf;
using fair::circle;
using fair::length;
using fair::pi;
using fair::product;

struct Topology {
    int components{}, chi{};
};

// Distance to a polyline of equal-radius capsules, with a small box hierarchy.
class Tube {
    struct Segment {
        Vec3 a, b;
    };

    struct Node {
        Vec3 lo{9, 9, 9}, hi{-9, -9, -9};
        std::size_t start{}, end{}, left{}, right{};

        double squared(Vec3 p) const {
            double sum = 0;
            for (int k = 0; k < 3; ++k) {
                const double d = std::max({0., lo[k] - p[k], p[k] - hi[k]});
                sum += d * d;
            }
            return sum;
        }
    };

    std::vector<Segment> segments_;
    std::vector<Node> nodes_;
    double radius_;

    std::size_t build(std::size_t start, std::size_t end) {
        const auto index = nodes_.size();
        nodes_.emplace_back();
        Node n;
        n.start = start;
        n.end = end;
        for (auto i = start; i < end; ++i) {
            for (auto p : {segments_[i].a, segments_[i].b}) {
                for (int k = 0; k < 3; ++k) {
                    n.lo[k] = std::min(n.lo[k], p[k]);
                    n.hi[k] = std::max(n.hi[k], p[k]);
                }
            }
        }
        // Consecutive segments are neighbours, so halving the range is enough.
        if (end - start > 4) {
            n.left = build(start, (start + end) / 2);
            n.right = build((start + end) / 2, end);
        }
        nodes_[index] = n;
        return index;
    }

    void nearest(std::size_t index, Vec3 p, double& best) const {
        const auto& n = nodes_[index];
        if (!n.left) {
            for (auto i = n.start; i < n.end; ++i) {
                const auto edge = segments_[i].b - segments_[i].a, q = p - segments_[i].a;
                const auto d = q - edge * std::clamp(dot(q, edge) / dot(edge, edge), 0., 1.);
                best = std::min(best, dot(d, d));
            }
            return;
        }
        auto a = n.left, b = n.right;
        if (nodes_[a].squared(p) > nodes_[b].squared(p)) {
            std::swap(a, b);
        }
        for (auto child : {a, b}) {
            if (nodes_[child].squared(p) < best) {
                nearest(child, p, best);
            }
        }
    }

  public:
    Tube(const std::function<Vec3(double)>& path, int count, double radius) : radius_(radius) {
        auto a = path(0);
        for (int i = 1; i <= count; ++i) {
            auto b = path(double(i) / count);
            for (int k = 0; k < 3; ++k) {
                b[k] = std::round(b[k] * 1e9) * 1e-9;
            }
            segments_.push_back({a, b});
            a = b;
        }
        build(0, segments_.size());
    }

    double operator()(Vec3 p) const {
        double best = 1e9;
        nearest(0, p, best);
        return std::sqrt(best) - radius_;
    }
};

struct Solid {
    std::string name;
    Distance distance;
    // Points inside thin parts. Empty for thick shapes.
    std::vector<Vec3> centres;
    Topology expected;
};

inline double ring(double x, double y, double z, double major, double minor) {
    return length(length(x, y) - major, z) - minor;
}

// The six development shapes: the formulas and centre probes of the earlier
// small-budget comparison. Topology is taken from the reference extraction.
inline Solid development(int id) {
    const auto knot = [](double s) -> Vec3 {
        const double t = 2 * pi * s;
        return {.245 * (std::sin(t) + 2 * std::sin(2 * t)),
                .245 * (std::cos(t) - 2 * std::cos(2 * t)), -.245 * std::sin(3 * t)};
    };
    const auto spring = [](double s) -> Vec3 {
        return {.54 * std::cos(8 * pi * s), 1.45 * (s - .5), .54 * std::sin(8 * pi * s)};
    };
    const auto gear = [](Vec3 p) {
        const double r = length(p.x, p.y), a = std::abs(p.x), b = std::abs(p.y);
        constexpr double k = 0.8660254037844386;
        const double x = std::max({a, b, k * a + .5 * b, k * b + .5 * a});
        const double y = std::sqrt(std::max(0., r * r - x * x));
        const double teeth = std::max(x - .86, y + .22 * (x - .73) - .094);
        const double hole = std::min(length(a - .46, b), length(a - .23, b - .46 * k));
        const double plate = std::max({std::min(r - .7, teeth), .126 - hole, std::abs(p.z) - .119});
        const double boss = std::max(r - .266, std::abs(p.z) - .21);
        return std::max(std::min(plate, boss), .124 - r);
    };
    const auto orbits = [](Vec3 p) {
        return std::min({norm(p) - .23, ring(p.x, p.y, p.z, .84, .046),
                         ring(p.y, p.z, p.x, .66, .046), ring(p.z, p.x, p.y, .48, .046)});
    };
    const auto cube = [](Vec3 p) {
        const auto hole = [](double v) {
            return std::min(std::abs(v), std::abs(std::abs(v) - .4));
        };
        const double x = hole(p.x), y = hole(p.y), z = hole(p.z);
        const double bore = std::min({length(x, y), length(y, z), length(z, x)});
        const double box = norm({std::max(std::abs(p.x) - .5, 0.), std::max(std::abs(p.y) - .5, 0.),
                                 std::max(std::abs(p.z) - .5, 0.)}) -
                           .106;
        return std::max(box, .146 - bore);
    };
    const auto hoop = [](Vec3 p) { return ring(p.x, p.y, p.z, .55, .04); };
    const std::array<const char*, 6> names{"Knot", "Gear", "Orbits", "Cube", "Spring", "Ring"};
    const std::array<Distance, 6> fields{Tube(knot, 192, .156),   gear, orbits, cube,
                                         Tube(spring, 192, .088), hoop};
    Solid solid{names.at(id), fields.at(id), {}, {}};
    auto& c = solid.centres;
    for (int i = 0; i < 256; ++i) {
        const double s = i / 256.;
        const Vec3 v = circle(2 * pi * s);
        if (id == 0 || id == 4) {
            c.push_back(id == 0 ? knot(s) : spring(s));
        } else if (id == 2) {
            c.insert(c.end(), {v * .84, {0, .66 * v.x, .66 * v.y}, {.48 * v.y, 0, .48 * v.x}});
        } else if (id == 5) {
            c.push_back(v * .55);
        }
    }
    for (int i = 0; id == 1 && i < 288; ++i) {
        c.push_back(circle(2 * pi * (i / 24) / 12) * (.70 + .16 * (i % 24 + .5) / 24));
    }
    for (int i = 0; id == 3 && i < 256; ++i) {
        const double t = (i % 64 + .5) / 64 - .5, a = i & 64 ? .2 : -.2, b = i & 128 ? .2 : -.2;
        c.insert(c.end(), {{t, a, b}, {b, t, a}, {a, b, t}});
    }
    return solid;
}

// Exact signed distance to a simple polygon in the xy plane.
inline double polygon(const std::vector<Vec3>& v, double x, double y) {
    double best = 1e9;
    bool inside = false;
    for (std::size_t i = 0, j = v.size() - 1; i < v.size(); j = i++) {
        best =
            std::min(best, fair::segment(x - v[j].x, y - v[j].y, v[i].x - v[j].x, v[i].y - v[j].y));
        if ((v[i].y > y) != (v[j].y > y) &&
            x < (v[j].x - v[i].x) * (y - v[i].y) / (v[j].y - v[i].y) + v[i].x) {
            inside = !inside;
        }
    }
    return inside ? -best : best;
}

constexpr int fresh_count = 16, thin_count = 8;

// Random members of sixteen families, moved by a random rotation and shift.
// Every distance is exact up to the polyline approximation of the curves.
inline Solid fresh(int id, std::uint64_t seed) {
    std::mt19937_64 rng(seed + std::uint64_t(id));
    const double a = unit(rng), b = unit(rng), c = unit(rng);
    std::array<Vec3, 3> axes{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    Vec3 shift;
    fair::transform(rng, axes, shift);
    Solid s;
    auto& mid = s.centres;
    Distance local;
    const auto along = [&](const std::function<Vec3(double)>& path) {
        for (int i = 0; i < 256; ++i) {
            mid.push_back(path((i + .5) / 256));
        }
    };
    switch (id) {
    case 0: {
        const double major = .50 + .15 * a, minor = .020 + .015 * b;
        s = {"hoop", {}, {}, {1, 0}};
        local = [=](Vec3 p) { return ring(p.x, p.y, p.z, major, minor); };
        along([=](double t) { return circle(2 * pi * t) * major; });
        break;
    }
    case 1: {
        const double turns = 3 + 2 * a, radius = .35 + .15 * b, r = .025 + .02 * c;
        const auto path = [=](double t) {
            return circle(2 * pi * turns * t) * radius + Vec3{0, 0, t - .5};
        };
        s = {"coil", {}, {}, {1, 2}};
        local = Tube(path, 512, r);
        along(path);
        break;
    }
    case 2: {
        const double side = .50 + .08 * a, height = .018 + .010 * b;
        s = {"sheet", {}, {}, {1, 2}};
        local = [=](Vec3 p) {
            return product(product(std::abs(p.x) - side, std::abs(p.y) - side),
                           std::abs(p.z) - height);
        };
        for (int i = 0; i < 256; ++i) {
            mid.push_back({((i % 16 + .5) / 8 - 1) * side, ((i / 16 + .5) / 8 - 1) * side, 0});
        }
        break;
    }
    case 3: {
        const double radius = .45 + .15 * a, wall = .035 + .02 * b;
        s = {"bubble", {}, {}, {2, 4}};
        local = [=](Vec3 p) { return std::max(norm(p) - radius, radius - wall - norm(p)); };
        along([=](double t) {
            const double z = 2 * t - 1;
            auto p = circle(256 * t * pi * (3 - std::sqrt(5.))) * std::sqrt(1 - z * z);
            p.z = z;
            return p * (radius - wall / 2);
        });
        break;
    }
    case 4: {
        const double side = .42 + .06 * a, r = .020 + .012 * b;
        s = {"frame", {}, {}, {1, -8}};
        local = [=](Vec3 p) {
            double best = 9;
            for (int k = 0; k < 3; ++k) {
                const double u = std::abs(p[(k + 1) % 3]) - side;
                const double v = std::abs(p[(k + 2) % 3]) - side;
                best = std::min(best, norm({u, v, std::max(0., std::abs(p[k]) - side)}));
            }
            return best - r;
        };
        for (int i = 0; i < 264; ++i) {
            const int k = i % 3;
            Vec3 p;
            p[k] = ((i / 12 + .5) / 11 - 1) * side;
            p[(k + 1) % 3] = i / 3 & 1 ? side : -side;
            p[(k + 2) % 3] = i / 6 & 1 ? side : -side;
            mid.push_back(p);
        }
        break;
    }
    case 5: {
        const auto [m, n] =
            std::array<std::pair<int, int>, 3>{{{2, 3}, {2, 5}, {3, 4}}}[int(3 * c)];
        const double r = .025 + .015 * a;
        const auto path = [m = m, n = n](double t) {
            const double w = 2 * pi * t;
            return circle(m * w) * (.48 + .2 * std::cos(n * w)) + Vec3{0, 0, .2 * std::sin(n * w)};
        };
        s = {"thin_knot", {}, {}, {1, 0}};
        local = Tube(path, 512, r);
        along(path);
        break;
    }
    case 6: {
        const double radius = .30 + .10 * a, wall = .035 + .02 * b, height = .45 + .15 * c;
        s = {"pipe", {}, {}, {1, 0}};
        local = [=](Vec3 p) {
            const double r = length(p.x, p.y);
            return product(std::max(r - radius, radius - wall - r), std::abs(p.z) - height);
        };
        for (int i = 0; i < 256; ++i) {
            mid.push_back(circle(2 * pi * (i % 16) / 16) * (radius - wall / 2) +
                          Vec3{0, 0, ((i / 16 + .5) / 8 - 1) * height});
        }
        break;
    }
    case 7: {
        const double major = .24 + .04 * a, minor = .022 + .013 * b, step = 1.3 * major;
        s = {"chain", {}, {}, {3, 0}};
        local = [=](Vec3 p) {
            return std::min({ring(p.x + step, p.y, p.z, major, minor),
                             ring(p.x, p.z, p.y, major, minor),
                             ring(p.x - step, p.y, p.z, major, minor)});
        };
        for (int i = 0; i < 86; ++i) {
            const auto v = circle(2 * pi * i / 86) * major;
            mid.insert(mid.end(), {v - Vec3{step, 0, 0}, {v.x, 0, v.y}, v + Vec3{step, 0, 0}});
        }
        break;
    }
    case 8: {
        const double radius = .45 + .20 * a;
        s = {"ball", {}, {}, {1, 2}};
        local = [=](Vec3 p) { return norm(p) - radius; };
        break;
    }
    case 9: {
        const Vec3 h{.22 + .15 * a, .22 + .15 * b, .17 + .15 * c};
        s = {"block", {}, {}, {1, 2}};
        local = [=](Vec3 p) {
            return product(product(std::abs(p.x) - h.x, std::abs(p.y) - h.y), std::abs(p.z) - h.z) -
                   .08;
        };
        break;
    }
    case 10:
    case 15: {
        std::vector<Vec3> v;
        double height = .20 + .12 * c;
        if (id == 10) {
            const double outer = .55 + .10 * a, inner = outer * (.50 + .10 * b);
            for (int i = 0; i < 10; ++i) {
                v.push_back(circle(pi * i / 5) * (i % 2 ? inner : outer));
            }
        } else {
            const double h = .42 + .10 * a, arm = h * (.75 + .25 * b);
            v = {{-h, -h, 0},           {h, -h, 0},      {h, arm - h, 0},
                 {arm - h, arm - h, 0}, {arm - h, h, 0}, {-h, h, 0}};
        }
        s = {id == 10 ? "star" : "ell", {}, {}, {1, 2}};
        local = [=](Vec3 p) { return product(polygon(v, p.x, p.y), std::abs(p.z) - height); };
        break;
    }
    case 11: {
        const double base = .42 + .12 * a, top = .10 + .10 * b, h = .32 + .10 * c;
        const std::vector<Vec3> v{{-base, -h, 0}, {base, -h, 0}, {top, h, 0}, {-top, h, 0}};
        s = {"cone", {}, {}, {1, 2}};
        local = [=](Vec3 p) { return polygon(v, length(p.x, p.y), p.z); };
        break;
    }
    case 12: {
        const double radius = .22 + .10 * a, half = .25 + .10 * b;
        s = {"capsule", {}, {}, {1, 2}};
        local = [=](Vec3 p) {
            return norm({p.x, p.y, std::max(0., std::abs(p.z) - half)}) - radius;
        };
        break;
    }
    case 13: {
        const double radius = .40 + .12 * a, height = .25 + .12 * b;
        s = {"drum", {}, {}, {1, 2}};
        local = [=](Vec3 p) { return product(length(p.x, p.y) - radius, std::abs(p.z) - height); };
        break;
    }
    case 14: {
        const double major = .48 + .06 * a, minor = .16 + .05 * b;
        s = {"tyre", {}, {}, {1, 0}};
        local = [=](Vec3 p) { return ring(p.x, p.y, p.z, major, minor); };
        break;
    }
    default:
        throw std::invalid_argument("Unknown shape");
    }
    for (auto& p : mid) {
        p = shift + axes[0] * p.x + axes[1] * p.y + axes[2] * p.z;
    }
    s.distance = [=](Vec3 p) {
        p = p - shift;
        return local({dot(axes[0], p), dot(axes[1], p), dot(axes[2], p)});
    };
    return s;
}

// Draws from cells that can hold the wanted points, which gives the same
// distribution as rejection over the whole domain with far fewer calls.
class Sampler final : public Oracle {
    static constexpr int side = 48;
    static constexpr double reach = .02;
    const Solid& solid;
    std::vector<Vec3> cells;

    Vec3 draw(std::mt19937_64& rng) const {
        const auto i = std::min(cells.size() - 1, std::size_t(unit(rng) * double(cells.size())));
        return cells[i] + Vec3{unit(rng), unit(rng), unit(rng)} * (2. / side);
    }

  public:
    explicit Sampler(const Solid& s) : solid(s) {
        // The gear formula is slightly steeper than a distance, hence the slack.
        const double limit = 1.1 * (std::sqrt(3.) / side + reach);
        for (int i = 0; i < side * side * side; ++i) {
            const Vec3 lo{2. * (i % side) / side - 1, 2. * (i / side % side) / side - 1,
                          2. * (i / side / side) / side - 1};
            if (std::abs(s.distance(lo + Vec3{1, 1, 1} * (1. / side))) <= limit) {
                cells.push_back(lo);
            }
        }
    }

    double distance(Vec3 p) const override {
        return solid.distance(p);
    }

    std::string name() const override {
        return solid.name;
    }

    // Crossings of random isotropic segments of length 0.02, refined by bisection.
    Vec3 surface(std::mt19937_64& rng) const override {
        for (;;) {
            const auto centre = draw(rng);
            const double z = 2 * unit(rng) - 1;
            Vec3 offset = circle(2 * pi * unit(rng)) * std::sqrt(1 - z * z);
            offset.z = z;
            Vec3 left = centre - offset * .01, right = centre + offset * .01;
            if (!Box{}.contains(left) || !Box{}.contains(right)) {
                continue;
            }
            const bool negative = solid.distance(left) < 0;
            if ((solid.distance(right) < 0) == negative) {
                continue;
            }
            for (int i = 0; i < 40; ++i) {
                const auto middle = (left + right) * .5;
                ((solid.distance(middle) < 0) == negative ? left : right) = middle;
            }
            return (left + right) * .5;
        }
    }

    // Uniform over the band where the true distance is at most 0.02.
    Samples band(std::size_t count, std::uint64_t seed) const {
        std::mt19937_64 rng(seed);
        Samples result;
        while (result.size() < count) {
            const auto p = draw(rng);
            const double d = solid.distance(p);
            if (std::abs(d) <= reach) {
                result.push_back({p, d});
            }
        }
        return result;
    }
};
} // namespace brick
