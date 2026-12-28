#pragma once
#include "brick_shapes.hpp"

namespace brick {
// Shapes for the test of continuous bricks. None of these families appears in
// development() or fresh(). The first thirteen have sharp edges, holes or both.
constexpr int panel_count = 20, panel_sharp = 13;

struct PanelShape {
    Solid solid;
    bool sharp{};
};

// A random member of each family, moved by a random rotation and shift. Cut
// shapes use the larger of two distances. That has the right sign and is never
// steeper than a distance, but it can be too small outside sharp cuts.
inline PanelShape panel(int id, std::uint64_t seed) {
    std::mt19937_64 rng(seed + std::uint64_t(id));
    const double a = unit(rng), b = unit(rng), c = unit(rng);
    std::array<Vec3, 3> axes{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    Vec3 shift;
    fair::transform(rng, axes, shift);
    Solid s;
    Distance local;
    const auto box2 = [](double x, double y, double hx, double hy) {
        return product(std::abs(x) - hx, std::abs(y) - hy);
    };
    const auto box3 = [](Vec3 p, Vec3 h) {
        return product(product(std::abs(p.x) - h.x, std::abs(p.y) - h.y), std::abs(p.z) - h.z);
    };
    // Points in the middle of a thin part, skipping those that fall in a hole.
    const auto middle = [&](double half, const std::function<Vec3(double, double)>& at) {
        for (int i = 0; s.centres.size() < 256 && i < 65536; ++i) {
            const Vec3 p = at(std::fmod((i + .5) * .7548776662466927, 1.),
                              std::fmod((i + .5) * .5698402909980532, 1.));
            if (local(p) <= -.8 * half) {
                s.centres.push_back(p);
            }
        }
        if (s.centres.size() != 256) {
            throw std::logic_error("Too few points inside a thin part");
        }
    };
    const auto turn = [](double t, double r, double z) {
        return circle(2 * pi * t) * r + Vec3{0, 0, z};
    };
    // The twelve corners of an icosahedron.
    const auto corners = [] {
        std::vector<Vec3> v;
        const double g = (1 + std::sqrt(5.)) / 2, n = std::sqrt(1 + g * g);
        for (int i = 0; i < 12; ++i) {
            Vec3 p;
            p[i % 3] = (i / 3 & 1 ? 1 : -1) / n;
            p[(i + 1) % 3] = (i / 6 ? g : -g) / n;
            v.push_back(p);
        }
        return v;
    };
    switch (id) {
    case 0: {
        const int n = a < .5 ? 3 : 4;
        const double side = .50 + .06 * b, half = .025 + .02 * c, pitch = 2 * side / n;
        const double radius = pitch * .30;
        s = {"plate", {}, {}, {1, 2 - 2 * n * n}};
        local = [=](Vec3 p) {
            const auto fold = [=](double v) {
                const double i = std::clamp(std::floor((v + side) / pitch), 0., n - 1.);
                return v + side - (i + .5) * pitch;
            };
            return std::max(box3(p, {side, side, half}), radius - length(fold(p.x), fold(p.y)));
        };
        middle(half,
               [=](double u, double v) { return Vec3{(2 * u - 1) * side, (2 * v - 1) * side, 0}; });
        break;
    }
    case 1: {
        const double radius = .52 + .10 * a, wall = .06 + .02 * b, hole = .09 + .04 * c;
        s = {"colander", {}, {}, {1, -20}};
        local = [=, d = corners()](Vec3 p) {
            double axis = 9;
            for (auto v : d) {
                axis = std::min(axis, norm(p - v * std::max(0., dot(p, v))));
            }
            return std::max({norm(p) - radius, radius - wall - norm(p), hole - axis});
        };
        middle(wall / 2, [=](double u, double v) {
            const double z = 2 * v - 1;
            auto p = circle(2 * pi * u) * std::sqrt(1 - z * z);
            p.z = z;
            return p * (radius - wall / 2);
        });
        break;
    }
    case 2: {
        const int teeth = 9 + int(6 * a);
        const double outer = .60 + .08 * b, root = outer * .80, half = .10 + .08 * c;
        const double bore = .16 + .08 * c;
        std::vector<Vec3> v;
        for (int i = 0; i < teeth; ++i) {
            for (const auto& [t, r] :
                 {std::pair{-.30, root}, {-.17, outer}, {.17, outer}, {.30, root}}) {
                v.push_back(circle(2 * pi * (i + t) / teeth) * r);
            }
        }
        s = {"spur", {}, {}, {1, 0}};
        local = [=](Vec3 p) {
            return product(std::max(polygon(v, p.x, p.y), bore - length(p.x, p.y)),
                           std::abs(p.z) - half);
        };
        break;
    }
    case 3: {
        const double h = .42 + .08 * a, wall = .10 + .05 * b, half = .22 + .10 * c;
        const double hole = .10 + .04 * b, at = wall / 2;
        const std::vector<Vec3> v{{-h, -h, 0},      {h, -h, 0},
                                  {h, wall - h, 0}, {wall - h, wall - h, 0},
                                  {wall - h, h, 0}, {-h, h, 0}};
        s = {"bracket", {}, {}, {1, -2}};
        local = [=](Vec3 p) {
            const double bores = std::min(length(p.x - at, p.z), length(p.y - at, p.z));
            return std::max(product(polygon(v, p.x, p.y), std::abs(p.z) - half), hole - bores);
        };
        break;
    }
    case 4: {
        const int bars = 4 + int(3 * a);
        const double side = .54, rim = .06 + .02 * b, half = .035 + .02 * c;
        const double open = 2 * (side - rim), pitch = open / (bars + 1), bar = .022 + .008 * b;
        s = {"grille", {}, {}, {1, 2 - 2 * (bars + 1)}};
        local = [=](Vec3 p) {
            const double i = std::clamp(std::floor((p.x + side - rim) / pitch), 0., double(bars));
            const double x = p.x + side - rim - (i + .5) * pitch;
            const double left = i > 0 ? bar : 0, right = i < bars ? bar : 0;
            // The window around this bar spacing, whose edges stop at the bars.
            const double window = std::max(
                {-pitch / 2 + left - x, x - pitch / 2 + right, std::abs(p.y) - (side - rim)});
            return product(std::max(box2(p.x, p.y, side, side), -window), std::abs(p.z) - half);
        };
        middle(bar, [=](double u, double v) {
            const int i = 1 + int(u * bars);
            return Vec3{rim - side + i * pitch, (2 * v - 1) * (side - rim), 0};
        });
        break;
    }
    case 5: {
        const int steps = 4 + int(3 * a);
        const double w = .48 + .06 * b, h = .36 + .08 * c, half = .25 + .10 * a;
        std::vector<Vec3> v{{-w, -h, 0}, {w, -h, 0}};
        for (int i = 1; i <= steps; ++i) {
            const double y = -h + 2 * h * i / steps;
            v.push_back({w - 2 * w * (i - 1) / steps, y, 0});
            v.push_back({w - 2 * w * i / steps, y, 0});
        }
        s = {"stairs", {}, {}, {1, 2}};
        local = [=](Vec3 p) { return product(polygon(v, p.x, p.y), std::abs(p.z) - half); };
        break;
    }
    case 6: {
        const double radius = .46 + .12 * a, half = .14 + .10 * b, bore = radius * (.45 + .15 * c);
        std::vector<Vec3> v;
        for (int i = 0; i < 6; ++i) {
            v.push_back(circle(pi * i / 3) * radius);
        }
        s = {"nut", {}, {}, {1, 0}};
        local = [=](Vec3 p) {
            return product(std::max(polygon(v, p.x, p.y), bore - length(p.x, p.y)),
                           std::abs(p.z) - half);
        };
        break;
    }
    case 7: {
        const double side = .42 + .04 * a, at = side * .5, bore = side * (.27 + .08 * b);
        s = {"lattice", {}, {}, {1, -54}};
        local = [=](Vec3 p) {
            const double x = std::abs(p.x) - at, y = std::abs(p.y) - at, z = std::abs(p.z) - at;
            return std::max(box3(p, {side, side, side}),
                            bore - std::min({length(x, y), length(y, z), length(z, x)}));
        };
        break;
    }
    case 8: {
        const double arm = .56 + .12 * a, half = .09 + .07 * b;
        s = {"cross", {}, {}, {1, 2}};
        local = [=](Vec3 p) {
            return std::min({box3(p, {arm, half, half}), box3(p, {half, arm, half}),
                             box3(p, {half, half, arm})});
        };
        break;
    }
    case 9: {
        const double side = .44 + .10 * a, rim = .05 + .03 * b, half = .025 + .02 * c;
        s = {"window", {}, {}, {1, 0}};
        local = [=](Vec3 p) {
            return product(
                std::max(box2(p.x, p.y, side, side), -box2(p.x, p.y, side - rim, side - rim)),
                std::abs(p.z) - half);
        };
        middle(std::min(half, rim / 2), [=](double u, double v) {
            const double x = (2 * u - 1) * side, y = side - rim / 2;
            return v < .25   ? Vec3{x, y, 0}
                   : v < .5  ? Vec3{x, -y, 0}
                   : v < .75 ? Vec3{y, x, 0}
                             : Vec3{-y, x, 0};
        });
        break;
    }
    case 10: {
        const double radius = .34 + .10 * a, wall = .035 + .02 * b, h = .38 + .10 * c;
        const double r = radius - wall, z = 1.5 * wall - h;
        const std::vector<Vec3> v{{-radius, -h, 0}, {radius, -h, 0}, {radius, h, 0},
                                  {r, h, 0},        {r, z, 0},       {-r, z, 0},
                                  {-r, h, 0},       {-radius, h, 0}};
        s = {"cup", {}, {}, {1, 2}};
        local = [=](Vec3 p) { return polygon(v, length(p.x, p.y), p.z); };
        middle(wall / 2,
               [=](double u, double t) { return turn(u, radius - wall / 2, z + t * (h - z)); });
        break;
    }
    case 11: {
        const double w = .42 + .08 * a, h = .32 + .10 * b, half = .24 + .14 * c;
        const std::vector<Vec3> v{{-w, -h, 0}, {w, -h, 0}, {w * (2 * c - 1) * .3, h, 0}};
        s = {"wedge", {}, {}, {1, 2}};
        // Edges are blunted enough for the mesh grid to resolve them.
        local = [=](Vec3 p) { return product(polygon(v, p.x, p.y), std::abs(p.z) - half) - .02; };
        break;
    }
    case 12: {
        const double radius = .32 + .06 * a, wall = .045 + .02 * b, h = .50 + .08 * c;
        const double hole = .07 + .03 * b;
        s = {"flute", {}, {}, {1, -24}};
        local = [=](Vec3 p) {
            const double r = length(p.x, p.y);
            double axis = 9;
            for (int i = 0; i < 12; ++i) {
                const auto d = circle(2 * pi * (i % 6 + .5 * (i / 6)) / 6);
                const Vec3 q = p - Vec3{0, 0, (i / 6 ? .45 : -.45) * h};
                axis = std::min(axis, norm(q - d * std::max(0., dot(q, d))));
            }
            return std::max(product(std::max(r - radius, radius - wall - r), std::abs(p.z) - h),
                            hole - axis);
        };
        middle(wall / 2,
               [=](double u, double v) { return turn(u, radius - wall / 2, (2 * v - 1) * h); });
        break;
    }
    case 13: {
        const double turns = 1.5 + a, radius = .34 + .12 * b, r = .024 + .016 * c;
        const auto path = [=](double t) { return turn(turns * t, radius, 1.1 * (t - .5)); };
        const Tube tube(path, 384, r);
        s = {"twin_helix", {}, {}, {2, 4}};
        local = [=](Vec3 p) { return std::min(tube(p), tube({-p.x, -p.y, p.z})); };
        middle(r, [=](double u, double v) {
            const auto p = path(u);
            return v < .5 ? p : Vec3{-p.x, -p.y, p.z};
        });
        break;
    }
    case 14: {
        const double reach = .56 + .10 * a, r = .022 + .014 * b, ball = .06 + .03 * c;
        s = {"burr", {}, {}, {1, 2}};
        local = [=, d = corners()](Vec3 p) {
            double best = norm(p) - .13;
            for (auto v : d) {
                best = std::min({best, norm(p - v * std::clamp(dot(p, v), 0., reach)) - r,
                                 norm(p - v * reach) - ball});
            }
            return best;
        };
        middle(r, [=, d = corners()](double u, double v) {
            return d[std::size_t(12 * u)] * (.13 + v * (reach - .13));
        });
        break;
    }
    case 15: {
        const double major = .34 + .05 * a, minor = .028 + .016 * b, step = major * .5;
        s = {"links", {}, {}, {2, 0}};
        local = [=](Vec3 p) {
            return std::min(ring(p.x - step, p.y, p.z, major, minor),
                            ring(p.x + step, p.z, p.y, major, minor));
        };
        middle(minor, [=](double u, double v) {
            const auto p = circle(2 * pi * u) * major;
            return v < .5 ? p + Vec3{step, 0, 0} : Vec3{p.x - step, 0, p.y};
        });
        break;
    }
    case 16: {
        const double radius = .52 + .12 * a, wall = .035 + .02 * b, cut = .1 + .2 * c;
        s = {"bowl", {}, {}, {1, 2}};
        local = [=](Vec3 p) {
            return std::max({norm(p) - radius, radius - wall - norm(p), p.z - cut * radius});
        };
        middle(wall / 2, [=](double u, double v) {
            const double z = -1 + v * (1 + cut), r = radius - wall / 2;
            return turn(u, r * std::sqrt(std::max(0., 1 - z * z)), r * z);
        });
        break;
    }
    case 17: {
        const double r0 = .28 + .06 * a, r1 = .20 + .06 * b, step = .24 + .04 * c;
        s = {"peanut", {}, {}, {1, 2}};
        local = [=](Vec3 p) {
            const double d0 = norm(p - Vec3{step, 0, 0}) - r0, d1 = norm(p + Vec3{step, 0, 0}) - r1;
            const double h = std::max(.15 - std::abs(d0 - d1), 0.) / .15;
            return std::min(d0, d1) - h * h * .15 / 4;
        };
        break;
    }
    case 18: {
        const double radius = .36 + .08 * a, r = .14 + .05 * b, sweep = .55 + .2 * c;
        s = {"horseshoe", {}, {}, {1, 2}};
        local = Tube([=](double t) { return circle(2 * pi * sweep * (t - .5)) * radius; }, 192, r);
        break;
    }
    case 19: {
        const double side = .30 + .06 * a, dent = .15 + .05 * b, r = .12;
        s = {"die", {}, {}, {1, 2}};
        local = [=](Vec3 p) {
            const Vec3 q{std::abs(p.x), std::abs(p.y), std::abs(p.z)};
            const double body = box3(p, {side, side, side}) - r;
            const double at = side + r + .4 * dent;
            return std::max(body,
                            dent - std::min({norm(q - Vec3{at, 0, 0}), norm(q - Vec3{0, at, 0}),
                                             norm(q - Vec3{0, 0, at})}));
        };
        break;
    }
    default:
        throw std::invalid_argument("Unknown shape");
    }
    const auto world = [=](Vec3 p) {
        return shift + axes[0] * p.x + axes[1] * p.y + axes[2] * p.z;
    };
    for (auto& p : s.centres) {
        p = world(p);
    }
    s.distance = [=](Vec3 p) {
        p = p - shift;
        return local({dot(axes[0], p), dot(axes[1], p), dot(axes[2], p)});
    };
    return {s, id < panel_sharp};
}
} // namespace brick
