#pragma once
#include "sdf/oracle.hpp"
#include <array>
#include <ostream>

namespace fair {
using namespace sdf;
constexpr double pi = 3.14159265358979323846;
constexpr std::array names{"sphere",  "torus",       "thin_box", "double_sphere",
                           "capsule", "rounded_box", "cylinder", "hex_prism",
                           "link",    "frustum",     "shell",    "rounded_cylinder"};

inline double length(double x, double y) {
    return std::sqrt(x * x + y * y);
}

// Signed distance to a Cartesian product given the two factor distances.
inline double product(double a, double b) {
    return length(std::max(a, 0.), std::max(b, 0.)) + std::min(std::max(a, b), 0.);
}

inline Vec3 circle(double a) {
    return {std::cos(a), std::sin(a), 0};
}

inline double segment(double x, double y, double dx, double dy) {
    double t = std::clamp((x * dx + y * dy) / (dx * dx + dy * dy), 0., 1.);
    return length(x - t * dx, y - t * dy);
}

inline void transform(std::mt19937_64& rng, std::array<Vec3, 3>& axes, Vec3& shift) {
    for (int i = 0; i < 3; ++i) {
        double angle = 2 * pi * unit(rng);
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        for (auto& axis : axes) {
            const double j0 = axis[j], k0 = axis[k];
            axis[j] = j0 * std::cos(angle) - k0 * std::sin(angle);
            axis[k] = j0 * std::sin(angle) + k0 * std::cos(angle);
        }
    }
    for (int i = 0; i < 3; ++i) {
        shift[i] = .16 * unit(rng) - .08;
    }
}

inline void validate_distance(const Oracle& shape, unsigned seed, Vec3 inside, std::ostream& out) {
    std::mt19937_64 rng(seed);
    auto point = [&] { return Box{}.point({unit(rng), unit(rng), unit(rng)}); };
    std::vector<Vec3> cloud(131072);
    double zero = 0, gap = 0;
    for (auto& p : cloud) {
        p = shape.surface(rng);
        zero = std::max(zero, std::abs(shape.distance(p)));
    }
    for (int i = 0; i < 128; ++i) {
        const auto p = point();
        double best = 10;
        for (auto q : cloud) {
            best = std::min(best, dot(p - q, p - q));
        }
        gap = std::max(gap, std::abs(std::sqrt(best) - std::abs(shape.distance(p))));
    }
    int good = 0;
    for (int i = 0; i < 4096; ++i) {
        auto p = point();
        Vec3 gradient;
        for (int k = 0; k < 3; ++k) {
            Vec3 delta{};
            delta[k] = 1e-6;
            gradient[k] = (shape.distance(p + delta) - shape.distance(p - delta)) / 2e-6;
        }
        good += std::abs(norm(gradient) - 1) < 1e-4;
    }
    const bool signs = shape.distance(inside) < 0 && shape.distance({1, 1, 1}) > 0;
    out << zero << ',' << gap << ',' << good << ',' << signs;
}

class Shape final : public Oracle {
    int id;
    std::unique_ptr<Oracle> old;
    Vec3 shift;
    std::array<Vec3, 3> axes{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};

    double local_distance(Vec3 p) const {
        if (old) {
            return old->distance(p);
        }
        const auto [x, y, z] = p;
        const double r = length(x, y), a = std::abs(z);
        switch (id) {
        case 4:
            return length(r, std::max(a - .4, 0.)) - .16;
        case 5:
            return product(product(std::abs(x) - .42, std::abs(y) - .28), a - .15) - .08;
        case 6:
            return product(r - .32, a - .44);
        case 7: {
            // Reflect into the sector of the nearest edge, then project onto it.
            double u = std::abs(x), v = std::abs(y);
            constexpr double c = .86602540378443865;
            if (v > std::sqrt(3.) * u) {
                const double t = .5 * u + c * v;
                v = .5 * v - c * u;
                u = t;
            }
            const double normal = c * u + .5 * v - .46 * c;
            const double tangent = std::max(std::abs(.5 * u - c * v) - .23, 0.);
            return product(std::copysign(length(normal, tangent), normal), a - .29);
        }
        case 8:
            return length(length(x, std::max(std::abs(y) - .25, 0.)) - .28, z) - .085;
        case 9: {
            const double side = segment(r - .43, z + .38, -.31, .76);
            const double bottom = length(std::max(r - .43, 0.), z + .38);
            const double top = length(std::max(r - .12, 0.), z - .38);
            const double d = std::min({side, bottom, top});
            return a <= .38 && (r - .43) * .76 <= -.31 * (z + .38) ? -d : d;
        }
        case 10:
            return std::abs(norm(p) - .455) - .035;
        default:
            return product(r - .27, a - .35) - .095;
        }
    }

    Vec3 local_surface(std::mt19937_64& rng) const {
        if (old) {
            return old->surface(rng);
        }
        auto u = [&] { return unit(rng); };
        auto sym = [&] { return 2 * u() - 1; };
        auto sign = [&] { return u() < .5 ? -1. : 1.; };
        auto pick = [&](int n) { return int(n * u()); };
        auto sphere = [&] {
            const double z = sym();
            Vec3 v = circle(2 * pi * u()) * std::sqrt(1 - z * z);
            v.z = z;
            return v;
        };
        if (id == 10) {
            const double radius = u() < .5 ? .42 : .49;
            return sphere() * radius;
        }
        if (id == 5) {
            const Vec3 h{.42, .28, .15};
            const int type = pick(3), i = pick(3), j = (i + 1) % 3, k = (i + 2) % 3;
            Vec3 p{sym() * h.x, sym() * h.y, sym() * h.z};
            if (type == 0) {
                p[i] = sign() * (h[i] + .08);
            }
            if (type == 1) {
                double angle = pi * .5 * u();
                p[i] = sign() * (h[i] + .08 * std::cos(angle));
                p[j] = sign() * (h[j] + .08 * std::sin(angle));
            }
            if (type == 2) {
                p = sphere() * .08;
                for (int axis : {i, j, k}) {
                    p[axis] += std::copysign(h[axis], p[axis]);
                }
            }
            return p;
        }
        if (id == 7) {
            const int i = pick(6);
            double t = u();
            auto p = (circle(i * pi / 3) * (1 - t) + circle((i + 1) * pi / 3) * t) * .46;
            if (pick(2)) {
                p.z = .29 * sym();
            } else {
                p = p * std::sqrt(u());
                p.z = .29 * sign();
            }
            return p;
        }
        if (id == 8) {
            const double angle = 2 * pi * u(), radius = .28 + .085 * std::cos(angle);
            Vec3 p;
            if (pick(2)) {
                p = {sign() * radius, .25 * sym(), 0};
            } else {
                p = circle(pi * u()) * radius;
                p.y = sign() * (p.y + .25);
            }
            p.z = .085 * std::sin(angle);
            return p;
        }
        const Vec3 radial = circle(2 * pi * u());
        if (id == 4) {
            if (pick(2)) {
                return radial * .16 + Vec3{0, 0, .4 * sym()};
            }
            auto p = sphere() * .16;
            p.z += std::copysign(.4, p.z);
            return p;
        }
        const int patch = pick(id == 11 ? 3 : 2);
        double radius = 0, z = 0;
        if (patch == 2) {
            const double angle = .5 * pi * u();
            radius = .27 + .095 * std::cos(angle);
            z = sign() * (.35 + .095 * std::sin(angle));
        } else if (id == 9) {
            double t = patch ? u() : pick(2);
            radius = (.43 - .31 * t) * (patch ? 1 : std::sqrt(u()));
            z = .76 * t - .38;
        } else if (patch) {
            radius = id == 6 ? .32 : .365;
            z = sym() * (id == 6 ? .44 : .35);
        } else {
            radius = std::sqrt(u()) * (id == 6 ? .32 : .27);
            z = sign() * (id == 6 ? .44 : .445);
        }
        return radial * radius + Vec3{0, 0, z};
    }

  public:
    explicit Shape(int index, bool development = false) : id(index) {
        if (id < 4) {
            old = analytic_oracle(names.at(id), .04);
        }
        if (development) {
            if (!old) {
                throw std::invalid_argument("Development shapes only");
            }
            return;
        }
        std::mt19937_64 rng(691731 + id);
        transform(rng, axes, shift);
    }

    Vec3 world(Vec3 p) const {
        return shift + axes[0] * p.x + axes[1] * p.y + axes[2] * p.z;
    }

    double distance(Vec3 p) const override {
        p = p - shift;
        return local_distance({dot(axes[0], p), dot(axes[1], p), dot(axes[2], p)});
    }

    Vec3 surface(std::mt19937_64& rng) const override {
        return world(local_surface(rng));
    }

    std::string name() const override {
        return names.at(id);
    }

    void validate(std::ostream& out) const {
        const double inside = id == 1 ? .55 : id == 3 ? .32 : id == 8 ? .28 : id == 10 ? .455 : 0.;
        validate_distance(*this, 93241 + id, world({inside, 0, 0}), out);
    }
};
} // namespace fair
