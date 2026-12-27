#pragma once
#include "fair_shapes.hpp"

namespace fair {
constexpr std::array panel{"triangle", "square_plate", "pentagon", "octagon_plate",
                           "taper",    "washer",       "sleeve",   "drum",
                           "ring",     "pill",         "skin",     "soft_drum"};

class Draw final : public Oracle {
    int id;
    double radius{}, height{}, detail{};
    Vec3 shift;
    std::array<Vec3, 3> axes{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    std::vector<Vec3> normals;
    double apothem{}, half_side{};

    Vec3 world(Vec3 p) const {
        return shift + axes[0] * p.x + axes[1] * p.y + axes[2] * p.z;
    }

    double local(Vec3 p) const {
        const auto [x, y, z] = p;
        const double a = std::abs(z);
        if (id < 4) {
            // The maximally violated supporting plane belongs to the closest
            // edge. Clamp its tangential coordinate at the two endpoints.
            double d = -10, along = 0;
            for (auto n : normals) {
                const double v = dot(p, n) - apothem;
                if (v > d) {
                    d = v;
                    along = y * n.x - x * n.y;
                }
            }
            return product(std::copysign(length(d, std::max(std::abs(along) - half_side, 0.)), d),
                           a - height);
        }
        const double r = length(x, y);
        switch (id) {
        case 4: {
            const double side = segment(r - radius, z + height, detail - radius, 2 * height);
            const double top = length(std::max(0., r - detail), z - height);
            const double base = length(std::max(0., r - radius), z + height);
            const double d = std::min({side, top, base});
            return a <= height && (r - radius) * 2 * height <= (z + height) * (detail - radius) ? -d
                                                                                                : d;
        }
        case 5:
        case 6:
            return product(std::max(r - radius, detail - r), a - height);
        case 7: {
            const double side = length(r - radius, std::max(0., a - height + detail));
            const double cap = length(std::max(0., r - radius + detail), a - height);
            const double bevel = segment(r - radius, a - height + detail, -detail, detail);
            const double d = std::min({side, cap, bevel});
            return r <= radius && a <= height && r + a <= radius + height - detail ? -d : d;
        }
        case 8:
            return length(r - radius, z) - detail;
        case 9:
            return length(r, std::max(0., a - height)) - radius;
        case 10:
            return std::max(norm(p) - radius, radius - detail - norm(p));
        default:
            return product(r - radius, a - height) - detail;
        }
    }

    Vec3 local_surface(std::mt19937_64& rng) const {
        auto u = [&] { return unit(rng); };
        auto sign = [&] { return u() < .5 ? -1. : 1.; };
        auto pick = [&](int n) { return int(n * u()); };
        const Vec3 v = circle(2 * pi * u());
        const double t = u(), s = sign();
        if (id < 4) {
            const int i = pick(int(normals.size()));
            const double beta = 2 * pi / normals.size();
            auto p = (circle(beta * i) * (1 - t) + circle(beta * (i + 1)) * t) * radius;
            if (pick(2)) {
                return p + Vec3{0, 0, (2 * u() - 1) * height};
            }
            return p * std::sqrt(u()) + Vec3{0, 0, s * height};
        }
        double r = radius, z = height * s;
        if (id == 4) {
            if (pick(2)) {
                r = radius + (detail - radius) * t;
                z = (2 * t - 1) * height;
            } else {
                r = (s > 0 ? detail : radius) * std::sqrt(t);
            }
        } else if (id == 5 || id == 6) {
            if (pick(2)) {
                r = s > 0 ? radius : detail;
                z = (2 * t - 1) * height;
            } else {
                r = std::sqrt(detail * detail + t * (radius * radius - detail * detail));
            }
        } else if (id == 7 || id == 11) {
            const bool soft = id == 11;
            switch (pick(3)) {
            case 0:
                r = (soft ? radius : radius - detail) * std::sqrt(t);
                z = s * (soft ? height + detail : height);
                break;
            case 1:
                r = soft ? radius + detail : radius;
                z = (2 * t - 1) * (soft ? height : height - detail);
                break;
            default:
                r = soft ? radius + detail * std::cos(t * pi / 2) : radius - t * detail;
                z = s * (soft ? height + detail * std::sin(t * pi / 2) : height - (1 - t) * detail);
            }
        } else if (id == 8) {
            r = radius + detail * std::cos(2 * pi * t);
            z = detail * std::sin(2 * pi * t);
        } else if (id == 9 && pick(2)) {
            z = (2 * t - 1) * height;
        } else {
            const double b = id == 10 && pick(2) ? radius - detail : radius;
            r = b * std::sqrt(1 - t * t);
            z = s * (height + t * b);
        }
        return v * r + Vec3{0, 0, z};
    }

  public:
    Draw(int index, bool dev) : id(index) {
        std::mt19937_64 rng((dev ? 381741 : 853127) + id);
        const double a = unit(rng), b = unit(rng), c = unit(rng);
        transform(rng, axes, shift);
        auto set = [&](double r, double h, double d = 0) {
            radius = r;
            height = h;
            detail = d;
        };
        switch (id) {
        case 0:
            set(.48 + .10 * a, .19 + .13 * b);
            break;
        case 1:
            set(.61 + .09 * a, .035 + .018 * b);
            break;
        case 2:
            set(.32 + .11 * a, .34 + .11 * b);
            break;
        case 3:
            set(.45 + .10 * a, .05 + .025 * b);
            break;
        case 4:
            set(.39 + .09 * a, .30 + .09 * b, .13 + .09 * c);
            break;
        case 5:
            set(.44 + .09 * a, .044 + .022 * b, .19 + .07 * c);
            break;
        case 6:
            set(.33 + .09 * a, .32 + .10 * b);
            detail = radius - .065 - .025 * c;
            break;
        case 7:
            set(.38 + .10 * a, .24 + .09 * b, .07 + .06 * c);
            break;
        case 8:
            set(.42 + .12 * a, 0, .052 + .036 * b);
            break;
        case 9:
            set(.115 + .07 * b, .32 + .13 * a);
            break;
        case 10:
            set(.46 + .12 * a, 0, .06 + .025 * b);
            break;
        case 11:
            set(.24 + .09 * a, .27 + .11 * b, .065 + .055 * c);
            break;
        default:
            throw std::invalid_argument("Unknown shape");
        }
        if (id < 4) {
            const int sides = std::array{3, 4, 5, 8}[id];
            apothem = radius * std::cos(pi / sides);
            half_side = radius * std::sin(pi / sides);
            for (int i = 0; i < sides; ++i) {
                normals.push_back(circle(pi * (2 * i + 1) / sides));
            }
        }
    }

    double distance(Vec3 p) const override {
        p = p - shift;
        return local({dot(axes[0], p), dot(axes[1], p), dot(axes[2], p)});
    }

    Vec3 surface(std::mt19937_64& rng) const override {
        return world(local_surface(rng));
    }

    std::string name() const override {
        return panel.at(id);
    }

    void validate(std::ostream& out) const {
        const double x = (id == 5 || id == 6) ? (radius + detail) / 2
                         : id == 8            ? radius
                         : id == 10           ? radius - detail / 2
                                              : 0;
        validate_distance(*this, 641921 + id, world({x, 0, 0}), out);
    }
};
} // namespace fair
