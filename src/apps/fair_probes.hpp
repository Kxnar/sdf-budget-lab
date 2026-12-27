#pragma once
#include "sdf/precision.hpp"
#include <numeric>
#include <ostream>
#include <unordered_map>

namespace fair {
using namespace sdf;
constexpr double epsilon = 1e-9;

struct Summary {
    std::vector<double> values;

    void add(double v) {
        if (!std::isfinite(v)) {
            throw std::runtime_error("Non-finite observation");
        }
        values.push_back(std::abs(v));
    }

    void write(std::ostream& out) {
        out << ',' << values.size();
        if (values.empty()) {
            out << ",,,";
            return;
        }
        const double sum = std::accumulate(values.begin(), values.end(), 0.);
        const double high = *std::max_element(values.begin(), values.end());
        auto rank = values.begin() + (99 * values.size() - 1) / 100;
        std::nth_element(values.begin(), rank, values.end());
        out << ',' << sum / values.size() << ',' << *rank << ',' << high;
    }
};

struct Face {
    Vec3 centre;
    int axis;
};

inline std::vector<Face> interfaces(const PrecisionTree& tree,
                                    const PrecisionAllocation& allocation) {
    std::vector<Face> faces;
    auto leaf_width = [&](Vec3 p) {
        Box box;
        size_t v = 0;
        while (allocation.choice[v] == Encoding::branch) {
            v = tree.spatial.nodes[v].field.first_child + box.descend(p);
        }
        return box.scale();
    };
    auto visit = [&](auto& self, size_t v, Box box) -> void {
        if (allocation.choice[v] == Encoding::branch) {
            for (int i = 0; i < 8; ++i) {
                self(self, tree.spatial.nodes[v].field.first_child + i, box.child(i));
            }
            return;
        }
        for (int axis = 0; axis < 3; ++axis) {
            for (int side : {-1, 1}) {
                auto p = (box.lo + box.hi) * .5;
                p[axis] = side == 1 ? box.hi[axis] : box.lo[axis];
                if (std::abs(p[axis]) == 1) {
                    continue;
                }
                auto neighbour = p;
                neighbour[axis] += side * epsilon;
                const double width = leaf_width(neighbour);
                // The finer leaf owns a transition. At equal sizes only the
                // lower leaf emits a face. Octree neighbours are nested.
                if (width > box.scale() || (width == box.scale() && side == 1)) {
                    faces.push_back({p, axis});
                }
            }
        }
    };
    visit(visit, 0, {});
    return faces;
}

template <class Field> std::vector<Face> grid_faces(const Field& field, int n) {
    std::vector<Face> faces;
    const double h = 2. / n;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                Vec3 p{(i + .5) * h - 1, (j + .5) * h - 1, (k + .5) * h - 1};
                if (!field.supported(p)) {
                    continue;
                }
                for (int a = 0; a < 3; ++a) {
                    Vec3 q = p;
                    q[a] += h;
                    if (q[a] < 1 && field.supported(q)) {
                        faces.push_back({(p + q) * .5, a});
                    }
                }
            }
        }
    }
    return faces;
}

struct Jumps {
    Summary magnitude;
    int opposite{};
};

inline Jumps jumps(const Distance& field, const std::vector<Face>& faces) {
    Jumps result;
    for (auto [p, axis] : faces) {
        Vec3 d{};
        d[axis] = epsilon;
        const double a = field(p - d), b = field(p + d);
        result.magnitude.add(a - b);
        result.opposite += (a < 0) != (b < 0);
    }
    return result;
}

struct Mesh {
    int components{}, chi{}, boundary{}, nonmanifold{};

    void write(std::ostream& out) const {
        out << ',' << components << ',' << chi << ',' << boundary << ',' << nonmanifold;
    }
};

// Extract the indexed triangle complex. A vertex is identified by the grid
// segment it crosses. Coordinates along that segment do not affect incidence.
class Triangles {
    std::unordered_map<uint64_t, int> vertices;
    std::vector<int> parent;
    std::vector<uint64_t> edges;

    static uint64_t pair_key(int a, int b) {
        return (uint64_t(std::min(a, b)) << 32) | uint32_t(std::max(a, b));
    }

    int root(int v) {
        while (parent[v] != v) {
            parent[v] = parent[parent[v]];
            v = parent[v];
        }
        return v;
    }

    int vertex(int i, int j) {
        auto [entry, added] = vertices.emplace(pair_key(i, j), int(parent.size()));
        if (added) {
            parent.push_back(entry->second);
        }
        return entry->second;
    }

    void triangle(int a, int b, int c) {
        edges.push_back(pair_key(a, b));
        edges.push_back(pair_key(b, c));
        edges.push_back(pair_key(c, a));
        parent[root(b)] = root(a);
        parent[root(c)] = root(a);
    }

  public:
    void tetra(const std::vector<unsigned char>& inside, std::array<int, 4> corners) {
        int in[4], out[4], n = 0, m = 0;
        for (int v : corners) {
            if (inside[v]) {
                in[n++] = v;
            } else {
                out[m++] = v;
            }
        }
        if (n == 0 || m == 0) {
            return;
        }
        if (n == 2) {
            const int a = vertex(in[0], out[0]), b = vertex(in[0], out[1]);
            const int c = vertex(in[1], out[0]), d = vertex(in[1], out[1]);
            triangle(a, b, c);
            triangle(b, c, d);
        } else {
            const int lone = n == 1 ? in[0] : out[0];
            const int* other = n == 1 ? out : in;
            triangle(vertex(lone, other[0]), vertex(lone, other[1]), vertex(lone, other[2]));
        }
    }

    Mesh finish() {
        Mesh result;
        for (size_t i = 0; i < parent.size(); ++i) {
            result.components += parent[i] == int(i);
        }
        result.chi = int(parent.size() + edges.size() / 3);
        std::sort(edges.begin(), edges.end());
        for (size_t i = 0; i < edges.size();) {
            size_t j = i + 1;
            while (j < edges.size() && edges[j] == edges[i]) {
                ++j;
            }
            result.boundary += j - i == 1;
            result.nonmanifold += j - i > 2;
            --result.chi;
            i = j;
        }
        return result;
    }
};

// On a grid of n cells per axis.
inline Mesh extract(const Distance& field, int n = 128) {
    const int s = n + 1, t = s * s;
    std::vector<unsigned char> signs(s * s * s);
    for (int z = 0; z < s; ++z) {
        for (int y = 0; y < s; ++y) {
            for (int x = 0; x < s; ++x) {
                const double d = field({2. * x / n - 1, 2. * y / n - 1, 2. * z / n - 1});
                if (!std::isfinite(d)) {
                    throw std::runtime_error("Non-finite grid");
                }
                signs[z * t + y * s + x] = d < 0;
            }
        }
    }
    Triangles triangles;
    for (int z = 0; z < n; ++z) {
        for (int y = 0; y < n; ++y) {
            for (int x = 0; x < n; ++x) {
                const int i = z * t + y * s + x;
                const int total = signs[i] + signs[i + 1] + signs[i + s] + signs[i + s + 1] +
                                  signs[i + t] + signs[i + t + 1] + signs[i + t + s] +
                                  signs[i + t + s + 1];
                if (total == 0 || total == 8) {
                    continue;
                }
                for (int a : {1, s, t}) {
                    for (int b : {1, s, t}) {
                        if (a != b) {
                            triangles.tetra(signs, {i, i + a, i + a + b, i + 1 + s + t});
                        }
                    }
                }
            }
        }
    }
    return triangles.finish();
}

struct Rays {
    std::vector<double> depths;
    int exhausted{};
};

inline Rays trace(const Distance& field, bool reference) {
    Rays result;
    constexpr int pixels = 24;
    const int steps = reference ? 32768 : 2048;
    for (int axis = 0; axis < 3; ++axis) {
        for (int side : {-1, 1}) {
            for (int i = 0; i < pixels; ++i) {
                for (int j = 0; j < pixels; ++j) {
                    Vec3 p{};
                    p[(axis + 1) % 3] = (2. * i + 1) / pixels - 1;
                    p[(axis + 2) % 3] = (2. * j + 1) / pixels - 1;
                    double t = 0, hit = -1;
                    int step = 0;
                    for (; step < steps && t <= 2; ++step) {
                        p[axis] = side * (1 - t);
                        const double d = field(p);
                        if (!std::isfinite(d)) {
                            throw std::runtime_error("Non-finite trace");
                        }
                        if (d <= (reference ? 1e-10 : 1e-5)) {
                            hit = t;
                            break;
                        }
                        t += .8 * d;
                    }
                    result.exhausted += step == steps && t <= 2;
                    result.depths.push_back(hit);
                }
            }
        }
    }
    return result;
}

inline void compare(std::ostream& out, const Rays& truth, const Rays& rays) {
    Summary error;
    int missed = 0, extra = 0;
    for (size_t i = 0; i < truth.depths.size(); ++i) {
        double a = truth.depths[i], b = rays.depths.at(i);
        if (a >= 0 && b >= 0) {
            error.add(a - b);
        }
        missed += a >= 0 && b < 0;
        extra += a < 0 && b >= 0;
    }
    out << ',' << rays.exhausted << ',' << missed << ',' << extra;
    error.write(out);
}
} // namespace fair
