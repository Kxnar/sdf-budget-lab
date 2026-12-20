#include "generalization_rays.hpp"
#include "sdf/ray.hpp"
#include <fstream>
#include <limits>
#include <map>
#include <numeric>

namespace sdf::bench {
std::vector<Ray> read_rays(const std::filesystem::path& p) {
    std::ifstream f(p);
    std::vector<Ray> r;
    Ray v;
    while (f >> v.group >> v.o.x >> v.o.y >> v.o.z >> v.d.x >> v.d.y >> v.d.z >> v.low >> v.high) {
        r.push_back(v);
    }
    if (r.empty()) {
        throw std::runtime_error("No rays");
    }
    return r;
}

std::vector<double> sampled_roots(const Distance& q, const Ray& r, bool& continuous) {
    std::vector<double> v;
    const unsigned n = 1024;
    double t = r.low, a = q(r.o + r.d * t);
    continuous = true;
    for (unsigned i = 1; i <= n; ++i) {
        double u = r.low + (r.high - r.low) * i / n, b = q(r.o + r.d * u);
        if ((a < 0) != (b < 0)) {
            double l = t, h = u;
            bool sign = a < 0;
            for (unsigned j = 0; j < 36; ++j) {
                double m = (l + h) * .5;
                if ((q(r.o + r.d * m) < 0) == sign) {
                    l = m;
                } else {
                    h = m;
                }
            }
            double x = (l + h) * .5;
            v.push_back(x);
            continuous &= std::abs(q(r.o + r.d * x)) <= 1e-7;
        }
        t = u;
        a = b;
    }
    return v;
}

namespace {
RayTransitions complete_roots(const PackedField* packed, const UniformGrid* grid, const Ray& r) {
    MeasurementRay ray{r.o, r.d, r.low, r.high};
    std::vector<RaySegment> segments;
    bool tiny = false;
    if (packed) {
        segments = packed_ray_segments(packed->data(), ray);
    } else {
        auto n = grid->resolution();
        auto times = grid_ray_boundaries(ray, n - 1);
        for (std::size_t k = 1; k < times.size(); ++k) {
            auto low = times[k - 1], high = times[k], mid = (low + high) * .5;
            tiny |= mid == low || mid == high;
            auto p = r.o + r.d * mid;
            std::array<std::size_t, 3> index;
            for (unsigned a = 0; a < 3; ++a) {
                index[a] = std::min<std::size_t>(
                    std::size_t(std::max(0., (p[a] + 1) * (n - 1) / 2)), n - 2);
            }
            Box box{Box{}.point({double(index[0]) / (n - 1), double(index[1]) / (n - 1),
                                 double(index[2]) / (n - 1)}),
                    Box{}.point({double(index[0] + 1) / (n - 1), double(index[1] + 1) / (n - 1),
                                 double(index[2] + 1) / (n - 1)})};
            RaySegment segment{low, high, box, {}};
            for (unsigned c = 0; c < 8; ++c) {
                segment.corners[c] =
                    grid->data()[index[0] + bool(c & 1) +
                                 n * (index[1] + bool(c & 2) + n * (index[2] + bool(c & 4)))];
            }
            segments.push_back(segment);
        }
    }
    auto result = segmented_transitions(segments, ray);
    result.ambiguous |= tiny;
    return result;
}

bool ray_signs(const Distance& q, const Ray& r, const std::vector<double>& roots) {
    if (!(q(r.o + r.d * r.low) > 0 && q(r.o + r.d * r.high) > 0)) {
        return false;
    }
    std::vector<double> edges{r.low};
    edges.insert(edges.end(), roots.begin(), roots.end());
    edges.push_back(r.high);
    for (std::size_t j = 1; j < edges.size(); ++j) {
        auto mid = (edges[j - 1] + edges[j]) * .5;
        auto value = q(r.o + r.d * mid);
        if (!std::isfinite(value) || !(value * (j % 2 ? -1. : 1.) < 0)) {
            return false;
        }
    }
    return true;
}

} // namespace

bool evaluate_widths(GeneralizationProtocol protocol, const Distance& q, const PackedField* packed,
                     const UniformGrid* grid, const std::vector<Ray>& rs,
                     const std::vector<std::vector<double>>& rr, std::ostream& widths,
                     std::size_t cap) {
    bool width = true;
    std::map<int, std::vector<double>> group_errors;
    for (std::size_t i = 0; i < rs.size(); ++i) {
        RayTransitions events;
        bool cont = true;
        std::vector<double> v;
        const bool segmented = protocol == GeneralizationProtocol::segmented;
        if (segmented) {
            events = complete_roots(packed, grid, rs[i]);
            v = events.crossings;
            for (auto root : v) {
                cont &= std::abs(q(rs[i].o + rs[i].d * root)) <= 1e-7;
            }
        } else {
            v = sampled_roots(q, rs[i], cont);
        }

        bool ok = v.size() == rr[i].size() && !v.empty() && v.size() % 2 == 0;
        bool signed_ok = !segmented || (ray_signs(q, rs[i], rr[i]) && ray_signs(q, rs[i], v));
        std::vector<double> err;
        if (ok) {
            for (std::size_t j = 0; j + 1 < v.size(); ++j) {
                double w = rr[i][j + 1] - rr[i][j];
                if (w <= 0) {
                    ok = false;
                } else {
                    err.push_back(std::abs((v[j + 1] - v[j]) / w - 1));
                }
            }
        }
        double mean = std::numeric_limits<double>::infinity(), p95 = mean;
        if (ok) {
            std::sort(err.begin(), err.end());
            mean = std::accumulate(err.begin(), err.end(), 0.) / err.size();
            p95 = err[std::size_t(std::ceil(.95 * err.size())) - 1];
            auto& errors = group_errors[rs[i].group];
            errors.insert(errors.end(), err.begin(), err.end());
        }
        bool pass = ok && signed_ok && !events.ambiguous;
        width &= pass;
        widths << cap << ',' << i << ',' << rs[i].group << ',' << cont << ',' << ok << ',';
        for (std::size_t j = 0; j < rr[i].size(); ++j) {
            widths << (j ? ";" : "") << rr[i][j];
        }
        widths << ',';
        for (std::size_t j = 0; j < v.size(); ++j) {
            widths << (j ? ";" : "") << v[j];
        }
        widths << ',' << mean << ',' << p95 << ',' << pass;
        if (segmented) {
            widths << ',' << events.ambiguous << ',' << signed_ok << ',' << events.tangencies.size()
                   << ',' << events.jumps.size() << ',' << events.zero_segments;
        }
        widths << '\n';
    }
    for (const auto& r : rs) {
        if (group_errors[r.group].empty()) {
            width = false;
        }
    }
    for (auto& entry : group_errors) {
        auto& errors = entry.second;
        if (errors.empty()) {
            width = false;
            continue;
        }
        std::sort(errors.begin(), errors.end());
        width &= std::accumulate(errors.begin(), errors.end(), 0.) / errors.size() <= .10 &&
                 errors[std::size_t(std::ceil(.95 * errors.size())) - 1] <= .15;
    }
    return width;
}

} // namespace sdf::bench
