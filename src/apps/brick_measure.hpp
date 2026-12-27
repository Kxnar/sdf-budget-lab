#pragma once
#include "brick_shapes.hpp"
#include "fair_probes.hpp"
#include "sdf/metrics.hpp"
#include <atomic>
#include <thread>

namespace brick {
constexpr const char* measure_header =
    ",volume_count,volume_mean,volume_p99,volume_max,near_count,near_mean,near_p99,near_max,"
    "kept,centres,exhausted,missed,false,depth_count,depth_mean,depth_p99,depth_max,components,"
    "chi,boundary,nonmanifold,mesh_failed";

// The points, rays and reference mesh that every field of one shape is held to.
struct Reference {
    const Solid& solid;
    Samples volume, near;
    fair::Mesh mesh;
    fair::Rays rays;

    Reference(const Solid& s, const Sampler& sampler, std::size_t probes, std::uint64_t volume_seed,
              std::uint64_t near_seed)
        : solid(s), volume(sample_queries(sampler, probes, volume_seed, 0, .02)),
          near(sampler.band(probes, near_seed)), mesh(fair::extract(s.distance)),
          rays(fair::trace(s.distance, true)) {}

    // Writes the columns of measure_header, each after a comma, and returns the field's own mesh.
    fair::Mesh measure(std::ostream& out, const Distance& f) const {
        for (const Samples* samples : {&volume, &near}) {
            fair::Summary errors;
            for (const auto& s : *samples) {
                errors.add(f(s.point) - s.distance);
            }
            errors.write(out);
        }
        const auto kept = std::count_if(solid.centres.begin(), solid.centres.end(),
                                        [&](Vec3 p) { return f(p) < 0; });
        out << ',' << kept << ',' << solid.centres.size();
        fair::compare(out, rays, fair::trace(f, false));
        const auto found = fair::extract(f);
        found.write(out);
        out << ','
            << (found.components != mesh.components || found.chi != mesh.chi ||
                found.boundary != mesh.boundary || found.nonmanifold != mesh.nonmanifold);
        return found;
    }
};

// Each round runs both back to back and swaps their order. Each returns its ns per
// query. Writes the two medians, then the median, 10th and 90th percentile ratio.
template <class Ours, class Theirs>
void time_rounds(std::ostream& out, const Ours& ours, const Theirs& theirs) {
    constexpr int rounds = 30;
    std::vector<double> a, b, ratio;
    ours();
    theirs();
    for (int k = 0; k < rounds; ++k) {
        double first = 0, second = 0;
        for (int half : {k % 2, 1 - k % 2}) {
            (half ? second : first) = half ? theirs() : ours();
        }
        a.push_back(first);
        b.push_back(second);
        ratio.push_back(first / second);
    }
    const auto at = [](std::vector<double>& v, double q) {
        std::sort(v.begin(), v.end());
        return v[std::size_t(q * double(v.size() - 1))];
    };
    out << at(a, .5) << ',' << at(b, .5) << ',' << at(ratio, .5) << ',' << at(ratio, .1) << ','
        << at(ratio, .9) << '\n';
}

// Times one query at a time.
template <class Query> auto single(const Query& query, const Samples& points) {
    return [&query, &points] {
        const auto batch = measure_query_batch(query, points);
        volatile double sink = batch.checksum;
        (void)sink;
        return batch.ns_per_query;
    };
}

template <class Ours, class Theirs>
void time_pair(std::ostream& out, const Ours& ours, const Theirs& theirs, const Samples& points) {
    time_rounds(out, single(ours, points), single(theirs, points));
}

// Runs work(i) for i below count on worker threads, then rethrows any failure.
template <class Work> void share(std::size_t count, unsigned workers, const Work& work) {
    std::vector<std::exception_ptr> failures(count);
    std::atomic<std::size_t> next{0};
    std::vector<std::thread> pool;
    for (unsigned w = 0; w < workers; ++w) {
        pool.emplace_back([&] {
            for (std::size_t i; (i = next++) < count;) {
                try {
                    work(i);
                } catch (...) {
                    failures[i] = std::current_exception();
                }
            }
        });
    }
    for (auto& t : pool) {
        t.join();
    }
    for (const auto& failure : failures) {
        if (failure) {
            std::rethrow_exception(failure);
        }
    }
}

// Least distance to the surface over the faces of the domain.
inline double boundary_clearance(const Distance& f) {
    double edge = 9;
    for (int k = 0; k < 6 * 64 * 64; ++k) {
        Vec3 p{(k % 64) / 31.5 - 1, (k / 64 % 64) / 31.5 - 1, k / 4096 % 2 ? 1. : -1.};
        if (k / 8192 == 1) {
            std::swap(p.x, p.z);
        } else if (k / 8192 == 2) {
            std::swap(p.y, p.z);
        }
        edge = std::min(edge, f(p));
    }
    return edge;
}
} // namespace brick
