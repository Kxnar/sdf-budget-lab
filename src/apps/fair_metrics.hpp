#pragma once
#include "fair_fit.hpp"
#include "fair_probes.hpp"

namespace fair {
struct Record {
    Method queries;
    Distance sample;
    std::function<bool(Vec3)> supported;
    std::function<std::vector<Face>()> faces;
    int n;
    Fit fit;
};

inline void write_metrics(std::ostream& rows, const std::vector<Record>& records,
                          const Samples& near, const Samples& band, const Rays& reference,
                          const Samples* common = nullptr) {
    rows << "method,bytes,n,active,isolated,cubes,iterations,sse_before,sse_after,residual,"
            "unsupported,near_count,near_mean,near_p99,near_max,band_count,band_mean,band_p99,band_"
            "max,jump_count,jump_mean,jump_p99,jump_max,opposite,components,chi,boundary,"
            "nonmanifold,exhausted,missed,false,depth_count,depth_mean,depth_p99,depth_max";

    if (common) {
        rows << ",common_count,common_mean,common_p99,common_max";
    }
    rows << '\n';
    for (const auto& r : records) {
        rows << r.queries.name << ',' << r.queries.bytes << ',' << r.n;
        const auto& f = r.fit;
        if (f.cubes) {
            rows << ',' << f.active << ',' << f.isolated << ',' << f.cubes << ',' << f.iterations
                 << ',' << f.before << ',' << f.after << ',' << f.relative;
        } else {
            rows << ",,,,,,,";
        }
        rows << ',';
        if (r.n) {
            rows << std::count_if(near.begin(), near.end(),
                                  [&](Sample s) { return !r.supported(s.point); });
        }
        for (const Samples* samples : {&near, static_cast<const Samples*>(&band)}) {
            Summary errors;
            for (auto s : *samples) {
                errors.add(r.sample(s.point) - s.distance);
            }
            errors.write(rows);
        }
        auto jump = jumps(r.sample, r.faces());
        jump.magnitude.write(rows);
        rows << ',' << jump.opposite;
        extract(r.sample).write(rows);
        compare(rows, reference, trace(r.sample, false));
        if (common) {
            Summary errors;
            for (auto s : *common) {
                errors.add(r.sample(s.point) - s.distance);
            }
            errors.write(rows);
        }
        rows << '\n';
    }
}
} // namespace fair
