#pragma once
#include "sdf/field.hpp"
#include <chrono>

namespace sdf {
struct Metrics {
    std::size_t count{}, sign_count{}, inside_count{}, outside_count{};
    double rmse{}, mae{}, p99{}, cvar99{}, max_error{}, sign_error{}, inside_recall{},
        outside_recall{};
};

Metrics evaluate(const Distance& f, const Samples& samples, double boundary_epsilon = 2e-9);

struct QueryBatch {
    double ns_per_query;
    double checksum;
};

// Keep the callable concrete for direct field benchmarks. The caller controls
// sample counts, warmup, repetition order and how batch timings are aggregated.
template <class Query> QueryBatch measure_query_batch(const Query& query, const Samples& samples) {
    if (samples.empty()) {
        throw std::invalid_argument("Empty query batch");
    }
    double sum = 0;
    const auto start = std::chrono::steady_clock::now();
    for (const auto& sample : samples) {
        sum += query(sample.point);
    }
    const auto elapsed = std::chrono::steady_clock::now() - start;
    return {std::chrono::duration<double, std::nano>(elapsed).count() / samples.size(), sum};
}

template <class Query> double warm_queries(const Query& query, const Samples& samples) {
    volatile double checksum = measure_query_batch(query, samples).checksum;
    return checksum;
}

struct Timing {
    double median_ns{}, p95_batch_ns{}, checksum{};
};

Timing time_queries(const Distance& f, const Samples& samples, unsigned repeats = 9);
} // namespace sdf
