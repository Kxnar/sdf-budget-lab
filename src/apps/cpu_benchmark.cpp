#include "benchmark_io.hpp"
#include "sdf/metrics.hpp"
#include "sdf/precision.hpp"
#include <charconv>
#include <iostream>
#include <numeric>
#include <string_view>

namespace {
using namespace sdf;
using namespace sdf::bench;
namespace fs = std::filesystem;

constexpr std::size_t fit_count = 4096, query_count = 32768;
constexpr double default_feature = 0.04;

double parse_feature(std::string_view text) {
    const std::string copy(text);
    std::size_t parsed = 0;
    const double value = std::stod(copy, &parsed);
    if (parsed != copy.size() || !std::isfinite(value) || value < 0.005 || value > 0.25) {
        throw std::invalid_argument("Invalid feature size: " + copy);
    }
    return value;
}

std::size_t number(std::string_view text, std::size_t minimum, std::size_t maximum) {
    std::size_t n{};
    const auto end = text.data() + text.size();
    const auto parsed = std::from_chars(text.data(), end, n);
    if (parsed.ec != std::errc{} || parsed.ptr != end || n < minimum || n > maximum) {
        throw std::invalid_argument("Invalid CPU benchmark argument: " + std::string(text));
    }
    return n;
}

void prepare(const Oracle& oracle, const fs::path& dir, double feature) {
    if (!fs::create_directory(dir)) {
        throw std::invalid_argument("Use a fresh input directory");
    }
    binary(dir / "fit.bin", sample_queries(oracle, fit_count, 0, .5, feature / 2));
    binary(dir / "queries.bin", sample_queries(oracle, query_count, 10000, .5, feature / 2));
}

template <class Build>
void measure(const std::string& method, Build build, const Samples& queries, std::size_t budget) {
    // Warm the construction path and release the scratch field before timing.
    const auto warm_sum = [&] {
        const auto warm = build();
        return warm_queries([&](Vec3 p) { return warm.query(p); }, queries);
    }();
    const auto start = Clock::now();
    const auto field = build();
    const auto build_ms = seconds(start) * 1000;
    if (field.bytes() > budget) {
        throw std::runtime_error("Field exceeds byte cap");
    }
    auto query = [&](Vec3 p) { return field.query(p); };
    const auto expected = warm_queries(query, queries);
    const auto batch = measure_query_batch(query, queries);
    if (!std::isfinite(batch.checksum) || batch.checksum != expected || expected != warm_sum) {
        throw std::runtime_error("Unstable query checksum for " + method);
    }

    // Save the entire prediction stream for the driver's exact comparison, outside the timers.
    std::vector<double> predictions;
    predictions.reserve(queries.size());
    const auto metrics = evaluate(
        [&](Vec3 p) {
            predictions.push_back(query(p));
            return predictions.back();
        },
        queries);
    if (std::accumulate(predictions.begin(), predictions.end(), 0.0) != batch.checksum) {
        throw std::runtime_error("Validation checksum differs for " + method);
    }
    binary(fs::path("predictions") / (method + ".bin"), predictions);
    std::cout << std::setprecision(17) << R"({"method":)" << std::quoted(method) << R"(,"budget":)"
              << budget << R"(,"bytes":)" << field.bytes() << R"(,"build_ms":)" << build_ms
              << R"(,"query_ns":)" << batch.ns_per_query << R"(,"checksum":)" << batch.checksum
              << R"(,"mae":)" << metrics.mae << "}\n";
}

void run(const Oracle& oracle, const fs::path& dir, std::size_t budget, std::size_t rotation) {
    const auto fit = load_samples(dir / "fit.bin");
    const auto queries = load_samples(dir / "queries.bin");
    if (fit.size() != fit_count || queries.size() != query_count) {
        throw std::invalid_argument("Unexpected fit or query count");
    }
    if (!fs::create_directory("predictions")) {
        throw std::invalid_argument("Use a fresh measurement directory");
    }
    const Distance reference = [&](Vec3 p) { return oracle.distance(p); };
    auto packed = [&](Encoding mode) {
        const PrecisionTree tree(reference, fit, 4, Box{}, CornerEvaluation::deduplicated);
        const PrecisionDP dp(tree, budget, mode);
        return PackedField(tree, dp.allocate(budget));
    };
    std::array<std::function<void()>, 4> methods{
        [&] { measure("grid", [&] { return UniformGrid(reference, budget); }, queries, budget); },
        [&] {
            measure(
                "adaptive", [&] { return AdaptiveField(reference, fit, budget); }, queries, budget);
        },
        [&] { measure("packed_f32", [&] { return packed(Encoding::f32); }, queries, budget); },
        [&] { measure("packed_q8", [&] { return packed(Encoding::q8); }, queries, budget); }};
    std::rotate(methods.begin(), methods.begin() + rotation, methods.end());
    for (const auto& method : methods) {
        method();
    }
}
} // namespace

int main(int argc, char** argv) {
    try {
        const std::string mode = argc > 1 ? argv[1] : "";
        if (mode == "--info" && argc == 2) {
            std::cout << R"({"protocol":"cpu-v1","configuration":)"
                      << std::quoted(SDF_BUILD_CONFIGURATION) << R"(,"compiler":)"
                      << std::quoted(SDF_COMPILER) << R"(,"cgal":)" << SDF_CGAL
                      << R"(,"fit_count":)" << fit_count << R"(,"query_count":)" << query_count
                      << R"(,"shapes":["torus","thin_box","double_sphere","sphere"]})" << '\n';
        } else if (mode == "--prepare" && (argc == 3 || argc == 5)) {
            const std::string shape = argc == 5 ? argv[3] : "torus";
            const double feature = argc == 5 ? parse_feature(argv[4]) : default_feature;
            prepare(*analytic_oracle(shape, feature), argv[2], feature);
        } else if (mode == "--measure" && (argc == 5 || argc == 7)) {
            const std::string shape = argc == 7 ? argv[5] : "torus";
            const double feature = argc == 7 ? parse_feature(argv[6]) : default_feature;
            run(*analytic_oracle(shape, feature), argv[2], number(argv[3], 512, 131072),
                number(argv[4], 0, 3));
        } else {
            throw std::invalid_argument("Use the driver: python scripts/cpu/cpu_bench.py --help");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
