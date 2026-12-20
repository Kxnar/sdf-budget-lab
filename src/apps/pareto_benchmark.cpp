#include "benchmark_io.hpp"
#include "sdf/tail.hpp"
#include "study_geometry.hpp"
#include <iostream>

namespace {
using namespace sdf;
using namespace sdf::bench;
namespace fs = std::filesystem;

struct Policy {
    const char* name;
    MixedWeights weights;
};

constexpr double third = 1. / 3;
constexpr std::array<Policy, 8> policies{{{"mse", {}},
                                          {"mean", {1, 0, 0}},
                                          {"tail", {0, 1, 0}},
                                          {"sign", {0, 0, 1}},
                                          {"half", {.5, .5, 0}},
                                          {"light", {.45, .45, .1}},
                                          {"balanced", {third, third, third}},
                                          {"guard", {.25, .25, .5}}}};

void time_queries(const fs::path& dir, const std::vector<PackedField>& fields,
                  const Samples& near) {
    auto timings = output(dir / "queries.csv");
    timings << "round,policy,ns_per_query,checksum\n";
    for (std::size_t round = 0; round <= fields.size(); ++round) {
        for (std::size_t j = 0; j < fields.size(); ++j) {
            const auto i = (j + round) % fields.size();
            double sum = 0;
            auto start = Clock::now();
            for (const auto& s : near) {
                sum += fields[i].query(s.point);
            }
            const double ns = seconds(start) * 1e9 / near.size();
            timings << round << ',' << policies[i].name << ',' << ns << ',' << sum << '\n';
        }
    }
}

void measure(const fs::path& dir, const std::string& shape, double feature, unsigned seed,
             bool smoke) {
    fs::create_directory(dir);
    const std::size_t budget = smoke ? 2048 : 32768;
    const unsigned count = smoke ? 1000 : 50000;
    ShiftedOracle oracle(shape, feature);
    const auto fit = sample_queries(oracle, smoke ? 500 : 10000, seed, .5, feature / 2);
    PrecisionTree tree([&](Vec3 p) { return oracle.distance(p); }, fit, smoke ? 3 : 5, Box{},
                       CornerEvaluation::deduplicated);
    Q8Losses losses(tree, fit);
    losses.apply(tree, Q8Objective::mse);
    const auto mse = PrecisionDP(tree, budget, Encoding::q8).allocate(budget);
    std::vector<double> grid{losses.p99(tree, mse)};
    const double upper = losses.cvar99(tree, mse);
    for (unsigned i = 0; i <= 8; ++i) {
        grid.push_back(upper * i / 8);
    }

    auto trace = output(dir / "search.csv");
    trace << "policy,threshold,objective,bytes,selected\n";
    std::vector<PackedField> fields;
    for (const auto& policy : policies) {
        const std::string name = policy.name;
        if (name == "mse") {
            trace << "mse,0," << mse.loss / fit.size() << ',' << mse.bytes << ",1\n";
            fields.emplace_back(tree, mse);
        } else {
            const auto result = allocate_mixed(tree, losses, budget, policy.weights,
                                               policy.weights.tail ? grid : std::vector<double>{0});
            for (const auto& step : result.search) {
                trace << name << ',' << step.threshold << ',' << step.objective << ',' << step.bytes
                      << ',' << (step.threshold == result.winner.threshold) << '\n';
            }
            fields.emplace_back(tree, result.allocation);
        }
        const auto& field = fields.back();
        if (field.bytes() > budget) {
            throw std::runtime_error("Byte cap exceeded");
        }
        binary(dir / (name + ".bin"), field.data(), field.payload_bytes());
    }
    trace.close();

    const auto near = sample_queries(oracle, count, seed + 20000, 1, feature / 2);
    const auto uniform = sample_queries(oracle, count, seed + 10000, 0, feature / 2);
    const auto probes = oracle.probes(shape, feature);
    for (const auto& [label, samples] : std::vector<std::pair<std::string, const Samples*>>{
             {"fit", &fit}, {"near", &near}, {"uniform", &uniform}, {"probes", &probes}}) {
        save_samples(dir / (label + ".csv"), *samples);
        for (std::size_t i = 0; i < fields.size(); ++i) {
            std::vector<double> predictions;
            for (const auto& s : *samples) {
                predictions.push_back(fields[i].query(s.point));
            }
            binary(dir / (policies[i].name + ("_" + label + ".bin")), predictions);
        }
    }
    time_queries(dir, fields, near);
    std::cout << dir.filename() << " complete" << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    try {
        const bool smoke = argc == 4 && std::string(argv[3]) == "--smoke";
        if ((argc != 3 && !smoke) || std::string(argv[1]) != "--out" ||
            !fs::create_directories(argv[2])) {
            throw std::invalid_argument("Usage: sdf_pareto_bench --out NEW_DIR [--smoke]");
        }
        const fs::path out(argv[2]);
        output(out / "config.json")
            << "{\"smoke\":" << (smoke ? "true" : "false")
            << ",\"field_object_bytes\":" << sizeof(PackedField)
            << ",\"build\":" << std::quoted(SDF_BUILD_CONFIGURATION) << "}\n";
        auto run = [&](const std::string& shape, double feature, unsigned seed) {
            const auto key = shape + "_" + std::to_string(feature) + "_" + std::to_string(seed);
            measure(out / key, shape, feature, seed, smoke);
        };
        if (smoke) {
            run("torus", .060, 73000);
        } else {
            for (unsigned seed : {73101u, 73102u}) {
                for (double f : {.020, .060}) {
                    run("thin_box", f, seed);
                }
                for (double f : {.035, .100}) {
                    run("torus", f, seed);
                }
                for (double f : {.060, .100}) {
                    run("double_sphere", f, seed);
                }
            }
        }
        output(out / "COMPLETE") << "pareto completed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
