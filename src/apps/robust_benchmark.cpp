#include "benchmark_io.hpp"
#include "sdf/robust.hpp"
#include "study_geometry.hpp"
#include <iostream>

namespace {
using namespace sdf;
using namespace sdf::bench;
namespace fs = std::filesystem;

double mae(const PackedField& field, const Samples& samples) {
    double total = 0;
    for (const auto& sample : samples) {
        total += std::abs(field.query(sample.point) - sample.distance);
    }
    return total / samples.size();
}

void measure(const fs::path& dir, const std::string& shape, double feature, unsigned seed,
             bool smoke) {
    fs::create_directory(dir);
    const std::size_t cap = smoke ? 2048 : 32768;
    const unsigned n = smoke ? 250 : 5000;
    const unsigned count = smoke ? 1000 : 50000;
    ShiftedOracle oracle(shape, feature);
    auto draw = [&](unsigned size, unsigned offset, double fraction) {
        return sample_queries(oracle, size, seed + offset, fraction, feature / 2);
    };
    const auto fit_u = draw(n, 0, 0);
    const auto fit_n = draw(n, 1000, 1);
    const auto valid_u = draw(n, 2000, 0);
    const auto valid_n = draw(n, 3000, 1);

    const auto start = Clock::now();
    PrecisionTree tree([&](Vec3 p) { return oracle.distance(p); }, fit_u, smoke ? 3 : 5, Box{},
                       CornerEvaluation::deduplicated);
    const auto losses = regime_losses(tree, fit_u, fit_n);
    std::vector<PackedField> fields;
    std::vector<std::size_t> sizes;
    std::vector<double> scores;
    for (unsigned k = 1; k <= 9; ++k) {
        for (std::size_t i = 0; i < losses.size(); ++i) {
            tree.nodes[i].loss[2] = losses[i].mixture(k / 10.);
        }
        const auto a = PrecisionDP(tree, cap, Encoding::q8).allocate(cap);
        fields.emplace_back(tree, a);
        if (a.bytes != fields.back().bytes() || a.bytes > cap) {
            throw std::runtime_error("Incorrect allocation size");
        }
        sizes.push_back(a.bytes);
        scores.push_back(a.loss);
    }
    const double build_s = seconds(start);
    const auto validate = Clock::now();
    std::vector<RegimeLoss> validation;
    for (const auto& field : fields) {
        validation.push_back({mae(field, valid_u), mae(field, valid_n)});
    }
    const auto decision = select_mix(validation, sizes, .1, .9);
    const double select_s = seconds(validate);
    output(dir / "selection.csv") << "low,nominal,high,robust,build_s,select_s\n"
                                  << decision.low + 1 << ',' << decision.nominal + 1 << ','
                                  << decision.high + 1 << ',' << decision.robust + 1 << ','
                                  << build_s << ',' << select_s << '\n';

    const auto uniform = draw(count, 4000, 0);
    const auto surface = draw(count, 5000, 1);
    const auto probes = oracle.probes(shape, feature);
    auto trace = output(dir / "menu.csv");
    trace << "candidate,bytes,fit_loss,valid_u,valid_n,regret,ns,checksum\n";
    for (std::size_t i = 0; i < fields.size(); ++i) {
        const auto& field = fields[i];
        auto batch = [&] {
            double sum = 0;
            for (const auto& sample : surface) {
                sum += field.query(sample.point);
            }
            return sum;
        };
        const double warm = batch();
        const auto timed = Clock::now();
        const double sum = batch();
        const double ns = seconds(timed) * 1e9 / surface.size();
        if (sum != warm) {
            throw std::runtime_error("Query checksum changed");
        }
        trace << i + 1 << ',' << sizes[i] << ',' << scores[i] << ',' << validation[i].uniform << ','
              << validation[i].surface << ',' << decision.worst_regret[i] << ',' << ns << ',' << sum
              << '\n';
        binary(dir / (std::to_string(i + 1) + ".bin"), field.data(), field.payload_bytes());
    }
    for (const auto& [label, samples] :
         std::vector<std::pair<std::string, const Samples*>>{{"fit_u", &fit_u},
                                                             {"fit_n", &fit_n},
                                                             {"valid_u", &valid_u},
                                                             {"valid_n", &valid_n},
                                                             {"uniform", &uniform},
                                                             {"near", &surface},
                                                             {"probes", &probes}}) {
        save_samples(dir / (label + ".csv"), *samples);
        for (std::size_t i = 0; i < fields.size(); ++i) {
            std::vector<double> predictions;
            for (const auto& s : *samples) {
                predictions.push_back(fields[i].query(s.point));
            }
            binary(dir / (std::to_string(i + 1) + "_" + label + ".bin"), predictions);
        }
    }
    std::cout << dir.filename() << " complete" << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    try {
        const bool smoke = argc == 4 && std::string(argv[3]) == "--smoke";
        if ((argc != 3 && !smoke) || std::string(argv[1]) != "--out" ||
            !fs::create_directories(argv[2])) {
            throw std::invalid_argument("Usage: sdf_robust_bench --out NEW_DIR [--smoke]");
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
            run("torus", .060, 184300);
        } else {
            for (unsigned seed : {184301u, 184302u}) {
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
        output(out / "COMPLETE") << "robust completed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
