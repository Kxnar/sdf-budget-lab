#include "benchmark_io.hpp"
#include "sdf/tail.hpp"
#include "study_geometry.hpp"
#include <iostream>
#include <tuple>

namespace {
using namespace sdf;
using namespace sdf::bench;
namespace fs = std::filesystem;
constexpr unsigned candidates = 5;
using Menu = std::vector<PackedField>;
using Scores = std::array<double, candidates>;

Menu fit(const fs::path& dir, const Oracle& oracle, unsigned base, bool smoke) {
    const std::size_t cap = smoke ? 2048 : 32768;
    std::array<Samples, candidates> fits;
    for (unsigned k = 0; k < candidates; ++k) {
        fits[k] = sample_queries(oracle, smoke ? 250 : 5000, base + k, 0, .01);
        binary(dir / ("fit" + std::to_string(k) + ".bin"), fits[k]);
    }
    PrecisionTree tree([&](Vec3 p) { return oracle.distance(p); }, fits[0], smoke ? 3 : 5);
    output(dir / "corner_calls") << tree.spatial.oracle_calls << '\n';
    auto trace = output(dir / "menu.csv");
    trace << "seed,bytes,fit_sum\n";
    Menu fields;
    for (unsigned k = 0; k < candidates; ++k) {
        Q8Losses(tree, fits[k]).apply(tree, Q8Objective::excess, 0);
        const auto allocation = PrecisionDP(tree, cap, Encoding::q8).allocate(cap);
        fields.emplace_back(tree, allocation);
        const auto& field = fields.back();
        if (field.bytes() != allocation.bytes || allocation.bytes > cap) {
            throw std::runtime_error("Incorrect allocation size");
        }
        trace << base + k << ',' << allocation.bytes << ',' << allocation.loss << '\n';
        binary(dir / ("field" + std::to_string(k) + ".bin"), field.data(), field.payload_bytes());
    }
    return fields;
}

// Each binary row contains xyz, one shared distance label and all five predictions.
using Row = std::array<double, 4 + candidates>;

Scores evaluate(const Menu& fields, const Samples& samples, std::vector<Row>& evidence) {
    Scores scores{};
    for (const auto& [p, distance] : samples) {
        Row row{p.x, p.y, p.z, distance};
        for (unsigned k = 0; k < candidates; ++k) {
            row[4 + k] = fields[k].query(p);
            scores[k] += std::abs(row[4 + k] - distance);
        }
        evidence.push_back(row);
    }
    for (double& score : scores) {
        score /= samples.size();
    }
    return scores;
}

unsigned choose(const Menu& fields, const Scores& scores) {
    auto key = [&](unsigned k) { return std::make_tuple(scores[k], fields[k].bytes(), k); };
    unsigned best = 0;
    for (unsigned k = 1; k < candidates; ++k) {
        if (key(k) < key(best)) {
            best = k;
        }
    }
    return best;
}

Samples draw(const Oracle& oracle, unsigned m, unsigned seed, const std::string& method) {
    const unsigned n = m * m * m;
    std::mt19937_64 rng(seed);
    Samples samples;
    samples.reserve(n);
    auto add = [&](Vec3 p) { samples.push_back({p, oracle.distance(p)}); };
    for (unsigned i = 0; i < n; ++i) {
        const Vec3 u{unit(rng), unit(rng), unit(rng)};
        if (method == "grid") {
            const Vec3 cell{double(i % m), double((i / m) % m), double(i / (m * m))};
            add(Box{}.point((cell + u) * (1. / m)));
        } else if (method == "antithetic") {
            const auto p = Box{}.point(u);
            add(p);
            add(p * -1);
            if (samples.size() == n) {
                break;
            }
        } else {
            add(Box{}.point(u));
        }
    }
    return samples;
}

void measure(const fs::path& out, const std::string& shape, double feature, unsigned base,
             bool smoke) {
    const auto dir = out / (shape + "_" + std::to_string(feature));
    fs::create_directory(dir);
    ShiftedOracle oracle(shape, feature);
    const auto fields = fit(dir, oracle, base, smoke);
    auto trace = output(dir / "validation.csv");
    trace << "method,n,seed,choice,mae0,mae1,mae2,mae3,mae4\n";
    const auto sides = smoke ? std::vector<unsigned>{2, 4} : std::vector<unsigned>{4, 6, 8, 10};
    for (unsigned m : sides) {
        for (const std::string method : {"mc", "grid", "antithetic"}) {
            std::vector<Row> evidence;
            for (unsigned r = 0; r < (smoke ? 4u : 160u); ++r) {
                const auto seed = base + 100 * m + r;
                const auto samples = draw(oracle, m, seed, method);
                const auto scores = evaluate(fields, samples, evidence);
                trace << method << ',' << samples.size() << ',' << seed << ','
                      << choose(fields, scores);
                for (double score : scores) {
                    trace << ',' << score;
                }
                trace << '\n';
            }
            binary(dir / (method + std::to_string(m) + ".bin"), evidence);
        }
    }
    trace.close();
    std::vector<Row> reference;
    evaluate(fields, sample_queries(oracle, smoke ? 1024 : 262144, base + 9000, 0, .01), reference);
    binary(dir / "reference.bin", reference);
    std::cout << dir.filename() << " complete" << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    try {
        const bool smoke = argc == 4 && std::string(argv[3]) == "--smoke";
        if ((argc != 3 && !smoke) || std::string(argv[1]) != "--out" ||
            !fs::create_directories(argv[2])) {
            throw std::invalid_argument("Usage: sdf_variance_bench --out NEW_DIR [--smoke]");
        }
        const fs::path out(argv[2]);
        output(out / "config.json")
            << "{\"smoke\":" << (smoke ? "true" : "false")
            << ",\"field_object_bytes\":" << sizeof(PackedField)
            << ",\"build\":" << std::quoted(SDF_BUILD_CONFIGURATION) << "}\n";
        if (smoke) {
            measure(out, "torus", .060, 6700000, true);
        } else {
            measure(out, "thin_box", .020, 6710000, false);
            measure(out, "thin_box", .060, 6720000, false);
            measure(out, "torus", .035, 6730000, false);
            measure(out, "torus", .100, 6740000, false);
            measure(out, "double_sphere", .060, 6750000, false);
            measure(out, "double_sphere", .100, 6760000, false);
        }
        output(out / "COMPLETE") << "variance completed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
