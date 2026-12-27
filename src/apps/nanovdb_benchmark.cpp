#include "nanovdb_field.hpp"

namespace {
using namespace nano_study;

void scan(const Oracle& oracle) {
    std::cout << "n,float,fp8\n";
    for (int n = 16; n <= 256; n += 4) {
        auto source = level_set(oracle, n);
        const auto f = NanoField<float>(*source).bytes();
        const auto q = NanoField<nv::Fp8>(*source).bytes();
        std::cout << n << ',' << f << ',' << q << '\n';
    }
}

enum class Study { original, development, sparse };

void cell(const Oracle& oracle, std::size_t cap, int float_n, int fp8_n, const fs::path& dir,
          Study study) {
    require(cap >= 8192 && cap <= 1048576, "Invalid cap");
    const bool dev = study == Study::development;
    const bool compare = study == Study::sparse;
    const unsigned seed = dev ? 37 : 0;
    const Distance truth = [&](Vec3 p) { return oracle.distance(p); };
    const auto fit = sample_queries(oracle, count, seed, 0.5, 0.02);
    std::vector<std::unique_ptr<PackedField>> fields;
    std::vector<Method> methods;
    std::ofstream builds;
    if (compare) {
        builds = output(dir / "builds.csv");
        builds << "method,seconds,load_before,load_after,candidates,oracle_calls,branches,states\n";
    }
    // Build each field independently, charging the entire tree, exact DP and packing.
    auto packed = [&](const std::string& name, Encoding enc, bool sparse, LeafFit mode) {
        const auto before = compare ? load() : 0;
        const auto start = Clock::now();
        const auto tree = sparse
                              ? PrecisionTree::sparse(truth, fit, 8, 4096, mode)
                              : PrecisionTree(truth, fit, 5, Box{}, CornerEvaluation::deduplicated);
        const PrecisionDP dp(tree, cap, enc);
        const auto allocation = dp.allocate(cap);
        fields.push_back(std::make_unique<PackedField>(tree, allocation));
        if (compare) {
            const double elapsed = seconds(start);
            builds << name << ',' << elapsed << ',' << before << ',' << load() << ','
                   << tree.nodes.size() << ',' << tree.spatial.physical_oracle_calls << ','
                   << allocation.branches << ',' << dp.states << '\n';
        }
        methods.push_back(method(name, *fields.back()));
    };
    for (auto enc : {Encoding::f32, Encoding::q8}) {
        const std::string suffix = enc == Encoding::f32 ? "_f32" : "_q8";
        packed((dev ? "vertices" : "packed") + suffix, enc, dev, LeafFit::vertices);
    }
    std::unique_ptr<NanoField<float>> nf;
    std::unique_ptr<NanoField<nv::Fp8>> nq;
    auto grid = [&](auto& field, int n, const std::string& name) {
        if (n) {
            const auto before = compare ? load() : 0;
            const auto start = Clock::now();
            using Field = typename std::decay_t<decltype(field)>::element_type;
            field = std::make_unique<Field>(*level_set(oracle, n));
            if (compare) {
                const double elapsed = seconds(start);
                builds << name << ',' << elapsed << ',' << before << ',' << load() << ",,"
                       << (n + 1) * (n + 1) * (n + 1) << ",,\n";
            }
            methods.push_back(method(name, *field));
        }
    };
    grid(nf, float_n, "nano_float");
    grid(nq, fp8_n, "nano_fp8");
    if (dev || compare) {
        packed("sparse_f32", Encoding::f32, true, LeafFit::gauss);
        packed("sparse_q8", Encoding::q8, true, LeafFit::gauss);
    }
    for (const auto& m : methods) {
        require(m.bytes <= cap, "Field exceeds cap");
    }
    const auto volume = sample_queries(oracle, count, seed + 10000, 0, 0.02);
    const auto near = sample_queries(oracle, count, seed + 20000, 1, 0.02);
    auto stats = output(dir / "stats.csv"), times = output(dir / "times.csv");
    stats << "dataset,method,bytes,count,mae,max_abs\n";
    times << "dataset,method,round,position,load_before,load_after,ns\n";
    measure(methods, volume, "volume", dir, stats, times, !dev);
    measure(methods, near, "near", dir, stats, times, !dev);
    if (nf || nq) {
        Samples band;
        for (auto s : volume) {
            if ((!nf || nf->supported(s.point)) && (!nq || nq->supported(s.point))) {
                band.push_back(s);
            }
        }
        measure(methods, band, "band", dir, stats, times, !dev);
    }
}

void check() {
    auto oracle = analytic_oracle("sphere", 0.04);
    const auto src = level_set(*oracle, 64);
    const NanoField<float> f(*src);
    const NanoField<nv::Fp8> q(*src);
    require(q.bytes() < f.bytes(), "Missing quantization");
    auto verify = [&](const auto& field, double tol) {
        require(field.supported({0.55, 0, 0}) && !field.supported({0, 0, 0}),
                "Invalid active stencil");
        for (double x : {0., 0.5, 0.54, 0.55, 0.5625, 0.6, 1.}) {
            const double exact = std::clamp(x - 0.55, -3. / 32, 3. / 32);
            require(std::abs(field.query({x, 0, 0}) - exact) < tol,
                    "Invalid world-space level set");
        }
    };
    verify(f, 1e-6);
    verify(q, 0.001);
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 2 && std::string(argv[1]) == "--check") {
            check();
        } else if (argc == 3 && std::string(argv[1]) == "--scan") {
            scan(*analytic_oracle(argv[2], 0.04));
        } else if (argc == 7) {
            const std::string flag = argv[1];
            require(flag == "--cell" || flag == "--develop" || flag == "--sparse", "Invalid study");
            const auto study = flag == "--cell"      ? Study::original
                               : flag == "--develop" ? Study::development
                                                     : Study::sparse;
            cell(*analytic_oracle(argv[2], 0.04), std::stoul(argv[3]), std::stoi(argv[4]),
                 std::stoi(argv[5]), argv[6], study);
        } else {
            throw std::invalid_argument("Use scripts/cpu/nanovdb_study.py");
        }
    } catch (const Busy&) {
        return 75;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
