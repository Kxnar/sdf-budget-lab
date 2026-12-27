#include "benchmark_io.hpp"
#include "sdf/precision.hpp"
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <nanovdb/math/SampleFromVoxels.h>
#include <nanovdb/tools/CreateNanoGrid.h>
#include <type_traits>

namespace {
using namespace sdf;
using namespace sdf::bench;
namespace fs = std::filesystem;
namespace nv = nanovdb;
using Source = nv::tools::build::Grid<float>;
constexpr std::size_t count = 32768;

void require(bool ok, const char* error) {
    if (!ok) {
        throw std::runtime_error(error);
    }
}

// Build both encodings from the same analytic level set, with the same zero alignment.
std::unique_ptr<Source> level_set(const Oracle& oracle, int n) {
    require(n >= 16 && n <= 256 && n % 4 == 0, "Invalid grid resolution");
    const double h = 2.0 / n;
    auto grid = std::make_unique<Source>(float(3 * h));
    grid->setTransform(h, nv::Vec3d(-1.0));
    {
        auto writer = grid->getWriteAccessor();
        for (int i = 0; i <= n; ++i) {
            for (int j = 0; j <= n; ++j) {
                for (int k = 0; k <= n; ++k) {
                    const double d = oracle.distance({i * h - 1, j * h - 1, k * h - 1});
                    if (std::abs(d) < 3 * h) {
                        writer.setValue(nv::Coord(i, j, k), float(d));
                    }
                }
            }
        }
    }
    nv::tools::build::NodeManager<Source> mgr(*grid);
    nv::tools::build::sdfToLevelSet(mgr);
    return grid;
}

template <class T> class NanoField {
    nv::GridHandle<> handle_;
    const nv::NanoGrid<T>* grid_;
    using Accessor = typename nv::NanoGrid<T>::AccessorType;
    Accessor acc_;
    nv::math::SampleFromVoxels<Accessor, 1, true> sampler_;

  public:
    explicit NanoField(const Source& source)
        : handle_(nv::tools::createNanoGrid<Source, T>(source)), grid_(handle_.grid<T>()),
          acc_(grid_->getAccessor()), sampler_(nv::math::createSampler<1>(acc_)) {
        require(grid_->isLevelSet() && handle_.gridCount() == 1, "Invalid NanoVDB level set");
    }

    // The sampler holds a reference to this instance's accessor.
    NanoField(const NanoField&) = delete;
    NanoField& operator=(const NanoField&) = delete;

    std::size_t bytes() const {
        return handle_.bufferSize() + sizeof(grid_) + sizeof(acc_) + sizeof(sampler_);
    }

    double query(Vec3 p) const {
        return sampler_(grid_->worldToIndex(nv::Vec3d(p.x, p.y, p.z)));
    }

    bool supported(Vec3 p) const {
        auto q = grid_->worldToIndex(nv::Vec3d(p.x, p.y, p.z));
        const auto low = nv::math::Floor<nv::Coord>(q);
        for (int i = 0; i < 8; ++i) {
            const nv::Coord c(low[0] + (i & 1), low[1] + ((i >> 1) & 1), low[2] + (i >> 2));
            if (!acc_.isActive(c)) {
                return false;
            }
        }
        return true;
    }
};

void scan(const Oracle& oracle) {
    std::cout << "n,float,fp8\n";
    for (int n = 16; n <= 256; n += 4) {
        auto source = level_set(oracle, n);
        const auto f = NanoField<float>(*source).bytes();
        const auto q = NanoField<nv::Fp8>(*source).bytes();
        std::cout << n << ',' << f << ',' << q << '\n';
    }
}

struct Method {
    std::string name;
    std::size_t bytes;
    std::function<void(const Samples&, double*)> run;
};

template <class Field> Method method(const std::string& name, const Field& field) {
    return {name, field.bytes(), [&field](const Samples& samples, double* out) {
                for (std::size_t i = 0; i < samples.size(); ++i) {
                    out[i] = field.query(samples[i].point);
                }
            }};
}

struct Busy {};

double load() {
#ifdef __linux__
    double value = 0;
    require(getloadavg(&value, 1) == 1, "Missing system load");
    if (value >= 2.5) {
        throw Busy{};
    }
    return value;
#else
    throw std::runtime_error("Timing requires Linux load averages");
#endif
}

void measure(const std::vector<Method>& methods, const Samples& samples, const std::string& dataset,
             const fs::path& dir, std::ostream& stats, std::ostream& times, bool timed) {
    require(!samples.empty(), "Empty query set");
    binary(dir / (dataset + ".bin"), samples);
    std::vector<std::vector<double>> expected;
    std::vector<double> out(samples.size());
    for (const auto& m : methods) {
        m.run(samples, out.data());
        expected.push_back(out);
        binary(dir / (dataset + "-" + m.name + ".bin"), out);
        double sum = 0, worst = 0;
        for (std::size_t i = 0; i < samples.size(); ++i) {
            const double err = std::abs(out[i] - samples[i].distance);
            require(std::isfinite(err), "Non-finite prediction");
            sum += err;
            worst = std::max(worst, err);
        }
        stats << dataset << ',' << m.name << ',' << m.bytes << ',' << samples.size() << ','
              << sum / samples.size() << ',' << worst << '\n';
    }
    if (!timed) {
        return;
    }
    for (unsigned r = 0; r < 12; ++r) {
        const auto n = methods.size();
        for (std::size_t j = 0; j < n; ++j) {
            const auto k = (r / 2 + ((r % 2) ? n - 1 - j : j)) % n;
            const auto& m = methods[k];
            const double before = load();
            const auto start = Clock::now();
            m.run(samples, out.data());
            const double ns = seconds(start) * 1e9 / samples.size();
            const double after = load();
            require(!std::memcmp(out.data(), expected[k].data(), out.size() * sizeof(double)),
                    "Unstable prediction bytes");
            times << dataset << ',' << m.name << ',' << r << ',' << j << ',' << before << ','
                  << after << ',' << ns << '\n';
        }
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
