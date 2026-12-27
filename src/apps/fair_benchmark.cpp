#include "fair_fit.hpp"
#include "fair_probes.hpp"
#include "fair_shapes.hpp"

namespace fair {
void scan(const Shape& shape, const fs::path& dir) {
    const Distance truth = [&](Vec3 p) { return shape.distance(p); };
    auto controls = output(dir / "controls.csv");
    controls << "zero,gap,good,signs,components,chi,boundary,nonmanifold,hits,exhausted\n";
    shape.validate(controls);
    extract(truth).write(controls);
    const auto rays = trace(truth, true);
    controls << ','
             << std::count_if(rays.depths.begin(), rays.depths.end(),
                              [](double t) { return t >= 0; })
             << ',' << rays.exhausted << '\n';
    auto sizes = output(dir / "sizes.csv");
    sizes << "n,f32,q8\n";
    for (int n = 16; n <= 256; n += 4) {
        const auto grid = level_set(shape, n);
        sizes << n << ',' << NanoField<float>(*grid).bytes() << ','
              << NanoField<nv::Fp8>(*grid).bytes() << '\n';
    }
}

struct Record {
    Method queries;
    Distance sample;
    std::function<bool(Vec3)> supported;
    std::function<std::vector<Face>()> faces;
    int n;
    Fit fit;
};

void cell(const Shape& shape, int seed, int kib, int nf, int nq, const fs::path& dir, bool timing) {
    require(kib >= 8 && kib <= 1024, "Invalid cap");
    const size_t cap = 1024 * kib;
    const Distance truth = [&](Vec3 p) { return shape.distance(p); };
    const auto fit = sample_queries(shape, count, seed, .5, .02);
    const auto uniform = sample_queries(shape, count, seed + 10000, 0, .02);
    const auto near = sample_queries(shape, count, seed + 20000, 1, .02);
    auto builds = output(dir / "private-builds.csv");
    builds << "method,seconds\n";
    std::vector<Record> records;
    for (auto encoding : {Encoding::f32, Encoding::q8}) {
        const bool full = encoding == Encoding::f32;
        const std::string suffix = full ? "_f32" : "_q8";
        for (std::string kind : {"packed", "vertices", "gauss"}) {
            const auto name = kind + suffix;
            const auto start = Clock::now();
            const auto tree =
                kind == "packed"
                    ? PrecisionTree(truth, fit, 5, Box{}, CornerEvaluation::deduplicated)
                    : PrecisionTree::sparse(truth, fit, 8, 4096,
                                            kind == "gauss" ? LeafFit::gauss : LeafFit::vertices);
            const PrecisionDP dp(tree, cap, encoding);
            const auto allocation = dp.allocate(cap);
            auto field = std::make_shared<PackedField>(tree, allocation);
            builds << name << ',' << seconds(start) << '\n';
            auto faces = timing ? std::vector<Face>{} : interfaces(tree, allocation);
            records.push_back({method(name, *field),
                               [field](Vec3 p) { return field->query(p); },
                               {},
                               [faces = std::move(faces)]() mutable { return std::move(faces); },
                               0,
                               {}});
        }
        auto grid = [&](auto type, int n, bool fitted) {
            if (!n) {
                return;
            }
            const std::string name = (fitted ? "fitted" : "plain") + suffix;
            const auto start = Clock::now();
            auto source = level_set(shape, n);
            Fit info;
            if (fitted) {
                info = fit_grid(*source, shape, n);
            }
            auto field = std::make_shared<NanoField<decltype(type)>>(*source);
            builds << name << ',' << seconds(start) << '\n';
            records.push_back({method(name, *field), [field](Vec3 p) { return field->query(p); },
                               [field](Vec3 p) { return field->supported(p); },
                               [field, n] { return grid_faces(*field, n); }, n, info});
        };
        for (bool fitted : {false, true}) {
            if (full) {
                grid(float{}, nf, fitted);
            } else {
                grid(nv::Fp8{}, nq, fitted);
            }
        }
    }
    Samples band;
    std::vector<Method> methods;
    for (const auto& record : records) {
        require(record.queries.bytes <= cap, "Cap exceeded");
        methods.push_back(record.queries);
    }
    if (nf || nq) {
        for (auto s : uniform) {
            if (std::all_of(records.begin(), records.end(),
                            [&](const Record& r) { return !r.n || r.supported(s.point); })) {
                band.push_back(s);
            }
        }
    }
    if (timing) {
        auto stats = output(dir / "stats.csv"), times = output(dir / "times.csv");
        times << "dataset,method,round,position,load_before,load_after,ns\n";
        measure(methods, near, "near", dir, stats, times, true);
        if (!band.empty()) {
            measure(methods, band, "band", dir, stats, times, true);
        }
        return;
    }
    const auto reference = trace(truth, true);
    auto rows = output(dir / "rows.csv");
    rows << "method,bytes,n,active,isolated,cubes,iterations,sse_before,sse_after,residual,"
            "unsupported,near_count,near_mean,near_p99,near_max,band_count,band_mean,band_p99,band_"
            "max,jump_count,jump_mean,jump_p99,jump_max,opposite,components,chi,boundary,"
            "nonmanifold,exhausted,missed,false,depth_count,depth_mean,depth_p99,depth_max\n";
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
        rows << '\n';
    }
}
} // namespace fair

int main(int argc, char** argv) {
    try {
        using namespace fair;
        require(argc == 5 || argc == 8, "Use scripts/fair/fair_study.py");
        const std::string mode = argv[1], action = argv[2];
        const bool dev = mode == "dev";
        require(dev || mode == "final", "Unknown dataset");
        const int id = std::stoi(argv[3]);
        require(id >= 0 && id < int(names.size()), "Unknown shape");
        const Shape shape(id, dev);
        if (action == "scan" && argc == 5) {
            scan(shape, argv[4]);
        } else {
            require(argc == 8 && (action == "cell" || action == "time"), "Unknown action");
            cell(shape, dev ? 37 : 73103 + id, std::stoi(argv[4]), std::stoi(argv[5]),
                 std::stoi(argv[6]), argv[7], action == "time");
        }
    } catch (const nano_study::Busy&) {
        return 75;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
