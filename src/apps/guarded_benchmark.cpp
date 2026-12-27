#include "fair_metrics.hpp"
#include "guarded_shapes.hpp"

namespace fair {
constexpr std::array caps{384, 512, 768, 1024};
constexpr double support = .125;

struct GridSize {
    int n{};
    size_t bytes{};
};

using Menu = std::array<std::array<GridSize, 4>, 4>;

Menu sweep(const Oracle& shape, const fs::path& dir) {
    Menu menu{};
    auto out = output(dir / "sizes.csv");
    out << "n,narrow_f32,narrow_q8,wide_f32,wide_q8\n";
    for (int n = 16; n <= 256; n += 4) {
        out << n;
        for (int wide : {0, 1}) {
            auto grid = level_set(shape, n, wide ? support : 0.);
            const std::array sizes{NanoField<float>(*grid).bytes(),
                                   NanoField<nv::Fp8>(*grid).bytes()};
            for (int q : {0, 1}) {
                out << ',' << sizes[q];
                for (size_t i = 0; i < caps.size(); ++i) {
                    if (sizes[q] <= size_t(caps[i]) * 1024) {
                        menu[i][2 * wide + q] = {n, sizes[q]};
                    }
                }
            }
        }
        out << '\n';
    }
    return menu;
}

template <class T>
void add_grid(std::vector<Record>& fields, const Oracle& shape, std::string name, GridSize selected,
              bool wide) {
    const int n = selected.n;
    if (!n) {
        return;
    }
    auto grid = level_set(shape, n, wide ? support : 0.);
    auto fit = fit_grid(*grid, shape, n);
    auto field = std::make_shared<NanoField<T>>(*grid);
    require(field->bytes() == selected.bytes, "Fitted grid changed size");
    fields.push_back({method(name, *field), [field](Vec3 p) { return field->query(p); },
                      [field](Vec3 p) { return field->supported(p); },
                      [field, n] { return grid_faces(*field, n); }, n, fit});
}

void collect(const Oracle& shape, int seed, const fs::path& dir, bool dev, bool grids) {
    const auto truth = [&](Vec3 p) { return shape.distance(p); };
    const auto reference = trace(truth, true);
    auto control = output(dir / "controls.csv");
    control << "zero,gap,good,signs,components,chi,boundary,nonmanifold,hits,exhausted\n";
    if (const auto* draw = dynamic_cast<const Draw*>(&shape)) {
        draw->validate(control);
    } else {
        dynamic_cast<const Shape&>(shape).validate(control);
    }
    extract(truth).write(control);
    control << ','
            << std::count_if(reference.depths.begin(), reference.depths.end(),
                             [](double t) { return t >= 0; })
            << ',' << reference.exhausted << '\n';
    control.close();
    const auto menu = grids ? sweep(shape, dir) : Menu{};
    const auto fit = sample_queries(shape, count, seed, .5, .02);
    const auto uniform = sample_queries(shape, count, seed + 10000, 0, .02);
    const auto near = sample_queries(shape, count, seed + 20000, 1, .02);
    std::array<std::vector<Record>, 4> fields;
    // Reuse one candidate tree and one maximum-cap frontier for its smaller cuts.
    // Each retained field has independent storage. Release the tree before grid fits.
    for (auto mode : {LeafFit::vertices, LeafFit::gauss, LeafFit::guarded}) {
        if (dev && mode == LeafFit::vertices) {
            continue;
        }
        const std::string kind = mode == LeafFit::vertices ? "vertices"
                                 : mode == LeafFit::gauss  ? "gauss"
                                                           : "guarded";
        const auto tree = PrecisionTree::sparse(truth, fit, 8, 4096, mode);
        for (auto enc : {Encoding::f32, Encoding::q8}) {
            const PrecisionDP dp(tree, caps.back() * 1024, enc);
            for (size_t i = 0; i < caps.size(); ++i) {
                if (dev && i != 0 && i != caps.size() - 1) {
                    continue;
                }
                const auto allocation = dp.allocate(caps[i] * 1024);
                const auto field = std::make_shared<PackedField>(tree, allocation);
                const auto name = kind + (enc == Encoding::f32 ? "_f32" : "_q8");
                fields[i].push_back(
                    {method(name, *field),
                     [field](Vec3 p) { return field->query(p); },
                     {},
                     [faces = interfaces(tree, allocation)]() mutable { return std::move(faces); },
                     0,
                     {}});
            }
        }
    }
    for (size_t i = 0; i < caps.size(); ++i) {
        auto& records = fields[i];
        if (records.empty()) {
            continue;
        }
        for (int wide : {0, 1}) {
            const std::string name = wide ? "wide" : "narrow";
            add_grid<float>(records, shape, name + "_f32", menu[i][2 * wide], wide);
            add_grid<nv::Fp8>(records, shape, name + "_q8", menu[i][2 * wide + 1], wide);
        }
        auto supported = [&](const Samples& points) {
            Samples subset;
            for (auto s : points) {
                if (std::all_of(records.begin(), records.end(),
                                [&](const Record& r) { return !r.n || r.supported(s.point); })) {
                    subset.push_back(s);
                }
            }
            return subset;
        };
        for (const auto& r : records) {
            require(r.queries.bytes <= size_t(caps[i]) * 1024, "Cap exceeded");
        }
        auto rows = output(dir / (std::to_string(caps[i]) + ".csv"));
        const auto common = supported(near);
        write_metrics(rows, records, near, grids ? supported(uniform) : Samples{}, reference,
                      &common);
        std::cout << shape.name() << ' ' << caps[i] << std::endl;
        records.clear();
    }
}
} // namespace fair

int main(int argc, char** argv) {
    using namespace fair;
    try {
        require(argc == 4, "Use scripts/fair/guarded_study.py");
        const std::string mode = argv[1];
        const int i = std::stoi(argv[2]);
        const fs::path dir = argv[3];
        if (mode == "old" && i >= 0 && i < 4) {
            collect(Shape(i, true), 37, dir, true, false);
        } else if (mode == "seen" && (i == 2 || i == 7 || i == 9)) {
            collect(Shape(i), 73103 + i, dir, true, false);
        } else if (mode == "dev" && (i == 0 || i == 1 || i == 5 || i == 6)) {
            collect(Draw(i, true), 4401 + i, dir, true, i == 1);
        } else if (mode == "final" && i >= 0 && i < 12) {
            collect(Draw(i, false), 912711 + i, dir, false, true);
        } else {
            throw std::invalid_argument("Invalid shape or dataset");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
