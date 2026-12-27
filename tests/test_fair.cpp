#include "fair_fit.hpp"
#include "fair_probes.hpp"

namespace {
using namespace fair;

void face_check() {
    auto sphere = analytic_oracle("sphere", .04);
    auto fit = sample_queries(*sphere, 512, 37, .5, .02);
    const PrecisionTree tree([&](Vec3 p) { return sphere->distance(p); }, fit, 2);
    PrecisionAllocation cut;
    cut.choice.resize(tree.nodes.size(), Encoding::f32);
    cut.choice[0] = Encoding::branch;
    cut.choice[tree.spatial.nodes[0].field.first_child] = Encoding::branch;
    auto faces = interfaces(tree, cut);
    // Twelve original faces, three replaced by four each, twelve inside child zero.
    require(faces.size() == 33, "Wrong number of transition faces");
    auto jump = jumps([](Vec3 p) { return p.x < 0 ? -.125 : .25; }, faces);
    require(jump.opposite == 7 &&
                std::count(jump.magnitude.values.begin(), jump.magnitude.values.end(), .375) == 7,
            "Missed step across leaf faces");
}

void mesh_check() {
    auto sphere = analytic_oracle("sphere", .04);
    auto ball = extract([&](Vec3 p) { return sphere->distance(p); });
    require(ball.components == 1 && ball.chi == 2 && !ball.boundary && !ball.nonmanifold,
            "Bad closed sphere");
    auto pair = analytic_oracle("double_sphere", .04);
    auto two = extract([&](Vec3 p) { return pair->distance(p); });
    require(two.components == 2 && two.chi == 4 && !two.boundary, "Missing disconnected surface");
    auto plane = extract([](Vec3 p) { return p.x - .003; });
    require(plane.components == 1 && plane.chi == 1 && plane.boundary == 1024 && !plane.nonmanifold,
            "Bad open surface boundary");
    const auto rays = trace([&](Vec3 p) { return sphere->distance(p); }, true);
    require(!rays.exhausted && rays.depths.size() == 3456, "Ray count");
    for (int i = 0; i < 24; ++i) {
        for (int j = 0; j < 24; ++j) {
            const double x = (2. * i + 1) / 24 - 1, y = (2. * j + 1) / 24 - 1;
            const double d = .55 * .55 - x * x - y * y;
            const double expected = d < 0 ? -1 : 1 - std::sqrt(d);
            require(std::abs(expected - rays.depths[i * 24 + j]) < 1e-8, "Analytic ray depth");
        }
    }
}

void coverage_check() {
    auto sphere = analytic_oracle("sphere", .04);
    constexpr int n = 64;
    auto narrow = level_set(*sphere, n);
    auto wide = level_set(*sphere, n, .125);
    fit_grid(*wide, *sphere, n);
    NanoField<nanovdb::Fp8> a(*narrow), b(*wide);
    require(a.bytes() < b.bytes() && !a.supported({.67, 0, 0}), "Missing narrow-band edge");
    for (double offset : {-.125, -.12, .12, .125}) {
        Vec3 p{.55 + offset, 0, 0};
        require(b.supported(p) && std::abs(b.query(p) - offset) < .003,
                "Wide support or fitted value");
    }
}

void fit_check() {
    auto sphere = analytic_oracle("sphere", .04);
    constexpr int n = 32;
    auto source = level_set(*sphere, n);
    NanoField<float> original(*source);
    const auto f = fit_grid(*source, *sphere, n);
    require(f.relative <= 1e-9 && f.iterations > 0 && f.after < f.before * .01,
            "No improvement in fit");
    NanoField<float> fitted(*source);
    require(original.bytes() == fitted.bytes(), "Mask changed size");
    // Independently integrate the *converted* interpolant at the Gauss points.
    // This catches a correct solve whose results were never written to the grid.
    double sse = 0;
    size_t cubes = 0;
    const double h = 2. / n;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                const Vec3 centre{(i + .5) * h - 1, (j + .5) * h - 1, (k + .5) * h - 1};
                require(original.supported(centre) == fitted.supported(centre), "Mask changed");
                if (!original.supported(centre)) {
                    require(original.query(centre) == fitted.query(centre) ||
                                std::abs(sphere->distance(centre)) < 4 * h,
                            "Background changed");
                    continue;
                }
                ++cubes;
                for (int a : {-1, 1}) {
                    for (int b : {-1, 1}) {
                        for (int c : {-1, 1}) {
                            const auto p = centre + Vec3{double(a), double(b), double(c)} *
                                                        (h / std::sqrt(12.));
                            const double e = fitted.query(p) - sphere->distance(p);
                            sse += e * e;
                        }
                    }
                }
            }
        }
    }
    require(cubes == f.cubes && std::abs(sse - f.after) < .001 * f.after,
            "Stored fit differs from objective");
    auto faces = grid_faces(fitted, n);
    auto control = jumps([&](Vec3 p) { return fitted.query(p); }, faces);
    require(!faces.empty() && *std::max_element(control.magnitude.values.begin(),
                                                control.magnitude.values.end()) < 1e-6,
            "Discontinuous grid control");
}
} // namespace

int main() {
    try {
        face_check();
        mesh_check();
        fit_check();
        coverage_check();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
