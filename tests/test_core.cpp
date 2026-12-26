#include "sdf/metrics.hpp"
#include <cstring>
#include <filesystem>
#include <iostream>
#include <limits>

namespace {
using namespace sdf;
int checks = 0;

void check(bool condition, const std::string& message) {
    ++checks;
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void close(double a, double b, double tolerance, const std::string& message) {
    check(std::abs(a - b) <= tolerance, message);
}

template <class F> void throws(F f, const std::string& message) {
    bool caught = false;
    try {
        f();
    } catch (const std::exception&) {
        caught = true;
    }
    check(caught, message);
}

void traversal() {
    const Box domain{{-2, -3, -4}, {4, 5, 6}};
    for (double x : {0., .5, 1.}) {
        for (double y : {0., .5, 1.}) {
            for (double z : {0., .5, 1.}) {
                const Vec3 p = domain.point({x, y, z});
                auto box = domain;
                for (int level = 0; level < 6; ++level) {
                    const auto index = box.octant(p);
                    const auto expected = box.child(index);
                    check(box.descend(p) == index, "Child index on boundary");
                    for (int axis = 0; axis < 3; ++axis) {
                        check(box.lo[axis] == expected.lo[axis] &&
                                  box.hi[axis] == expected.hi[axis],
                              "Child bounds on boundary");
                    }
                }
            }
        }
    }
}

void grid_batches() {
    auto oracle = analytic_oracle("torus", 0.04);
    const Distance truth = [&](Vec3 p) { return oracle->distance(p); };
    for (const Box& domain : {Box{}, Box{{-0.3, 0.1, -0.7}, {1.9, 2.3, 0.8}}}) {
        std::vector<Vec3> points;
        for (const auto& s : sample_queries(*oracle, 1100, 77, 0.5, 0.02)) {
            points.push_back(domain.point((s.point + Vec3{1, 1, 1}) * 0.5));
        }
        for (unsigned i = 0; i < 8; ++i) {
            points.insert(points.begin() + 3 * i, domain.corner(i));
        }
        Samples samples;
        for (auto& p : points) {
            for (int axis = 0; axis < 3; ++axis) {
                p[axis] = std::clamp(p[axis], domain.lo[axis], domain.hi[axis]);
            }
            samples.push_back({p, 0});
        }
        for (const auto budget : {96u, 512u, 8192u, 65536u}) {
            const UniformGrid grid(truth, budget, domain);
            for (std::size_t count : {0, 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 1000}) {
                std::vector<double> out(count + 1, -12345.5), sampled(count + 1, -12345.5);
                grid.query_batch(points.data(), out.data(), count);
                grid.query_batch(
                    Samples(samples.begin(), samples.begin() + static_cast<std::ptrdiff_t>(count)),
                    sampled.data());
                for (std::size_t i = 0; i < count; ++i) {
                    const double expected = grid.query(points[i]);
                    check(!std::memcmp(&out[i], &expected, sizeof(double)), "Grid batch bits");
                    check(!std::memcmp(&sampled[i], &expected, sizeof(double)),
                          "Grid sample batch bits");
                }
                check(out[count] == -12345.5 && sampled[count] == -12345.5, "Grid batch overrun");
            }
            for (std::size_t lane = 0; lane < 5; ++lane) {
                for (int axis = 0; axis < 3; ++axis) {
                    for (double bad : {std::numeric_limits<double>::quiet_NaN(),
                                       std::nextafter(domain.hi[axis], 1e9),
                                       std::nextafter(domain.lo[axis], -1e9)}) {
                        std::vector<Vec3> invalid(points.begin(), points.begin() + 5);
                        invalid[lane][axis] = bad;
                        std::vector<double> out(5);
                        throws([&] { grid.query_batch(invalid.data(), out.data(), 5); },
                               "Grid batch should reject invalid points");
                    }
                }
            }
        }
    }
}

void fields() {
    const Distance plane = [](Vec3 p) { return 0.25 * p.x - 0.5 * p.y + 0.125 * p.z + 0.375; };
    auto sphere = analytic_oracle("sphere", 0.04);
    const auto samples = sample_queries(*sphere, 1024, 12, 0, 0.02);
    for (const auto budget : {512u, 1024u, 8192u, 32768u}) {
        UniformGrid grid(plane, budget);
        AdaptiveField adaptive(plane, samples, budget);
        check(grid.bytes() <= budget, "Grid exceeded budget");
        check(adaptive.bytes() <= budget, "Adaptive exceeded budget");
        check(adaptive.node_count() % 8 == 1, "Broken octree node count");
        check(adaptive.leaves().size() == adaptive.leaf_count(), "Broken leaf count");
        for (const auto& s : samples) {
            close(grid.query(s.point), plane(s.point), 1e-7, "Grid affine interpolation");
            close(adaptive.query(s.point), plane(s.point), 1e-7, "Octree affine interpolation");
        }
        for (unsigned i = 0; i < 8; ++i) {
            close(grid.query(Box{}.corner(i)), plane(Box{}.corner(i)), 1e-7,
                  "Grid upper/lower boundary");
            close(adaptive.query(Box{}.corner(i)), plane(Box{}.corner(i)), 1e-7,
                  "Adaptive boundary");
        }
        throws([&] { grid.query({1.01, 0, 0}); }, "Grid should reject out-of-domain query");
        throws([&] { adaptive.query({std::numeric_limits<double>::quiet_NaN(), 0, 0}); },
               "Adaptive should reject NaN");
    }
    throws([&] { UniformGrid field(plane, 1); }, "Small grid budget");
    throws([&] { AdaptiveField field(plane, samples, 1); }, "Small octree budget");
    throws([&] { AdaptiveField field(plane, {}, 1024); }, "Empty training pool");
    throws([&] { UniformGrid field(plane, 1024, {{0, 0, 0}, {0, 1, 1}}); }, "Invalid domain");
    throws(
        [&] {
            UniformGrid field([](Vec3) { return std::numeric_limits<double>::infinity(); }, 1024);
        },
        "Nonfinite oracle");
    Box domain{{-2, -3, -4}, {4, 5, 6}};
    UniformGrid grid(plane, 8192, domain);
    close(grid.query({4, 5, 6}), plane({4, 5, 6}), 1e-6, "Rectangular domain upper boundary");
    AdaptiveField a([&](Vec3 p) { return sphere->distance(p); }, samples, 8192);
    AdaptiveField b([&](Vec3 p) { return sphere->distance(p); }, samples, 8192);
    for (const auto& s : samples) {
        close(a.query(s.point), b.query(s.point), 0, "Deterministic allocation");
    }
}

void oracles() {
    auto sphere = analytic_oracle("sphere", 0.04);
    auto torus = analytic_oracle("torus", 0.04);
    auto plate = analytic_oracle("thin_box", 0.04);
    auto gap = analytic_oracle("double_sphere", 0.04);
    close(sphere->distance({0, 0, 0}), -0.55, 1e-12, "Sphere SDF");
    close(torus->distance({0.55, 0, 0}), -0.04, 1e-12, "Torus SDF");
    close(plate->distance({0, 0, 0}), -0.04, 1e-12, "Plate SDF");
    close(gap->distance({0, 0, 0}), 0.02, 1e-12, "Gap SDF");
    std::mt19937_64 rng(1);
    for (const auto* oracle : {sphere.get(), torus.get(), plate.get(), gap.get()}) {
        for (int i = 0; i < 100; ++i) {
            close(oracle->distance(oracle->surface(rng)), 0, 1e-12, "Surface sampling");
        }
        const auto probes = feature_probes(*oracle,
                                           oracle == torus.get()   ? "torus"
                                           : oracle == plate.get() ? "thin_box"
                                           : oracle == gap.get()   ? "double_sphere"
                                                                   : "sphere",
                                           0.04);
        const auto metric = evaluate([&](Vec3 p) { return oracle->distance(p); }, probes);
        close(metric.inside_recall, 1, 0, "Inside probes");
        close(metric.outside_recall, 1, 0, "Outside probes");
    }
    const auto a = sample_queries(*torus, 100, 2, 0.5, 0.02),
               b = sample_queries(*torus, 100, 2, 0.5, 0.02);
    for (std::size_t i = 0; i < a.size(); ++i) {
        close(norm(a[i].point - b[i].point), 0, 0, "Reproducible sampling");
        check(Box{}.contains(a[i].point), "Sample in domain");
    }
    throws([&] { sample_queries(*sphere, 0, 0, 0.5, 0.02); }, "Zero samples");
    throws([&] { analytic_oracle("torus", 0); }, "Invalid feature");
}

void metrics() {
    Samples s;
    for (int i = 1; i <= 100; ++i) {
        s.push_back({{double(i), 0, 0}, 0});
    }
    const auto m = evaluate([](Vec3 p) { return p.x; }, s);
    close(m.mae, 50.5, 1e-12, "MAE definition");
    close(m.p99, 99, 0, "p99 nearest rank");
    close(m.cvar99, 100, 0, "CVaR upper 1%");
    const auto signs =
        evaluate([](Vec3 p) { return p.x; }, {{{-1, 0, 0}, -1}, {{0, 0, 0}, 1}, {{0, 0, 0}, 0}});
    check(signs.sign_count == 2, "Exclude reference boundary");
    close(signs.sign_error, 0.5, 0, "Zero prediction is a wrong sign");
    close(signs.inside_recall, 1, 0, "Inside recall");
    close(signs.outside_recall, 0, 0, "Outside recall");
    throws([&] { evaluate([](Vec3) { return 0.; }, {}); }, "Empty metric input");
    unsigned calls = 0;
    auto query = [&](Vec3 p) {
        ++calls;
        return p.x;
    };
    const auto timing = time_queries(query, s, 3);
    check(calls == 4 * s.size(), "One warmup and three measured batches");
    close(timing.checksum, 4 * 5050., 0, "Checksum includes warmup");
    check(timing.p95_batch_ns >= timing.median_ns, "Batch timing order");
    throws([&] { measure_query_batch(query, {}); }, "Reject empty batch");
    check(timing.median_ns >= 0 && std::isfinite(timing.checksum), "Valid timing/checksum");
}

void meshes(const std::filesystem::path& fixtures) {
#ifdef SDF_WITH_CGAL
    auto cube = mesh_oracle((fixtures / "cube.off").string());
    close(cube->distance({0, 0, 0}), -0.5, 1e-12, "Mesh interior sign/distance");
    close(cube->distance({0.7, 0, 0}), 0.2, 1e-12, "Mesh exterior distance");
    close(cube->distance({0.5, 0, 0}), 0, 1e-12, "Mesh boundary");
    close(cube->distance({0.7, 0.7, 0.7}), std::sqrt(0.12), 1e-12, "Mesh vertex distance");
    std::mt19937_64 rng(5);
    for (int i = 0; i < 40; ++i) {
        close(cube->distance(cube->surface(rng)), 0, 1e-12, "Mesh area sampling");
    }
    for (const auto* name : {"open.off", "degenerate.off", "intersecting.off", "outside.off"}) {
        throws([&] { mesh_oracle((fixtures / name).string()); },
               std::string("Reject invalid mesh ") + name);
    }
    auto wall = mesh_oracle((fixtures / "thin_box.off").string());
    auto exact = analytic_oracle("thin_box", 0.04);
    const auto samples = sample_queries(*exact, 100, 4, 0.5, 0.02);
    for (const auto& s : samples) {
        close(wall->distance(s.point), s.distance, 1e-12, "CGAL vs analytic box");
    }
#else
    (void)fixtures;
    throws([] { mesh_oracle("unused"); }, "CGAL-disabled diagnostic");
#endif
}
} // namespace

int main(int argc, char** argv) {
    try {
        traversal();
        fields();
        grid_batches();
        oracles();
        metrics();
        meshes(argc > 1 ? argv[1] : "fixtures");
        std::cout << checks << " checks passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Failed after " << checks << " checks: " << e.what() << '\n';
        return 1;
    }
}
