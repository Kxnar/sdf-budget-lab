#include "sdf/precision.hpp"
#include "sdf/surface.hpp"
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <random>

using namespace sdf;

namespace {
int checks = 0;

void check(bool ok, const char* message) {
    ++checks;
    if (!ok) {
        throw std::runtime_error(message);
    }
}

template <class F> void rejects(F f) {
    bool caught = false;
    try {
        f();
    } catch (const std::exception&) {
        caught = true;
    }
    check(caught, "Expected exception");
}

void exhaustive() {
    PrecisionTree t([](Vec3 p) { return p.x; }, {{{0, 0, 0}, 0}}, 1);
    std::mt19937_64 rng(81);
    for (unsigned trial = 0; trial < 12; ++trial) {
        for (auto& node : t.nodes) {
            for (auto& loss : node.loss) {
                loss = double(rng() % 37);
            }
        }
        for (auto mode : {Encoding::branch, Encoding::f32, Encoding::q16, Encoding::q8}) {
            const auto max = sizeof(PackedField) + 300;
            PrecisionDP dp(t, max, mode);
            for (std::size_t cap = sizeof(PackedField) + 36; cap <= max; ++cap) {
                double best = std::numeric_limits<double>::infinity();
                std::size_t best_bytes = 0;
                auto consider = [&](double loss, std::size_t bytes) {
                    bytes += sizeof(PackedField);
                    if (bytes <= cap && (loss < best || (loss == best && bytes < best_bytes))) {
                        best = loss;
                        best_bytes = bytes;
                    }
                };
                for (unsigned e = 0; e < 3; ++e) {
                    if (mode == Encoding::branch || unsigned(mode) == e + 1) {
                        consider(t.nodes[0].loss[e], 36 - 8 * e);
                    }
                }
                // Enumerate all 3^8 child encoding assignments independently of DP.
                for (unsigned code = 0; code < 6561; ++code) {
                    unsigned value = code;
                    double loss = 0;
                    std::size_t bytes = 4;
                    bool valid = true;
                    for (unsigned c = 0; c < 8; ++c) {
                        unsigned e = value % 3;
                        value /= 3;
                        valid &= mode == Encoding::branch || unsigned(mode) == e + 1;
                        loss += t.nodes[1 + c].loss[e];
                        bytes += 36 - 8 * e;
                    }
                    if (valid) {
                        consider(loss, bytes);
                    }
                }
                const auto a = dp.allocate(cap);
                check(a.loss == best && a.bytes == best_bytes,
                      "Mixed-cost DP differs from exhaustive optimum");
                check(PackedField(t, a).bytes() == a.bytes, "Actual byte cost differs");
            }
        }
    }
}

void codecs() {
    for (auto e : {Encoding::f32, Encoding::q16, Encoding::q8}) {
        for (auto v : {Corners{{-1, -.25f, 0, .15f, .3f, .51f, .87f, 1}},
                       Corners{{-.01f, -.01f, -.01f, -.01f, -.01f, -.01f, -.01f, -.01f}}}) {
            const auto encoded = encode_corners(v, e);
            const auto decoded = encoded.decode();
            const double tolerance = e == Encoding::f32   ? 0
                                     : e == Encoding::q16 ? 2. / 65535
                                                          : 2. / 255;
            for (unsigned i = 0; i < 8; ++i) {
                check(std::abs(v[i] - decoded[i]) <= tolerance,
                      "Quantization error exceeds one step");
            }
        }
    }
    Corners invalid{};
    invalid[1] = std::numeric_limits<float>::infinity();
    rejects([&] { encode_corners(invalid, Encoding::q8); });
    rejects([&] { encode_corners(Corners{}, Encoding::branch); });
}

void real_tree() {
    auto oracle = analytic_oracle("torus", .047);
    auto fit = sample_queries(*oracle, 1024, 27, .5, .02);
    unsigned calls = 0;
    PrecisionTree t(
        [&](Vec3 p) {
            ++calls;
            return oracle->distance(p);
        },
        fit, 3);
    check(calls == 8 * t.nodes.size(), "Unexpected precision oracle calls");
    PrecisionDP joint(t, 8192);
    for (auto mode : {Encoding::f32, Encoding::q16, Encoding::q8, Encoding::branch}) {
        PrecisionDP dp(t, 8192, mode);
        for (auto cap : {100u, 512u, 2048u, 8192u}) {
            const auto a = dp.allocate(cap);
            PackedField f(t, a);
            double loss = 0;
            for (const auto& s : fit) {
                double e = (f.query(s.point) - s.distance) / 2;
                loss += e * e;
            }
            check(std::abs(loss - a.loss) < 1e-11, "Decoded fitting loss mismatch");
            check(f.bytes() <= cap, "Exceeded byte budget");
            check(joint.allocate(cap).loss <= a.loss + 1e-12,
                  "Joint worse than fixed encoding optimum");
            rejects([&] { f.query({2, 0, 0}); });
        }
    }
    rejects([&] { joint.allocate(83); });
    rejects([&] { joint.allocate(8193); });
    check(calls == 8 * t.nodes.size(), "Allocation called oracle");
    // Exact fit constant prefers one cheap leaf despite a large budget.
    PrecisionTree constant([](Vec3) { return -1.; }, {{{0, 0, 0}, -1}}, 2);
    auto a = PrecisionDP(constant, 4096).allocate(4096);
    check(a.bytes == sizeof(PackedField) + 20 && a.branches == 0 && a.loss == 0,
          "Constant cell/tie handling");
    check(PackedField(constant, a).query({1, 1, 1}) == -1, "Domain boundary query");
}

void malformed_allocations() {
    PrecisionTree tree([](Vec3) { return 1.; }, {{{0, 0, 0}, 1}}, 1);
    auto a = PrecisionDP(tree, 512).allocate(512);
    const auto bytes = a.bytes;
    for (auto invalid :
         {std::size_t(0), bytes - 1, bytes + 1, std::numeric_limits<std::size_t>::max()}) {
        a.bytes = invalid;
        rejects([&] { PackedField field(tree, a); });
    }
    a.bytes = bytes;
    a.choice[0] = Encoding::branch;
    rejects([&] { PackedField field(tree, a); });
    a.bytes = sizeof(PackedField) + 4 + 8 * 20;
    std::fill(a.choice.begin() + 1, a.choice.end(), Encoding::q8);
    check(PackedField(tree, a).bytes() == a.bytes, "Exact branch and leaf capacity");
    tree.spatial.nodes[0].field.first_child = 2;
    rejects([&] { PackedField field(tree, a); });
    rejects([&] { PrecisionDP invalid(tree, 512); });
    tree.spatial.nodes[0].field.first_child = std::numeric_limits<std::uint32_t>::max();
    rejects([&] { PrecisionDP invalid(tree, 512); });
    rejects([&] { PackedField field(tree, a); });
}

void full_fields() {
    const Distance oracle = [](Vec3 p) {
        return std::hypot(std::hypot(p.x, p.y) - .55, p.z) - .035;
    };
    for (unsigned depth : {0u, 2u, 5u}) {
        PrecisionTree tree(oracle, {{{0, 0, 0}, oracle({0, 0, 0})}}, depth);
        for (auto e : {Encoding::f32, Encoding::q8}) {
            PrecisionAllocation a;
            a.choice.resize(tree.nodes.size(), e);
            for (std::size_t v = 0; v < tree.nodes.size(); ++v) {
                if (tree.spatial.nodes[v].field.first_child) {
                    a.choice[v] = Encoding::branch;
                    ++a.branches;
                } else {
                    ++a.leaves[unsigned(e) - 1];
                }
            }
            a.bytes = sizeof(PackedField) + 4 * a.branches +
                      (e == Encoding::f32 ? 36 : 20) * a.leaves[unsigned(e) - 1];
            PackedField original(tree, a);
            std::size_t calls = 0;
            PackedField direct(oracle, depth, e, calls);
            check(direct.bytes() == a.bytes && original.bytes() == a.bytes,
                  "Full builder byte mismatch");
            check(
                std::equal(direct.data(), direct.data() + direct.payload_bytes(), original.data()),
                "Full builder differs from candidate packing");
            check(calls == 8 * a.leaves[unsigned(e) - 1], "Full builder oracle count");
        }
    }
    std::size_t calls = 0;
    PackedField affine([](Vec3 p) { return p.x + 2 * p.y - p.z; }, 6, Encoding::f32, calls);
    check(calls == 8 * 262144, "Depth-six oracle count");
    for (Vec3 p : std::vector<Vec3>{{-1, -1, -1}, {1, 1, 1}, {.017, -.023, .011}, {0, 0, 0}}) {
        check(std::abs(affine.query(p) - (p.x + 2 * p.y - p.z)) < 1e-12,
              "Depth-six affine reproduction");
    }
    rejects([&] { PackedField f(oracle, 7, Encoding::q8, calls); });
    rejects([&] { PackedField f(oracle, 1, Encoding::branch, calls); });
    rejects([&] {
        PackedField f([](Vec3) { return std::numeric_limits<double>::infinity(); }, 0,
                      Encoding::f32, calls);
    });
}

void selective_refinement() {
    auto oracle = analytic_oracle("torus", .035);
    const auto fit = sample_queries(*oracle, 10000, 201, .5, .0175);
    const Distance truth = [&](Vec3 p) { return oracle->distance(p); };
    PrecisionTree tree(truth, fit, 5);
    const auto first = tree.spatial.nodes[0].field.first_child;
    tree.spatial.nodes[0].field.first_child = std::numeric_limits<std::uint32_t>::max();
    rejects([&] { tree.refine_depth_six(truth, fit, 1); });
    rejects([&] { tree.refine_depth_seven(truth, fit, 1); });
    tree.spatial.nodes[0].field.first_child = first;
    const auto original = PrecisionDP(tree, 32768, Encoding::q8).allocate(32768);
    const auto old_nodes = tree.nodes;
    const auto none = tree.refine_depth_six(truth, fit, 0);
    check(none.empty() && tree.nodes.size() == 37449, "Zero selection must preserve baseline");
    std::vector<std::pair<double, std::size_t>> expected;
    for (std::size_t v = 0; v < tree.nodes.size(); ++v) {
        if (!tree.spatial.nodes[v].field.first_child && tree.nodes[v].loss[2] > 0) {
            expected.emplace_back(-tree.nodes[v].loss[2], v);
        }
    }
    std::sort(expected.begin(), expected.end());
    const auto selected = tree.refine_depth_six(truth, fit, 64);
    check(selected.size() == 64 && tree.nodes.size() == 37449 + 64 * 8,
          "Selective candidate count");
    check(tree.spatial.oracle_calls == 8 * 37449 + 64 * 64, "Selective oracle count");
    for (std::size_t i = 0; i < selected.size(); ++i) {
        check(selected[i].node == expected[i].second, "Residual ranking mismatch");
        check(selected[i].fitting_count > 0, "Empty selected parent");
        const auto first = tree.spatial.nodes[selected[i].node].field.first_child;
        for (unsigned c = 0; c < 8; ++c) {
            for (unsigned e = 0; e < 3; ++e) {
                const auto b = selected[i].box.child(c);
                double loss = 0;
                const auto corners = tree.nodes[first + c].corners[e].decode();
                for (const auto& s : fit) {
                    // Route from root to avoid inclusive-boundary ambiguity.
                    std::size_t v = 0;
                    Box box;
                    for (unsigned d = 0; d < 6; ++d) {
                        const auto f = tree.spatial.nodes[v].field.first_child;
                        if (!f) {
                            break;
                        }
                        const auto child = box.octant(s.point);
                        v = f + child;
                        box = box.child(child);
                    }
                    if (v == first + c) {
                        const auto err = (interpolate(corners, b, s.point) - s.distance) / 2;
                        loss += err * err;
                    }
                }
                check(std::abs(loss - tree.nodes[first + c].loss[e]) < 1e-14,
                      "Child fitting loss mismatch");
            }
        }
    }
    for (std::size_t v = 0; v < old_nodes.size(); ++v) {
        check(tree.nodes[v].loss == old_nodes[v].loss, "Refinement changed baseline option loss");
    }
    const auto a = PrecisionDP(tree, 32768, Encoding::q8).allocate(32768);
    PackedField field(tree, a);
    check(a.loss <= original.loss + 1e-12 && field.bytes() <= 32768,
          "Nested candidate optimum/cap");
    double actual = 0;
    for (const auto& s : fit) {
        const auto e = (field.query(s.point) - s.distance) / 2;
        actual += e * e;
    }
    check(std::abs(actual - a.loss) < 1e-12, "Selective decoded SSE mismatch");
    rejects([&] { tree.refine_depth_six(truth, fit, 64); });
    PrecisionTree small(truth, fit, 2);
    rejects([&] { small.refine_depth_six(truth, fit, 64); });
    PrecisionTree constant([](Vec3) { return 1.; }, {{{0, 0, 0}, 1}}, 5);
    check(constant.refine_depth_six([](Vec3) { return 1.; }, {{{0, 0, 0}, 1}}, 64).empty(),
          "Zero residual cells selected");
}

void topology() {
    for (const auto& shape : {"sphere", "torus", "thin_box", "double_sphere"}) {
        auto oracle = analytic_oracle(shape, .10);
        auto mesh = extract_surface(
            [&](Vec3 p) { return oracle->distance(p - Vec3{.017, -.023, .011}); }, 32);
        auto t = surface_topology(mesh);
        check(t.closed_manifold(), "Oracle surface is not a closed manifold");
        check(t.components == (std::string(shape) == "double_sphere" ? 2u : 1u),
              "Wrong oracle component count");
        check(t.euler == (std::string(shape) == "torus"           ? 0
                          : std::string(shape) == "double_sphere" ? 4
                                                                  : 2),
              "Wrong oracle Euler characteristic");
        mesh.triangles.pop_back();
        check(!surface_topology(mesh).closed_manifold(), "Missed punctured mesh");
    }
    check(extract_surface([](Vec3) { return 1.; }, 8).triangles.empty(), "Empty surface");
    rejects([] { extract_surface([](Vec3) { return 0.; }, 0); });
}

Corners scalar_decode_ref(const EncodedCorners& ec) {
    Corners v{};
    if (ec.encoding == Encoding::f32) {
        std::memcpy(v.data(), ec.data.data(), 32);
        return v;
    }
    float offset_f{}, scale_f{};
    std::memcpy(&offset_f, ec.data.data(), 4);
    std::memcpy(&scale_f, ec.data.data() + 4, 4);
    const double offset = offset_f, scale = scale_f;
    for (unsigned i = 0; i < 8; ++i) {
        std::uint16_t q = 0;
        if (ec.encoding == Encoding::q16) {
            std::memcpy(&q, ec.data.data() + 8 + 2 * i, 2);
        } else {
            q = ec.data[8 + i];
        }
        v[i] = static_cast<float>(offset + scale * q);
    }
    return v;
}

double scalar_query_ref(const PrecisionTree& tree, const PrecisionAllocation& a, Vec3 p) {
    Box b = tree.spatial.domain;
    std::size_t v = 0;
    while (a.choice[v] == Encoding::branch) {
        const auto c = b.octant(p);
        v = tree.spatial.nodes[v].field.first_child + c;
        b = b.child(c);
    }
    const auto e = a.choice[v];
    const auto corners = scalar_decode_ref(tree.nodes[v].corners[unsigned(e) - 1]);
    return interpolate(corners, b, p);
}

void packed_query_exactness_and_edge_cases() {
    static_assert(sizeof(void*) != 8 || sizeof(PackedField) == 64, "PackedField size changed");

    // Test both fast-path and extreme-exponent fallback corners in q8 and q16.
    const std::vector<Corners> corner_cases{
        {{-1.0f, -0.5f, -0.125f, 0.0f, 0.125f, 0.375f, 0.75f, 1.0f}},
        {{1.0f, 1.0f + 1e-6f, 1.0f + 2e-6f, 1.0f + 3e-6f, 1.0f + 4e-6f, 1.0f + 5e-6f, 1.0f + 6e-6f,
          1.0f + 7e-6f}},
        {{1.0e8f, 1.0e8f, 1.0e8f + 16.0f, 1.0e8f + 32.0f, 1.0e8f + 48.0f, 1.0e8f + 64.0f,
          1.0e8f + 80.0f, 1.0e8f + 96.0f}},
        {{1.0e-30f, 1.1e-30f, 1.2e-30f, 1.3e-30f, 1.4e-30f, 1.5e-30f, 1.6e-30f, 1.7e-30f}},
        {{1.0e30f, 1.0e30f, 1.1e30f, 1.2e30f, 1.3e30f, 1.4e30f, 1.5e30f, 1.6e30f}},
        {{0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f}},
        {{-0.0f, -0.0f, -0.0f, -0.0f, -0.0f, -0.0f, -0.0f, -0.0f}},
        {{-1.0e-20f, 0.0f, 1.0e-20f, 2.0e-20f, 3.0e-20f, 4.0e-20f, 5.0e-20f, 6.0e-20f}},
        {{16777216.0f, 16777218.0f, 16777220.0f, 16777222.0f, 16777224.0f, 16777226.0f, 16777228.0f,
          16777230.0f}},
    };
    const std::vector<Vec3> probe_points{
        {-1.0, -1.0, -1.0},
        {1.0, 1.0, 1.0},
        {0.0, 0.0, 0.0},
        {-0.0, -0.0, -0.0},
        {std::nextafter(0.0, -1.0), std::nextafter(0.5, 0.0), std::nextafter(1.0, 0.0)},
        {-0.5, 0.25, -0.75},
        {0.123456789012345, -0.987654321098765, 0.444444444444444},
    };
    for (const auto& c : corner_cases) {
        PrecisionTree tree([](Vec3) { return 0.0; }, {{{0, 0, 0}, 0.0}}, 0);
        tree.spatial.nodes[0].field.values = c;
        for (unsigned e = 0; e < 3; ++e) {
            const auto enc = static_cast<Encoding>(e + 1);
            tree.nodes[0].corners[e] = encode_corners(c, enc);
            const auto decoded = tree.nodes[0].corners[e].decode();
            const auto expected_decoded = scalar_decode_ref(tree.nodes[0].corners[e]);
            check(!std::memcmp(decoded.data(), expected_decoded.data(), sizeof(Corners)),
                  "EncodedCorners::decode bitwise mismatch");
            PrecisionAllocation a;
            a.choice = {enc};
            a.leaves[e] = 1;
            a.bytes = sizeof(PackedField) + 4 + tree.nodes[0].corners[e].payload_bytes();
            PackedField field(tree, a);
            for (const auto& p : probe_points) {
                const double actual = field.query(p);
                const double expected = scalar_query_ref(tree, a, p);
                check(!std::memcmp(&actual, &expected, sizeof(double)),
                      "PackedField::query single-leaf bitwise mismatch");
            }
        }
    }

    // Standard domain mixed-encoding and fixed-encoding bitwise equivalence, plus boundary/NaN.
    auto oracle = analytic_oracle("torus", 0.04);
    const auto fit = sample_queries(*oracle, 2048, 314, 0.5, 0.02);
    const auto queries = sample_queries(*oracle, 2048, 2718, 0.5, 0.02);
    const PrecisionTree tree([&](Vec3 p) { return oracle->distance(p); }, fit, 4, Box{},
                             CornerEvaluation::deduplicated);
    for (auto mode : {Encoding::f32, Encoding::q16, Encoding::q8, Encoding::branch}) {
        const auto a = PrecisionDP(tree, 16384, mode).allocate(16384);
        const PackedField field(tree, a);
        for (const auto& s : queries) {
            const double actual = field.query(s.point);
            const double expected = scalar_query_ref(tree, a, s.point);
            check(!std::memcmp(&actual, &expected, sizeof(double)),
                  "PackedField::query bitwise mismatch on torus");
        }
        for (const auto& p : probe_points) {
            const double actual = field.query(p);
            const double expected = scalar_query_ref(tree, a, p);
            check(!std::memcmp(&actual, &expected, sizeof(double)),
                  "PackedField::query boundary bitwise mismatch");
        }
        rejects([&] { field.query({std::numeric_limits<double>::quiet_NaN(), 0, 0}); });
        rejects([&] { field.query({0, std::numeric_limits<double>::quiet_NaN(), 0}); });
        rejects([&] { field.query({0, 0, std::numeric_limits<double>::quiet_NaN()}); });
        rejects([&] { field.query({std::nextafter(1.0, 2.0), 0, 0}); });
        rejects([&] { field.query({0, std::nextafter(-1.0, -2.0), 0}); });
    }

    // Non-default box bitwise equivalence across all encodings.
    const Box custom{{-0.3, 0.1, -0.7}, {1.9, 2.3, 0.8}};
    Samples custom_fit;
    for (int i = 0; i < 128; ++i) {
        const Vec3 t{(i % 8 + 0.3) / 8.0, ((i / 8) % 4 + 0.4) / 4.0, (i / 32 + 0.6) / 4.0};
        const Vec3 p = custom.point(t);
        custom_fit.push_back({p, std::hypot(p.x - 0.5, p.y - 1.0, p.z) - 0.4});
    }
    const Distance sphere = [](Vec3 p) { return std::hypot(p.x - 0.5, p.y - 1.0, p.z) - 0.4; };
    const PrecisionTree custom_tree(sphere, custom_fit, 3, custom, CornerEvaluation::deduplicated);
    for (auto mode : {Encoding::f32, Encoding::q16, Encoding::q8, Encoding::branch}) {
        const auto a = PrecisionDP(custom_tree, 4096, mode).allocate(4096);
        const PackedField field(custom_tree, a);
        for (const auto& s : custom_fit) {
            const double actual = field.query(s.point);
            const double expected = scalar_query_ref(custom_tree, a, s.point);
            check(!std::memcmp(&actual, &expected, sizeof(double)),
                  "PackedField::query non-default box bitwise mismatch");
        }
        for (unsigned c = 0; c < 8; ++c) {
            const Vec3 corner = custom.corner(c);
            const double actual = field.query(corner);
            const double expected = scalar_query_ref(custom_tree, a, corner);
            check(!std::memcmp(&actual, &expected, sizeof(double)),
                  "PackedField::query non-default corner bitwise mismatch");
        }
    }
}

bool same_bits(double a, double b) {
    return !std::memcmp(&a, &b, sizeof(double));
}

// Every kernel this CPU can run must reproduce the scalar reference bit for bit.
void check_kernels(const PrecisionTree& tree, const PrecisionAllocation& a,
                   const std::vector<Vec3>& points) {
    const PackedField field(tree, a);
    const Box box = tree.spatial.domain;
    std::vector<double> expected;
    Samples samples;
    for (const auto& p : points) {
        const double value = scalar_query_ref(tree, a, p);
        expected.push_back(value);
        samples.push_back({p, 0});
        check(same_bits(field.query(p), value), "Dispatched query bits");
    }
    const double sentinel = -12345.5;
    auto matches = [&](const std::vector<double>& out, std::size_t first, std::size_t count) {
        return !std::memcmp(out.data(), expected.data() + first, count * sizeof(double)) &&
               out[count] == sentinel;
    };
    for (std::size_t size : {0, 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 1000}) {
        const std::size_t count = std::min(size, points.size());
        // Shift the window so that each point visits different SIMD lanes.
        for (std::size_t first = 0; first <= std::min<std::size_t>(3, points.size() - count);
             ++first) {
            std::vector<double> out(count + 1, sentinel);
            field.query_batch(points.data() + first, out.data(), count);
            check(matches(out, first, count), "Batched query bits");
            const auto begin = samples.begin() + static_cast<std::ptrdiff_t>(first);
            std::fill(out.begin(), out.end(), sentinel);
            field.query_batch(Samples(begin, begin + static_cast<std::ptrdiff_t>(count)),
                              out.data());
            check(matches(out, first, count), "Batched sample query bits");
        }
    }
    // An invalid point must be rejected in every lane and in the scalar tail.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t count : {1, 4, 8, 13}) {
        for (std::size_t lane = 0; lane < count; ++lane) {
            for (int axis = 0; axis < 3; ++axis) {
                for (double bad :
                     {nan, std::nextafter(box.hi[axis], 1e9), std::nextafter(box.lo[axis], -1e9)}) {
                    std::vector<Vec3> invalid(count, points.front());
                    invalid[lane][axis] = bad;
                    std::vector<double> out(count);
                    rejects([&] { field.query_batch(invalid.data(), out.data(), count); });
                }
            }
        }
    }
}

std::vector<Vec3> boundary_points(const Box& box, unsigned cells) {
    std::vector<Vec3> points;
    const double inf = std::numeric_limits<double>::infinity();
    for (unsigned i = 0; i <= cells; ++i) {
        const double t = double(i) / cells;
        const Vec3 p = box.point({t, 1 - t, t});
        for (double toward : {-inf, 0., inf}) {
            Vec3 q = p;
            for (int axis = 0; axis < 3; ++axis) {
                q[axis] = toward == 0 ? p[axis] : std::nextafter(p[axis], toward);
                q[axis] = std::clamp(q[axis], box.lo[axis], box.hi[axis]);
            }
            points.push_back(q);
            points.push_back({q.x, p.y, q.z});
        }
    }
    return points;
}

void sparse_precision() {
    const auto oracle = analytic_oracle("torus", 0.04);
    const Distance truth = [&](Vec3 p) { return oracle->distance(p); };
    const auto fit = sample_queries(*oracle, 4096, 53, 0.75, 0.02);
    auto build = [&](unsigned depth, std::size_t limit, LeafFit mode) {
        return PrecisionTree::sparse(truth, fit, depth, limit, mode);
    };
    rejects([&] { build(5, 32, LeafFit::vertices); });
    rejects([&] { build(9, 32, LeafFit::vertices); });
    rejects([&] { build(8, 4097, LeafFit::vertices); });
    rejects([&] { build(8, 0, LeafFit::gauss); });
    rejects([&] { build(8, 32, static_cast<LeafFit>(7)); });
    rejects([&] { PrecisionTree::sparse(truth, {}, 8, 32, LeafFit::gauss); });
    rejects([&] {
        unsigned calls = 0;
        PrecisionTree::sparse(
            [&](Vec3 p) {
                return ++calls > 8 ? std::numeric_limits<double>::infinity() : truth(p);
            },
            fit, 8, 32, LeafFit::gauss);
    });
    const Distance flat = [](Vec3) { return 0.0; };
    auto empty = PrecisionTree::sparse(flat, {{{0, 0, 0}, 0}}, 8, 32, LeafFit::gauss);
    check(empty.nodes.size() == 37449, "Zero residual must not expand");

    for (auto mode : {LeafFit::vertices, LeafFit::gauss, LeafFit::guarded}) {
        const auto tree = build(8, 32, mode);
        check(tree.nodes.size() == 37449 + 8 * 32 * 3, "Bounded refinement");
        const auto expected_calls =
            8 + (tree.nodes.size() - 1) * (mode == LeafFit::guarded ? 16 : 8);
        check(tree.nodes.size() == tree.spatial.nodes.size() &&
                  tree.spatial.oracle_calls == expected_calls &&
                  tree.spatial.physical_oracle_calls == expected_calls,
              "Sparse sampling cost");
        if (mode == LeafFit::guarded) {
            const auto gauss = build(8, 32, LeafFit::gauss);
            const auto vertex = build(8, 32, LeafFit::vertices);
            size_t repairs = 0, clamps = 0, unchanged = 0;
            // Identical boxes through depth five, before adaptive ranking.
            for (size_t i = 1; i < 37449; ++i) {
                const auto& sampled = vertex.spatial.nodes[i].field.values;
                const auto& fitted = gauss.spatial.nodes[i].field.values;
                const auto& guarded = tree.spatial.nodes[i].field.values;
                const bool crossing = *std::min_element(sampled.begin(), sampled.end()) < 0 &&
                                      *std::max_element(sampled.begin(), sampled.end()) >= 0;
                for (int j = 0; j < 8; ++j) {
                    check((sampled[j] < 0) == (guarded[j] < 0), "Wrong guarded corner sign");
                    if ((sampled[j] < 0) != (fitted[j] < 0)) {
                        check(guarded[j] == sampled[j], "Expected vertex fallback");
                        ++repairs;
                    } else if (crossing && sampled[j] - .25f * std::abs(sampled[j]) > fitted[j]) {
                        check(guarded[j] == sampled[j] - .25f * std::abs(sampled[j]),
                              "Expected guard bound");
                        ++clamps;
                    } else {
                        check(guarded[j] == fitted[j], "Unexpected guard change");
                        ++unchanged;
                    }
                }
            }
            check(repairs && clamps && unchanged, "Missing guard cases");
        }
        std::vector<Vec3> probes;
        // Exercise reachable deep descriptors, including points one ULP from deep faces.
        for (const auto& sample : fit) {
            auto p = sample.point;
            std::size_t v = 0;
            Box b;
            unsigned depth = 0;
            while (const auto first = tree.spatial.nodes[v].field.first_child) {
                check(first > v && first + 7 < tree.nodes.size(), "Sparse child range");
                v = first + b.descend(p);
                ++depth;
            }
            check(depth <= 8, "Sparse depth bound");
            if (depth == 8) {
                probes.push_back(p);
                for (int i = 0; i < 3; ++i) {
                    Vec3 q = p;
                    q[i] = b.lo[i];
                    probes.push_back(q);
                    q[i] = std::nextafter(q[i], -1.0);
                    probes.push_back(q);
                }
            }
        }
        check(!probes.empty(), "No depth-eight probes");
        const auto faces = boundary_points(Box{}, 256);
        probes.insert(probes.end(), faces.begin(), faces.end());
        for (auto enc : {Encoding::f32, Encoding::q8, Encoding::q16}) {
            // Force the complete candidate topology, including all eight prefix branches.
            PrecisionAllocation all;
            for (const auto& node : tree.spatial.nodes) {
                const bool split = node.field.first_child != 0;
                all.choice.push_back(split ? Encoding::branch : enc);
                all.branches += split;
            }
            const auto length = tree.nodes[0].corners[unsigned(enc) - 1].payload_bytes();
            all.bytes =
                sizeof(PackedField) + 4 * tree.nodes.size() + length * (1 + 7 * all.branches);
            check_kernels(tree, all, probes);
            all.bytes =
                sizeof(PackedField) + std::size_t(std::numeric_limits<std::uint32_t>::max());
            rejects([&] { PackedField invalid(tree, all); });
            constexpr std::size_t cap = 384 * 1024;
            const auto a = PrecisionDP(tree, cap, enc).allocate(cap);
            const PackedField field(tree, a);
            check(field.bytes() <= cap, "Sparse DP cap");
            double loss = 0;
            for (const auto& s : fit) {
                const double expected = scalar_query_ref(tree, a, s.point);
                check(same_bits(field.query(s.point), expected), "Sparse DP scalar reference");
                const double error = (expected - truth(s.point)) / tree.spatial.domain.scale();
                loss += error * error;
            }
            check(std::abs(loss - a.loss) < 1e-12, "Sparse DP oracle loss");
        }
    }
}

void packed_prefix_boundaries() {
    const Distance truth = [](Vec3 p) { return norm(p) - 0.5; };
    const PrecisionTree tree(truth, {{{0, 0, 0}, -0.5}}, 2);
    const auto first = tree.spatial.nodes.front().field.first_child;
    const auto points = boundary_points(Box{}, 4);
    // A single unsplit octant anywhere must disable the two-level shortcut.
    // The final iteration splits all eight and exercises the shortcut itself.
    for (unsigned leaf = 0; leaf <= 8; ++leaf) {
        PrecisionAllocation a;
        a.choice.assign(tree.nodes.size(), Encoding::q8);
        a.choice[0] = Encoding::branch;
        for (unsigned oct = 0; oct < 8; ++oct) {
            if (oct != leaf) {
                a.choice[first + oct] = Encoding::branch;
            }
        }
        a.branches = leaf == 8 ? 9 : 8;
        a.bytes = sizeof(PackedField) + 4 * a.branches + 20 * (1 + 7 * a.branches);
        const PackedField field(tree, a);
        check(field.bytes() == a.bytes && field.payload_bytes() == a.bytes - sizeof(PackedField),
              "Prefix changed retained size");
        for (const auto& point : points) {
            check(same_bits(field.query(point), scalar_query_ref(tree, a, point)),
                  "Prefix split-plane query");
        }
        for (unsigned oct = 0; oct < 8; ++oct) {
            const auto p = Box{}.child(oct).point({0.5, 0.5, 0.5});
            check(same_bits(field.query(p), scalar_query_ref(tree, a, p)), "Prefix octant query");
        }
        rejects([&] { field.query({std::nextafter(1., 2.), 0, 0}); });
        rejects([&] { field.query({0, -std::numeric_limits<double>::infinity(), 0}); });
        rejects([&] { field.query({0, 0, std::numeric_limits<double>::quiet_NaN()}); });
    }
}

void packed_kernels_and_batches() {
    auto oracle = analytic_oracle("torus", 0.04);
    const Distance truth = [&](Vec3 p) { return oracle->distance(p); };
    const auto fit = sample_queries(*oracle, 2048, 314, 0.5, 0.02);
    std::vector<Vec3> points;
    for (const auto& s : sample_queries(*oracle, 1200, 99, 0.5, 0.02)) {
        points.push_back(s.point);
    }
    const double tiny = std::numeric_limits<double>::denorm_min();
    points.insert(points.begin(), {{-tiny, tiny, -0.0},
                                   {-0.0, -tiny, tiny},
                                   {1, 1, 1},
                                   {-1, -1, -1},
                                   {std::nextafter(0.5, 0.0), std::nextafter(-0.5, -1.0), 1}});
    for (const auto& p : boundary_points(Box{}, 64)) {
        points.push_back(p);
    }
    // Repeated points exercise the shared-leaf path.
    points.insert(points.end(), 9, Vec3{0.93, 0.91, 0.97});
    const PrecisionTree tree(truth, fit, 5, Box{}, CornerEvaluation::deduplicated);
    for (auto mode : {Encoding::f32, Encoding::q16, Encoding::q8, Encoding::branch}) {
        const PrecisionDP dp(tree, 16384, mode);
        for (auto cap : {100u, 2048u, 16384u}) {
            check_kernels(tree, dp.allocate(cap), points);
        }
    }

    const Box custom{{-0.3, 0.1, -0.7}, {1.9, 2.3, 0.8}};
    const auto custom_points = boundary_points(custom, 200);
    Samples custom_fit;
    for (const auto& p : custom_points) {
        custom_fit.push_back({p, truth(p)});
    }
    const PrecisionTree custom_tree(truth, custom_fit, 3, custom, CornerEvaluation::deduplicated);
    for (auto mode : {Encoding::f32, Encoding::q16, Encoding::q8, Encoding::branch}) {
        check_kernels(custom_tree, PrecisionDP(custom_tree, 4096, mode).allocate(4096),
                      custom_points);
    }

    // Split one path beyond the ten levels covered by the integer cell index.
    for (const Vec3 target : {Vec3{0.3, -0.7, 0.1}, Vec3{1, 1, 1}, Vec3{-tiny, 0, -1}}) {
        for (unsigned depth : {4u, 5u, 9u, 10u, 11u, 16u}) {
            PrecisionTree deep(truth, fit, 0);
            PrecisionAllocation a;
            a.choice = {Encoding::q8};
            Box box;
            std::size_t v = 0;
            std::vector<Vec3> near{target, {0.9, 0.9, -0.9}};
            for (unsigned level = 0; level < depth; ++level) {
                const auto first = deep.nodes.size();
                deep.spatial.nodes[v].field.first_child = static_cast<std::uint32_t>(first);
                a.choice[v] = Encoding::branch;
                deep.spatial.nodes.resize(first + 8);
                deep.nodes.resize(first + 8);
                for (unsigned c = 0; c < 8; ++c) {
                    const auto e = static_cast<Encoding>(1 + (c + level) % 3);
                    a.choice.push_back(e);
                    Corners corners{};
                    for (unsigned i = 0; i < 8; ++i) {
                        corners[i] = static_cast<float>(truth(box.child(c).corner(i)));
                    }
                    deep.nodes[first + c].corners[unsigned(e) - 1] = encode_corners(corners, e);
                    near.push_back(box.child(c).point({0.3, 0.6, 0.8}));
                    near.push_back(box.child(c).corner(c));
                }
                v = first + box.descend(target);
            }
            a.bytes = sizeof(PackedField) + 4;
            for (std::size_t i = 0; i < a.choice.size(); ++i) {
                a.bytes += a.choice[i] == Encoding::branch
                               ? 32
                               : deep.nodes[i].corners[unsigned(a.choice[i]) - 1].payload_bytes();
            }
            check_kernels(deep, a, near);
        }
    }
}

void deduplicated_precision_tree() {
    auto oracle = analytic_oracle("torus", 0.04);
    const auto fit = sample_queries(*oracle, 2048, 55, 0.5, 0.02);
    std::size_t legacy_phys = 0, dedup_phys = 0;
    const PrecisionTree legacy(
        [&](Vec3 p) {
            ++legacy_phys;
            return oracle->distance(p);
        },
        fit, 5, Box{}, CornerEvaluation::legacy);
    PrecisionTree dedup(
        [&](Vec3 p) {
            ++dedup_phys;
            return oracle->distance(p);
        },
        fit, 5, Box{}, CornerEvaluation::deduplicated);
    check(legacy.nodes.size() == 37449 && dedup.nodes.size() == 37449, "Depth-5 node count");
    check(legacy_phys == 299592 && legacy.spatial.oracle_calls == 299592 &&
              legacy.spatial.physical_oracle_calls == 299592,
          "Depth-5 legacy counters");
    check(dedup_phys == 35937 && dedup.spatial.oracle_calls == 299592 &&
              dedup.spatial.physical_oracle_calls == 35937,
          "Depth-5 deduplicated counters");
    for (auto mode : {Encoding::f32, Encoding::q16, Encoding::q8, Encoding::branch}) {
        const auto a_leg = PrecisionDP(legacy, 16384, mode).allocate(16384);
        const auto a_ded = PrecisionDP(dedup, 16384, mode).allocate(16384);
        const PackedField f_leg(legacy, a_leg), f_ded(dedup, a_ded);
        check(f_leg.bytes() == f_ded.bytes() && f_leg.payload_bytes() == f_ded.payload_bytes(),
              "Deduplicated packed bytes mismatch");
        check(std::equal(f_leg.data(), f_leg.data() + f_leg.payload_bytes(), f_ded.data()),
              "Deduplicated packed payload differs from legacy");
    }
    const auto refined = dedup.refine_depth_six(
        [&](Vec3 p) {
            ++dedup_phys;
            return oracle->distance(p);
        },
        fit, 8);
    check(refined.size() == 8 && dedup.spatial.oracle_calls == 299592 + 8 * 64 &&
              dedup.spatial.physical_oracle_calls == 35937 + 8 * 64 &&
              dedup_phys == dedup.spatial.physical_oracle_calls,
          "Refinement counters after deduplicated depth-5 build");
}
} // namespace

int main() {
    try {
        codecs();
        exhaustive();
        real_tree();
        malformed_allocations();
        full_fields();
        selective_refinement();
        topology();
        packed_query_exactness_and_edge_cases();
        packed_prefix_boundaries();
        sparse_precision();
        packed_kernels_and_batches();
        deduplicated_precision_tree();
        std::cout << checks << " precision/surface checks passed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
