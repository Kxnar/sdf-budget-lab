// Fixed-lattice reconstruction from a byte-capped field and optional sign patch.
#include "sdf/brick_topology.hpp"
#include "live_scene.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace {
using namespace live;
using Clock = std::chrono::steady_clock;
using Bytes = std::vector<unsigned char>;
constexpr unsigned cells = 128;
constexpr std::array<const char*, mesh_id> names{"knot", "gear",   "orbits",
                                                 "cube", "spring", "ring"};
constexpr std::array<const char*, 6> methods{"plain", "fine",  "reduced",
                                             "all",   "refit", "topology"};
constexpr auto count = methods.size();

template <class F> auto timed(double& ms, F f) {
    const auto start = Clock::now();
    auto result = f();
    ms += std::chrono::duration<double, std::milli>(Clock::now() - start).count();
    return result;
}

std::string signature(const SurfaceTopology& t) {
    std::ostringstream s;
    for (auto chi : t.component_euler) {
        if (s.tellp() > 0) {
            s << '|';
        }
        s << chi;
    }
    return s.str();
}

SurfaceTopology reference(const Distance& source, unsigned resolution) {
    const auto mesh = extract_surface_slices(
        [&](unsigned z, double* out) {
            for (unsigned y = 0; y <= resolution; ++y) {
                for (unsigned x = 0; x <= resolution; ++x) {
                    *out++ = source(Box{}.point(
                        {double(x) / resolution, double(y) / resolution, double(z) / resolution}));
                }
            }
        },
        resolution);
    return surface_topology(mesh);
}

struct Errors {
    double mean{}, maximum{}, angle{}, probe_mean{}, probe_max{};
    unsigned undefined{}, opposed{};

    Errors(const BrickSurface& result, const Distance& source, const std::vector<Vec3>& probes) {
        const auto& mesh = result.mesh;
        std::vector<double> angles;
        for (std::size_t i = 0; i < mesh.vertices.size(); ++i) {
            const auto p = mesh.vertices[i];
            const auto e = std::abs(source(p));
            mean += e;
            maximum = std::max(maximum, e);
            Vec3 g;
            for (int k = 0; k < 3; ++k) {
                Vec3 h;
                h[k] = 0x1p-20;
                g[k] = (source(p + h) - source(p - h)) * 0x1p19;
            }
            const auto normal = result.normals.at(i);
            if (!norm(g) || !norm(normal)) {
                ++undefined;
            } else {
                angles.push_back(std::atan2(norm(cross(g, normal)), dot(g, normal)) * 180 /
                                 std::acos(-1.));
            }
        }
        mean /= mesh.vertices.size();
        std::sort(angles.begin(), angles.end());
        angle = (angles.at(angles.size() / 2) + angles.at((angles.size() - 1) / 2)) * .5;

        // Reverse direction: nearest triangle to independently sampled source points.
        std::vector<Primitive> faces;
        faces.reserve(mesh.triangles.size());
        for (auto t : mesh.triangles) {
            const Primitive f{mesh.vertices[t[0]], mesh.vertices[t[1]], mesh.vertices[t[2]]};
            const auto n = cross(f.b - f.a, f.c - f.a);
            if (!norm(n)) {
                throw std::runtime_error("Degenerate output triangle");
            }
            opposed +=
                dot(n, result.normals[t[0]] + result.normals[t[1]] + result.normals[t[2]]) < 0;
            faces.push_back(f);
        }
        const Geometry nearest(std::move(faces), 0);
        for (auto p : probes) {
            const auto d = std::abs(nearest(p));
            probe_mean += d;
            probe_max = std::max(probe_max, d);
        }
        probe_mean /= probes.size();
    }
};

struct Input {
    const BrickReader& reader;
    unsigned resolution, reserve;
    const Bytes& patch;
    double allocate_ms, patch_ms;

    BrickSurface extract() const {
        if (patch.empty()) {
            return extract_brick_surface(reader, resolution);
        }
        return extract_brick_surface(reader, BrickSignPatch(patch));
    }
};

struct Study {
    unsigned id;
    const Shape& object;
    const BrickSignTarget& target;
    double fit_ms, sample_ms;
    SurfaceTopology coarse, fine;
    std::vector<Vec3> probes;

    void run(Codec& codec, unsigned kib, bool reverse) const {
        const unsigned cap = kib * 1024;
        double full_ms = 0, all_ms = 0;
        const auto allocate = [&](unsigned reserve, double& ms) {
            return timed(ms, [&] { return BrickField(codec.allocate(cap - reserve).payload()); });
        };
        const BrickReader full(allocate(0, full_ms));

        struct Fit {
            BrickReader reader;
            unsigned reserve;
            Bytes patch;
            double allocation, encoding;
        };

        const auto fit = [&](SignPolicy policy) {
            double allocation = 0, encoding = 0;
            for (unsigned reserve = 64;; reserve *= 2) {
                auto field = allocate(reserve, allocation);
                auto patch = timed(encoding, [&] { return target.encode(field, policy); });
                // Still record over-budget results at the stopping point.
                if (field.payload_bytes() + patch.size() <= cap || reserve >= cap / 2) {
                    return Fit{BrickReader(std::move(field)), reserve, std::move(patch), allocation,
                               encoding};
                }
            }
        };
        const auto sparse = fit(SignPolicy::Topology);
        const auto dense = fit(SignPolicy::All);
        const auto all =
            timed(all_ms, [&] { return target.encode(sparse.reader.field(), SignPolicy::All); });
        const Bytes none;
        const std::array<Input, count> inputs{{
            {full, cells, 0, none, full_ms, 0},
            {full, cells * 2, 0, none, full_ms, 0},
            {sparse.reader, cells, sparse.reserve, none, sparse.allocation, 0},
            {sparse.reader, cells, sparse.reserve, all, sparse.allocation, all_ms},
            {dense.reader, cells, dense.reserve, dense.patch, dense.allocation, dense.encoding},
            {sparse.reader, cells, sparse.reserve, sparse.patch, sparse.allocation,
             sparse.encoding},
        }};

        std::array<std::string, count> rows;
        std::array<std::size_t, count> sizes{};
        for (unsigned m = 0; m < inputs.size(); ++m) {
            const auto& in = inputs[m];
            const auto mesh = in.extract();
            const auto topo = surface_topology(mesh.mesh);
            const auto& ref = in.resolution == cells ? coarse : fine;
            const Errors e(mesh, object.distance, probes);
            sizes[m] = mesh.mesh.vertices.size();
            std::ostringstream row;
            row << std::setprecision(12) << names[id] << ',' << kib << ',' << methods[m] << ','
                << in.resolution << ',' << in.reader.field().payload_bytes() << ',' << in.reserve
                << ',' << in.patch.size() << ','
                << (in.patch.empty() ? 0 : BrickSignPatch(in.patch).flips().size()) << ','
                << sizes[m] << ',' << mesh.mesh.triangles.size() << ',' << topo.closed_manifold()
                << ',' << signature(topo) << ',' << ref.closed_manifold() << ',' << signature(ref)
                << ',' << e.mean << ',' << e.maximum << ',' << e.angle << ',' << e.undefined << ','
                << e.opposed << ',' << e.probe_mean << ',' << e.probe_max << ',' << fit_ms << ','
                << sample_ms << ',' << in.allocate_ms << ',' << in.patch_ms;
            rows[m] = row.str();
        }
        // After the untimed checks, each method occupies every position
        // once, and each ordered pair occurs once as immediate neighbours.
        constexpr std::array<unsigned, count> order{0, 1, 5, 2, 4, 3};
        std::array<std::array<double, count>, count> times{};
        for (unsigned r = 0; r < count; ++r) {
            for (unsigned j = 0; j < count; ++j) {
                const auto m = (r + order[reverse ? count - 1 - j : j]) % count;
                const auto result = timed(times[m][r], [&] { return inputs[m].extract(); });
                if (result.normals.size() != sizes[m] || result.mesh.vertices.size() != sizes[m]) {
                    throw std::runtime_error("Output size changed during timing");
                }
            }
        }
        for (unsigned m = 0; m < count; ++m) {
            std::cout << rows[m];
            for (auto ms : times[m]) {
                std::cout << ',' << ms;
            }
            std::cout << '\n';
        }
        std::cout.flush();
    }
};
} // namespace

int main(int argc, char** argv) {
    try {
        const bool reverse = argc == 2 && std::string(argv[1]) == "--reverse";
        const bool smoke = argc == 2 && std::string(argv[1]) == "--smoke";
        if (argc != 1 && !reverse && !smoke) {
            throw std::invalid_argument("Usage: sdf_brick_topology [--reverse|--smoke]");
        }
        std::cout
            << "shape,kib,method,cells,bytes,reserve,patch_bytes,flips,vertices,triangles,"
               "closed,chi,ref_closed,ref_chi,mean_distance,max_distance,median_deg,undefined,"
               "opposed,probe_mean,probe_max,fit_ms,sample_ms,allocate_ms,patch_ms,"
               "ms0,ms1,ms2,ms3,ms4,ms5\n"
            << std::setprecision(12);
        std::array<unsigned, mesh_id> ids{0, 1, 2, 3, 4, 5};
        std::array<unsigned, 3> caps{8, 32, 128};
        if (reverse || smoke) {
            std::reverse(ids.begin(), ids.end());
            std::reverse(caps.begin(), caps.end());
        }
        for (auto id : ids) {
            const auto object = shape(id);
            double fit_ms = 0, sample_ms = 0;
            auto codec = timed(fit_ms, [&] {
                return Codec(
                    object.distance, training_for(object, id), [](double) {}, smallest_budget,
                    largest_budget);
            });
            const auto target =
                timed(sample_ms, [&] { return BrickSignTarget(object.distance, cells); });
            Study study{id,
                        object,
                        target,
                        fit_ms,
                        sample_ms,
                        reference(object.distance, cells),
                        reference(object.distance, 2 * cells),
                        {}};
            std::mt19937_64 rng(570281 + id);
            for (unsigned i = 0; i < probe_count; ++i) {
                study.probes.push_back(object.surface(rng));
            }
            for (auto kib : caps) {
                study.run(codec, kib, reverse);
                if (smoke) {
                    return 0;
                }
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
