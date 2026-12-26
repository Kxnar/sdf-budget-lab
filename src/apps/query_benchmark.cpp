// Build this worker against both libraries. The driver alternates requests over stdin.
#include "benchmark_io.hpp"
#include "sdf/compact_mesh.hpp"
#include "sdf/precision.hpp"
#include <algorithm>
#include <cstring>
#include <iostream>
#include <limits>
#include <type_traits>

namespace {
using namespace sdf;
using namespace sdf::bench;
namespace fs = std::filesystem;

template <class Field>
void serve(const Field& field, const Samples& samples, const fs::path& output_path) {
    std::vector<Vec3> points;
    points.reserve(samples.size());
    for (const auto& s : samples) {
        points.push_back(s.point);
    }
    std::vector<double> out(points.size());
    auto serial = [&] {
        for (std::size_t i = 0; i < points.size(); ++i) {
            out[i] = field.query(points[i]);
        }
    };
    serial();
    const auto expected = out;
    for (std::string mode; std::cin >> mode;) {
        auto measure = [&](auto run) {
            std::fill(out.begin(), out.end(), std::numeric_limits<double>::quiet_NaN());
            const auto start = Clock::now();
            run();
            const auto ns = seconds(start) * 1e9 / points.size();
            if (std::memcmp(out.data(), expected.data(), out.size() * sizeof(double))) {
                throw std::runtime_error("Prediction bits differ from serial");
            }
            binary(output_path, out);
            std::cout << std::setprecision(17) << ns << std::endl;
        };
        if (mode == "serial") {
            measure(serial);
            continue;
        }
        if (mode == "serial_samples") {
            measure([&] {
                for (std::size_t i = 0; i < samples.size(); ++i) {
                    out[i] = field.query(samples[i].point);
                }
            });
            continue;
        }
#ifdef SDF_QUERY_BATCH
        if constexpr (!std::is_same_v<Field, CompactMeshField>) {
            if (mode == "batch") {
                measure([&] { field.query_batch(points.data(), out.data(), points.size()); });
                continue;
            }
            if (mode == "samples") {
                measure([&] { field.query_batch(samples, out.data()); });
                continue;
            }
        }
#endif
        throw std::invalid_argument("Unsupported query mode");
    }
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 6) {
        return 1;
    }
    const fs::path dir = argv[1];
    const std::string shape = argv[2], method = argv[3];
    const auto cap = std::stoul(argv[4]);
    const auto queries = load_samples(dir / "queries.bin");
    if (queries.size() != 32768) {
        throw std::invalid_argument("Expected a cpu-v1 query file");
    }
    if (method == "compact") {
        serve(CompactMeshField(
                  read_triangle_obj((fs::path(argv[5]).parent_path() / "torus.obj").string()),
                  MeshCodec(cap)),
              queries, argv[5]);
    } else {
        const auto oracle = analytic_oracle(shape, 0.04);
        Distance reference = [&](Vec3 p) { return oracle->distance(p); };
        if (method == "grid") {
            serve(UniformGrid(reference, cap), queries, argv[5]);
        } else {
            if (method != "q8" && method != "f32") {
                throw std::invalid_argument("Unknown packed encoding");
            }
            const auto fit = load_samples(dir / "fit.bin");
            const PrecisionTree tree(reference, fit, 4, Box{}, CornerEvaluation::deduplicated);
            const PrecisionDP dp(tree, cap, method == "q8" ? Encoding::q8 : Encoding::f32);
            serve(PackedField(tree, dp.allocate(cap)), queries, argv[5]);
        }
    }
}
