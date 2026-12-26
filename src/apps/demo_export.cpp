// Export the z = 0 restriction of native trilinear fields for the offline viewer.
#include "sdf/metrics.hpp"
#include "sdf/precision.hpp"
#include <iomanip>
#include <iostream>
#include <type_traits>
#include <utility>

namespace {
using namespace sdf;

constexpr std::array<std::size_t, 4> budgets{8192, 16384, 32768, 65536};

struct Experiment {
    std::string shape;
    std::unique_ptr<Oracle> oracle = analytic_oracle(shape, 0.04);
    Distance reference = [this](Vec3 p) { return oracle->distance(p); };
    Samples fit = sample_queries(*oracle, 8192, 0, 0.5, 0.02);
    Samples volume = sample_queries(*oracle, 8192, 10000, 0, 0.02);
    Samples near = sample_queries(*oracle, 8192, 20000, 1, 0.02);
    Samples probes = feature_probes(*oracle, shape, 0.04);

    explicit Experiment(std::string name) : shape(std::move(name)) {}
};

// Store the four one-sided corner values. A query exactly on an upper face
// could read the neighbour, so extrapolate from the midpoint within this cell.
void cell(const Distance& query, int x, int y, int divisions) {
    auto sample = [&](double u, double v) {
        return query({2 * (x + u) / divisions - 1, 2 * (y + v) / divisions - 1, 0});
    };
    const double a = sample(0, 0), b = 2 * sample(0.5, 0) - a, c = 2 * sample(0, 0.5) - a;
    const double d = 4 * sample(0.5, 0.5) - a - b - c;
    const double check = (3 * a + 9 * b + c + 3 * d) / 16;
    if (std::abs(check - sample(0.75, 0.25)) > 1e-12) {
        throw std::runtime_error("Slice disagrees with field");
    }
    std::cout << '[' << x << ',' << y << ',' << divisions << ',' << a << ',' << b << ',' << c << ','
              << d << ']';
}

void packed_leaves(const PrecisionTree& tree, const PrecisionAllocation& plan, std::size_t index,
                   Box box, std::vector<Box>& leaves) {
    if (box.lo.z > 0 || box.hi.z <= 0) {
        return;
    }
    if (plan.choice[index] != Encoding::branch) {
        leaves.push_back(box);
        return;
    }
    const auto first = tree.spatial.nodes[index].field.first_child;
    for (unsigned i = 0; i < 8; ++i) {
        packed_leaves(tree, plan, first + i, box.child(i), leaves);
    }
}

template <class Field>
void write_field(const Experiment& e, const Field& field, std::size_t cap, const char* method,
                 const char* precision, const std::vector<Box>& leaves = {}) {
    const Distance query = [&](Vec3 p) { return field.query(p); };
    const auto volume = evaluate(query, e.volume);
    const auto near = evaluate(query, e.near);
    const auto probes = evaluate(query, e.probes);
    const bool ring = e.shape == "torus";
    const auto count = ring ? probes.inside_count : probes.outside_count;
    const auto recall = ring ? probes.inside_recall : probes.outside_recall;
    const auto correct = std::lround(count * recall);

    std::cout << "{\"shape\":\"" << e.shape << "\",\"budget\":" << cap << ",\"method\":\"" << method
              << "\",\"precision\":\"" << precision << "\",\n\"bytes\":" << field.bytes()
              << ",\"volume\":" << volume.mae << ",\"near\":" << near.mae
              << ",\"tail\":" << volume.cvar99 << ",\n\"correct\":" << correct
              << ",\"count\":" << count << ",\"cells\":[\n";
    if constexpr (std::is_same_v<Field, UniformGrid>) {
        const int n = static_cast<int>(field.resolution()) - 1;
        for (int y = 0; y < n; ++y) {
            for (int x = 0; x < n; ++x) {
                if (x || y) {
                    std::cout << ",\n";
                }
                cell(query, x, y, n);
            }
        }
    } else {
        bool first = true;
        for (const auto& box : leaves) {
            if (box.lo.z <= 0 && box.hi.z > 0) {
                if (!first) {
                    std::cout << ",\n";
                }
                first = false;
                const int n = static_cast<int>(2 / (box.hi.x - box.lo.x));
                cell(query, int((box.lo.x + 1) * n / 2), int((box.lo.y + 1) * n / 2), n);
            }
        }
    }
    std::cout << "\n]}";
}

void export_shape(const Experiment& e) {
    for (const auto cap : budgets) {
        if (cap != budgets.front()) {
            std::cout << ",\n";
        }
        write_field(e, UniformGrid(e.reference, cap), cap, "uniform", "f32");
        for (double penalty : {0.0, 0.0025}) {
            const AdaptiveField field(e.reference, e.fit, cap, {10, penalty});
            std::cout << ",\n";
            write_field(e, field, cap, penalty ? "adaptive_risk" : "adaptive_mse", "f32",
                        field.leaves());
        }
    }
    const PrecisionTree tree(e.reference, e.fit, 5, Box{}, CornerEvaluation::deduplicated);
    for (auto encoding : {Encoding::f32, Encoding::q16, Encoding::q8}) {
        const PrecisionDP solver(tree, budgets.back(), encoding);
        for (auto cap : budgets) {
            const auto plan = solver.allocate(cap);
            std::vector<Box> leaves;
            packed_leaves(tree, plan, 0, {}, leaves);
            std::cout << ",\n";
            const char* name = encoding == Encoding::f32   ? "f32"
                               : encoding == Encoding::q16 ? "q16"
                                                           : "q8";
            write_field(e, PackedField(tree, plan), cap, "packed", name, leaves);
        }
    }
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--toolchain") {
        std::cout << SDF_TOOLCHAIN << '\n';
        return 0;
    }
    if (argc != 1) {
        return 1;
    }
    std::cout << std::setprecision(10) << "const fields = [\n";
    export_shape(Experiment("torus"));
    std::cout << ",\n";
    export_shape(Experiment("double_sphere"));
    std::cout << "\n];\n";
    return std::cout.flush() ? 0 : 1;
}
