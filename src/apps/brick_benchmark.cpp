// Brick leaves against a plain grid and the sparse Gauss tree at equal bytes.
// See docs/brick-plan.md. Fields are built on worker threads; timing runs alone.
#include "brick_grid.hpp"
#include "brick_measure.hpp"
#include "sdf/brick.hpp"
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace brick {
constexpr std::array<std::size_t, 6> caps{4, 8, 16, 32, 64, 128};
constexpr std::size_t gauss_pool = 32768, brick_pool = 131072, probes = 32768;
constexpr std::uint64_t final_seed = 7204519, trial_seed = 118201, fit_seed = 912711;

struct Fields {
    std::shared_ptr<PackedGrid> grid;
    std::shared_ptr<PackedField> gauss;
    std::shared_ptr<BrickField> bricks;
};

struct Result {
    std::string cells, control;
    std::array<Fields, caps.size()> fields;
    std::shared_ptr<Reference> reference;
};

double seconds() {
    using clock = std::chrono::steady_clock;
    return std::chrono::duration<double>(clock::now().time_since_epoch()).count();
}

Result evaluate(const Solid& solid, int index) {
    Result result;
    std::ostringstream cells, control;
    cells << std::setprecision(10);
    control << std::setprecision(10);
    const Sampler sampler(solid);
    const auto& truth = solid.distance;
    const auto small = sample_queries(sampler, gauss_pool, fit_seed + index, .5, .02);
    const auto large = sample_queries(sampler, brick_pool, fit_seed + index, .5, .02);
    result.reference = std::make_shared<Reference>(solid, sampler, probes, fit_seed + 10000 + index,
                                                   fit_seed + 20000 + index);
    const auto& volume = result.reference->volume;
    const auto& mesh = result.reference->mesh;
    const auto& rays = result.reference->rays;
    const auto hits =
        std::count_if(rays.depths.begin(), rays.depths.end(), [](double t) { return t >= 0; });
    const auto inside = std::count_if(solid.centres.begin(), solid.centres.end(),
                                      [&](Vec3 p) { return truth(p) < 0; });
    double steepest = 0;
    for (std::size_t i = 1; i < volume.size(); ++i) {
        const auto &a = volume[i - 1], &b = volume[i];
        steepest = std::max(steepest, std::abs(a.distance - b.distance) / norm(a.point - b.point));
    }
    control << solid.name << ',' << solid.centres.size() << ',' << inside << ',' << hits << ','
            << rays.exhausted << ',' << solid.expected.components << ',' << solid.expected.chi;
    mesh.write(control);
    control << ',' << steepest << ',';

    const auto report = [&](std::size_t kib, const char* method, std::size_t bytes,
                            const std::string& layout, const Distance& f) {
        if (bytes > kib * 1024) {
            throw std::logic_error("Cap exceeded");
        }
        cells << solid.name << ',' << kib << ',' << method << ',' << bytes << ',' << layout;
        result.reference->measure(cells, f);
        cells << '\n';
    };

    for (std::size_t i = 0; i < caps.size(); ++i) {
        const auto cap = caps[i] * 1024;
        auto& kept = result.fields[i];
        kept.grid = std::make_shared<PackedGrid>(plain_grid(truth, PackedGrid::largest(cap, 8)));
        report(caps[i], "grid_q8", kept.grid->bytes(), std::to_string(kept.grid->side()),
               [&](Vec3 p) { return kept.grid->query(p); });
        // Controls: the same least-squares fit as the bricks on one uniform
        // grid, at eight bits and at the bit depth with the lowest fitting loss.
        std::shared_ptr<PackedGrid> best;
        double best_loss = 0;
        for (unsigned bits = 8; bits >= 2; --bits) {
            const auto side = PackedGrid::largest(cap, bits);
            const PackedGrid grid(fit_brick_samples(truth, {}, side - 1), side, bits);
            if (bits == 8) {
                report(caps[i], "fitted_grid_q8", grid.bytes(), std::to_string(side),
                       [&](Vec3 p) { return grid.query(p); });
            }
            double loss = 0;
            for (const auto& s : large) {
                const double e = grid.query(s.point) - s.distance;
                loss += e * e;
            }
            if (!best || loss < best_loss) {
                best = std::make_shared<PackedGrid>(grid);
                best_loss = loss;
            }
        }
        report(caps[i], "fitted_grid_best_bits", best->bytes(),
               std::to_string(best->side()) + "@" + std::to_string(best->bits()),
               [&](Vec3 p) { return best->query(p); });
    }
    for (const bool same_pool : {false, true}) {
        const double start = seconds();
        const auto tree =
            PrecisionTree::sparse(truth, same_pool ? large : small, 8, 4096, LeafFit::gauss);
        const PrecisionDP dp(tree, caps.back() * 1024 + sizeof(PackedField), Encoding::q8);
        if (!same_pool) {
            control << seconds() - start << ',';
        }
        for (std::size_t i = 0; i < caps.size(); ++i) {
            const auto plan = dp.allocate(caps[i] * 1024 + sizeof(PackedField));
            const auto field = std::make_shared<PackedField>(tree, plan);
            report(caps[i], same_pool ? "gauss_q8_same_pool" : "gauss_q8", field->payload_bytes(),
                   std::to_string(plan.leaves[2]), [&](Vec3 p) { return field->query(p); });
            if (!same_pool) {
                result.fields[i].gauss = field;
            }
        }
    }
    const double start = seconds();
    const BrickTree tree(truth, large);
    control << seconds() - start << ',';
    double solving = 0, gap = 0;
    for (std::size_t i = 0; i < caps.size(); ++i) {
        const double begin = seconds();
        const auto plan = brick_allocate(tree, caps[i] * 1024);
        solving += seconds() - begin;
        gap = std::max(gap, plan.loss / plan.lower_bound - 1);
        // Query the decoded payload, not the object that wrote it.
        const auto field =
            std::make_shared<BrickField>(BrickField(truth, tree, plan).payload(), tree.domain);
        std::size_t values = 0;
        const auto leaves = field->leaves();
        for (const auto& leaf : leaves) {
            const std::size_t n = leaf.second.cells + 1;
            values += leaf.second.cells ? n * n * n : 0;
        }
        report(caps[i], "brick", field->payload_bytes(),
               std::to_string(leaves.size()) + "/" + std::to_string(values),
               [&](Vec3 p) { return field->query(p); });
        result.fields[i].bricks = field;
    }
    control << solving << ',' << gap << '\n';
    result.cells = cells.str();
    result.control = control.str();
    return result;
}

void time_pairs(std::ostream& out, const std::string& name, const Result& r) {
    for (std::size_t i = 0; i < caps.size(); i += 2) {
        const auto& f = r.fields[i];
        for (const auto& [kind, points] :
             {std::pair{"volume", &r.reference->volume}, {"near", &r.reference->near}}) {
            const auto brick = [&](Vec3 p) { return f.bricks->query(p); };
            const auto against = [&, kind = kind, points = points](const char* rival,
                                                                   const auto& other) {
                out << name << ',' << caps[i] << ',' << kind << ',' << rival << ',';
                time_pair(out, brick, other, *points);
            };
            against("grid_q8", [&](Vec3 p) { return f.grid->query(p); });
            against("gauss_q8", [&](Vec3 p) { return f.gauss->query(p); });
        }
    }
}

// The shape generator alone: no field is built or compared.
void controls(std::uint64_t seed) {
    for (int i = 0; i < fresh_count; ++i) {
        const auto s = fresh(i, seed);
        const auto mesh = fair::extract(s.distance);
        const auto inside = std::count_if(s.centres.begin(), s.centres.end(),
                                          [&](Vec3 p) { return s.distance(p) < 0; });
        std::cout << s.name << " kept " << inside << '/' << s.centres.size() << " mesh "
                  << mesh.components << ' ' << mesh.chi << " expected " << s.expected.components
                  << ' ' << s.expected.chi << " bad edges " << mesh.boundary + mesh.nonmanifold
                  << " boundary clearance " << boundary_clearance(s.distance) << '\n';
    }
}

void run(bool final, const std::filesystem::path& folder, unsigned workers) {
    std::vector<Solid> solids;
    for (int i = 0; i < (final ? fresh_count : 6); ++i) {
        solids.push_back(final ? fresh(i, final_seed) : development(i));
    }
    std::vector<Result> results(solids.size());
    share(solids.size(), workers, [&](std::size_t i) { results[i] = evaluate(solids[i], int(i)); });
    std::filesystem::create_directories(folder);
    std::ofstream cells(folder / "cells.csv"), control(folder / "controls.csv"),
        timing(folder / "timing.csv");
    cells << "shape,kib,method,bytes,layout" << measure_header << '\n';
    control << "shape,centres,inside,hits,exhausted,expected_components,expected_chi,components,"
               "chi,boundary,nonmanifold,steepest,gauss_build_s,brick_tree_s,brick_solve_s,"
               "worst_gap\n";
    timing << "shape,kib,points,rival,brick_ns,rival_ns,ratio,ratio_p10,ratio_p90\n";
    for (std::size_t i = 0; i < solids.size(); ++i) {
        cells << results[i].cells;
        control << results[i].control;
        time_pairs(timing, solids[i].name, results[i]);
    }
    for (auto* file : {&cells, &control, &timing}) {
        file->close();
        if (!*file) {
            throw std::runtime_error("Cannot write results");
        }
    }
}
} // namespace brick

int main(int argc, char** argv) {
    try {
        const std::string mode = argc > 1 ? argv[1] : "";
        if (mode == "shapes" && argc == 2) {
            brick::controls(brick::trial_seed);
        } else if ((mode == "dev" || mode == "final") && argc == 3) {
            brick::run(mode == "final", argv[2], 4);
        } else {
            throw std::invalid_argument("Usage: sdf_brick_bench shapes | dev DIR | final DIR");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
