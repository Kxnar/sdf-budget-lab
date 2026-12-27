// Bricks read with blending across leaf faces, against version one of the
// bricks and two q8 grids at equal byte limits. See docs/brick-continuous-plan.md.
#include "brick_grid.hpp"
#include "brick_measure.hpp"
#include "brick_panel.hpp"
#include "sdf/brick_solver.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace brick {
namespace {
constexpr std::array<std::size_t, 6> caps{4, 8, 16, 32, 64, 128};
constexpr std::size_t pool = 131072, probes = 32768;
constexpr std::uint64_t panel_seed = 50318827, trial_seed = 118202, used_seed = 7204519;

// Seeds of the fitting points, then of the volume and near-surface probes.
struct Case {
    std::string group;
    Solid solid;
    std::uint64_t seed;
};

std::vector<Case> cases(bool final) {
    std::vector<Case> result;
    for (int i = 0; final && i < panel_count; ++i) {
        const auto s = panel(i, panel_seed);
        result.push_back({s.sharp ? "sharp" : "smooth", s.solid, 640193u + unsigned(i)});
    }
    for (int i = 0; !final && i < 6 + fresh_count; ++i) {
        const int index = i < 6 ? i : i - 6;
        result.push_back({i < 6 ? "development" : "used",
                          i < 6 ? development(i) : fresh(index, used_seed),
                          912711u + unsigned(index)});
    }
    return result;
}

struct Fields {
    std::shared_ptr<PackedGrid> plain, fitted;
    std::shared_ptr<BrickField> bricks, blended;
};

struct Result {
    std::string cells, control;
    std::array<Fields, caps.size()> fields;
    std::shared_ptr<Reference> reference;
};

// How far a field steps at leaf faces where the surface passes within 0.02. The
// jump compares the two sides of the face. The step is the error in the change
// over 0.004, which also catches a fade too steep to look smooth.
struct Faces {
    fair::Summary jump, step;

    void write(std::ostream& out) {
        for (auto* s : {&jump, &step}) {
            auto& v = s->values;
            std::sort(v.begin(), v.end());
            const auto at = [&](double q) {
                return v.empty() ? 0. : v[std::size_t(q * double(v.size() - 1))];
            };
            out << ',' << at(.5) << ',' << at(.95) << ',' << at(1);
        }
    }
};

Faces faces(const Distance& f, const Distance& truth, const BrickField& bricks) {
    constexpr double half = .002;
    Faces result;
    std::mt19937_64 rng(1);
    for (const auto& leaf : bricks.leaves()) {
        for (int k = 0; k < 36; ++k) {
            Vec3 p = leaf.first.point({unit(rng), unit(rng), unit(rng)});
            const int axis = k % 3;
            p[axis] = k / 3 % 2 ? leaf.first.hi[axis] : leaf.first.lo[axis];
            if (std::abs(p[axis]) + half >= 1 || std::abs(truth(p)) > .02) {
                continue;
            }
            const auto change = [&](const Distance& g, double d) {
                Vec3 a = p, b = p;
                a[axis] -= d;
                b[axis] += d;
                return g(b) - g(a);
            };
            result.jump.add(change(f, fair::epsilon));
            result.step.add(change(f, half) - change(truth, half));
        }
    }
    return result;
}

Result evaluate(const Case& c) {
    Result result;
    std::ostringstream cells, control;
    cells << std::setprecision(10);
    control << std::setprecision(10);
    const auto& truth = c.solid.distance;
    const Sampler sampler(c.solid);
    result.reference =
        std::make_shared<Reference>(c.solid, sampler, probes, c.seed + 10000, c.seed + 20000);
    const auto& reference = *result.reference;
    const auto fit = sample_queries(sampler, pool, c.seed, .5, .02);
    const auto hits = std::count_if(reference.rays.depths.begin(), reference.rays.depths.end(),
                                    [](double t) { return t >= 0; });
    const auto inside = std::count_if(c.solid.centres.begin(), c.solid.centres.end(),
                                      [&](Vec3 p) { return truth(p) < 0; });
    control << c.solid.name << ',' << c.group << ',' << c.solid.centres.size() << ',' << inside
            << ',' << hits << ',' << reference.rays.exhausted << ',' << c.solid.expected.components
            << ',' << c.solid.expected.chi;
    reference.mesh.write(control);
    control << '\n';

    BrickSolver before(truth, fit);
    BrickOptions options;
    options.ordered_ties = true;
    BrickSolver after(truth, fit, options);
    for (std::size_t i = 0; i < caps.size(); ++i) {
        const auto cap = caps[i] * 1024;
        auto& kept = result.fields[i];
        const auto side = PackedGrid::largest(cap, 8);
        kept.plain = std::make_shared<PackedGrid>(plain_grid(truth, side));
        kept.fitted = std::make_shared<PackedGrid>(fit_brick_samples(truth, {}, side - 1), side, 8);
        // Query the decoded payloads, not the objects that wrote them.
        kept.bricks = std::make_shared<BrickField>(before.solve(cap).field.payload());
        kept.blended = std::make_shared<BrickField>(after.solve(cap).field.payload());
        const auto report = [&](const char* method, std::size_t bytes, const Distance& f,
                                const BrickField* bricks) {
            if (bytes > cap) {
                throw std::logic_error("Cap exceeded");
            }
            cells << c.solid.name << ',' << caps[i] << ',' << method << ',' << bytes;
            const auto mesh = reference.measure(cells, f);
            cells << ',' << std::max(0, mesh.components - reference.mesh.components);
            if (bricks) {
                faces(f, truth, *bricks).write(cells);
            } else {
                cells << ",,,,,,";
            }
            cells << '\n';
        };
        report(
            "blended", kept.blended->payload_bytes(),
            [&](Vec3 p) { return kept.blended->query_blended(p); }, kept.blended.get());
        report(
            "brick", kept.bricks->payload_bytes(), [&](Vec3 p) { return kept.bricks->query(p); },
            kept.bricks.get());
        report(
            "fitted_grid_q8", kept.fitted->bytes(), [&](Vec3 p) { return kept.fitted->query(p); },
            nullptr);
        report(
            "grid_q8", kept.plain->bytes(), [&](Vec3 p) { return kept.plain->query(p); }, nullptr);
    }
    result.cells = cells.str();
    result.control = control.str();
    return result;
}

void time_fields(std::ostream& out, const std::string& name, const Result& r) {
    for (std::size_t i = 1; i < caps.size(); i += 2) {
        const auto& f = r.fields[i];
        for (const auto& [kind, points] :
             {std::pair{"volume", &r.reference->volume}, {"near", &r.reference->near}}) {
            const auto ours = [&](Vec3 p) { return f.blended->query_blended(p); };
            out << name << ',' << caps[i] << ',' << kind << ",brick,";
            time_pair(out, ours, [&](Vec3 p) { return f.bricks->query(p); }, *points);
            out << name << ',' << caps[i] << ',' << kind << ",fitted_grid_q8,";
            time_pair(out, ours, [&](Vec3 p) { return f.fitted->query(p); }, *points);
        }
    }
}

// The shape generator alone: no field is built or compared.
void controls(std::uint64_t seed) {
    for (int i = 0; i < panel_count; ++i) {
        const auto s = panel(i, seed).solid;
        const auto mesh = fair::extract(s.distance);
        const auto inside = std::count_if(s.centres.begin(), s.centres.end(),
                                          [&](Vec3 p) { return s.distance(p) < 0; });
        const Sampler sampler(s);
        const auto points = sampler.band(20000, 1);
        double steepest = 0;
        for (const auto& p : points) {
            for (int k = 0; k < 3; ++k) {
                Vec3 q = p.point;
                q[k] += 1e-3;
                steepest = std::max(steepest, std::abs(s.distance(q) - p.distance) / 1e-3);
            }
        }
        const bool good = mesh.components == s.expected.components && mesh.chi == s.expected.chi &&
                          !mesh.boundary && !mesh.nonmanifold && steepest < 1 + 1e-9;
        std::cout << (good ? "ok   " : "BAD  ") << s.name << " kept " << inside << '/'
                  << s.centres.size() << " mesh " << mesh.components << ' ' << mesh.chi
                  << " expected " << s.expected.components << ' ' << s.expected.chi << " steepest "
                  << steepest << " boundary clearance " << boundary_clearance(s.distance) << '\n';
    }
}

void run(bool final, const std::filesystem::path& folder) {
    const auto all = cases(final);
    std::vector<Result> results(all.size());
    share(all.size(), 4, [&](std::size_t i) { results[i] = evaluate(all[i]); });
    std::filesystem::create_directories(folder);
    std::ofstream cells(folder / "cells.csv"), control(folder / "controls.csv");
    cells << "shape,kib,method,bytes" << measure_header
          << ",loose,jump_median,jump_p95,jump_max,step_median,step_p95,step_max\n";
    control << "shape,group,centres,inside,hits,exhausted,expected_components,expected_chi,"
               "components,chi,boundary,nonmanifold\n";
    for (const auto& r : results) {
        cells << r.cells;
        control << r.control;
    }
    for (auto* file : {&cells, &control}) {
        file->close();
        if (!*file) {
            throw std::runtime_error("Cannot write results");
        }
    }
    // Timing runs alone, after the workers have finished.
    std::ofstream timing(folder / "timing.csv");
    timing << "shape,kib,points,rival,blended_ns,rival_ns,ratio,ratio_p10,ratio_p90\n";
    for (std::size_t i = 0; i < results.size(); ++i) {
        time_fields(timing, all[i].solid.name, results[i]);
    }
    timing.close();
    if (!timing) {
        throw std::runtime_error("Cannot write timings");
    }
}
} // namespace
} // namespace brick

int main(int argc, char** argv) {
    try {
        const std::string mode = argc > 1 ? argv[1] : "";
        if (mode == "shapes" && argc <= 3) {
            brick::controls(brick::trial_seed + 100 * (argc == 3 ? std::stoul(argv[2]) % 100 : 0));
        } else if ((mode == "dev" || mode == "final") && argc == 3) {
            brick::run(mode == "final", argv[2]);
        } else {
            throw std::invalid_argument(
                "Usage: sdf_brick_continuity shapes [TRIAL] | dev DIR | final DIR");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
