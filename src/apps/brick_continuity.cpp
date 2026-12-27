// Bricks read with blending across leaf faces, against version one of the
// bricks and two q8 grids at equal byte limits. See docs/brick-continuous-plan.md.
#include "brick_grid.hpp"
#include "brick_measure.hpp"
#include "brick_panel.hpp"
#include "grid_refit.hpp"
#include "sdf/brick_reader.hpp"
#include "sdf/brick_solver.hpp"
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace brick {
namespace {
constexpr std::array<std::size_t, 6> caps{4, 8, 16, 32, 64, 128};
constexpr std::size_t pool = 131072, probes = 32768;
constexpr std::uint64_t panel_seed = 50318827, trial_seed = 118202, used_seed = 7204519;

const std::string cells_header =
    std::string("shape,kib,method,bytes") + measure_header +
    ",loose,jump_median,jump_p95,jump_max,step_median,step_p95,step_max\n";
constexpr const char* speed_header =
    "shape,kib,points,ours,rival,ours_ns,rival_ns,ratio,ratio_p10,ratio_p90\n";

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

// One line of cells.csv. The field must fit in the limit.
void report(std::ostream& out, const Case& c, const Reference& reference, std::size_t kib,
            const char* method, std::size_t bytes, const Distance& f, const BrickField* bricks) {
    if (bytes > 1024 * kib) {
        throw std::logic_error("Cap exceeded");
    }
    out << c.solid.name << ',' << kib << ',' << method << ',' << bytes;
    const auto mesh = reference.measure(out, f);
    out << ',' << std::max(0, mesh.components - reference.mesh.components);
    if (bricks) {
        faces(f, c.solid.distance, *bricks).write(out);
    } else {
        out << ",,,,,,";
    }
    out << '\n';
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
        const auto row = [&](const char* method, std::size_t bytes, const Distance& f,
                             const BrickField* bricks) {
            report(cells, c, reference, caps[i], method, bytes, f, bricks);
        };
        row(
            "blended", kept.blended->payload_bytes(),
            [&](Vec3 p) { return kept.blended->query_blended(p); }, kept.blended.get());
        row(
            "brick", kept.bricks->payload_bytes(), [&](Vec3 p) { return kept.bricks->query(p); },
            kept.bricks.get());
        row(
            "fitted_grid_q8", kept.fitted->bytes(), [&](Vec3 p) { return kept.fitted->query(p); },
            nullptr);
        row("grid_q8", kept.plain->bytes(), [&](Vec3 p) { return kept.plain->query(p); }, nullptr);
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

// The points of a mesher that skips empty space: blocks of 8^3 nodes of a 129^3
// grid with a node within 0.02 of the surface. Only the middle ones are kept.
Samples mesh_points(const Distance& truth) {
    constexpr int side = 129, block = 8;
    Samples result;
    for (int b = 0; b < 16 * 16 * 16; ++b) {
        const std::array<int, 3> at{b % 16 * block, b / 16 % 16 * block, b / 256 * block};
        Samples nodes;
        bool near = false;
        for (int i = 0; i < block * block * block; ++i) {
            const auto x = [&](int k, int step) { return 2. * (at[k] + step) / (side - 1) - 1; };
            const Vec3 p{x(0, i % block), x(1, i / block % block), x(2, i / (block * block))};
            nodes.push_back({p, truth(p)});
            near |= std::abs(nodes.back().distance) < .02;
        }
        if (near) {
            result.insert(result.end(), nodes.begin(), nodes.end());
        }
    }
    const std::size_t kept = std::min(probes, result.size()), from = (result.size() - kept) / 2;
    return {result.begin() + std::ptrdiff_t(from), result.begin() + std::ptrdiff_t(from + kept)};
}

struct Speed {
    std::array<std::pair<const char*, Samples>, 3> points;
    std::array<std::shared_ptr<BrickField>, caps.size()> bricks;
    std::array<std::shared_ptr<PackedGrid>, caps.size()> grids;
};

Speed prepare_speed(const Case& c) {
    const auto& truth = c.solid.distance;
    const Sampler sampler(c.solid);
    Speed result;
    result.points = {{{"volume", sample_queries(sampler, probes, c.seed + 10000, 0, .02)},
                      {"near", sampler.band(probes, c.seed + 20000)},
                      {"mesh", mesh_points(truth)}}};
    BrickOptions options;
    options.ordered_ties = true;
    BrickSolver solver(truth, sample_queries(sampler, pool, c.seed, .5, .02), options);
    for (std::size_t i = 1; i < caps.size(); i += 2) {
        const auto cap = caps[i] * 1024;
        const auto side = PackedGrid::largest(cap, 8);
        result.bricks[i] = std::make_shared<BrickField>(solver.solve(cap).field.payload());
        result.grids[i] =
            std::make_shared<PackedGrid>(fit_brick_samples(truth, {}, side - 1), side, 8);
    }
    return result;
}

double seconds_now() {
    using clock = std::chrono::steady_clock;
    return std::chrono::duration<double>(clock::now().time_since_epoch()).count();
}

// Times BrickReader against the plain decoder and the grid, one point at a time and
// in batches, after checking that it returns the same bits.
void time_reader(std::ostream& out, std::ostream& index, const std::string& name, const Speed& s) {
    for (std::size_t i = 1; i < caps.size(); i += 2) {
        const auto& bricks = *s.bricks[i];
        const auto& grid = *s.grids[i];
        std::vector<double> build;
        for (int k = 0; k < 15; ++k) {
            const double start = seconds_now();
            const BrickReader made(bricks);
            build.push_back(1e6 * (seconds_now() - start));
        }
        std::sort(build.begin(), build.end());
        const BrickReader reader(bricks);
        index << name << ',' << caps[i] << ',' << bricks.payload_bytes() << ','
              << reader.index_bytes() << ',' << build[build.size() / 2] << '\n';
        for (const auto& [kind, samples] : s.points) {
            std::vector<Vec3> points;
            for (const auto& sample : samples) {
                points.push_back(sample.point);
            }
            const std::size_t n = points.size();
            std::vector<double> values(n);
            const auto before = [&](Vec3 p) { return bricks.query_blended(p); };
            const auto after = [&](Vec3 p) { return reader.query_blended(p); };
            const auto first = [&](Vec3 p) { return bricks.query(p); };
            const auto rival = [&](Vec3 p) { return grid.query(p); };
            const auto batch = [&](const auto& field) {
                return [&] {
                    const double start = seconds_now();
                    if constexpr (std::is_same_v<std::decay_t<decltype(field)>, PackedGrid>) {
                        field.query(points.data(), values.data(), n);
                    } else {
                        field.query_blended(points.data(), values.data(), n);
                    }
                    return 1e9 * (seconds_now() - start) / double(n);
                };
            };
            const auto matches = [&](const auto& expected) {
                for (std::size_t k = 0; k < n; ++k) {
                    const double value = expected(points[k]);
                    if (std::memcmp(&value, &values[k], sizeof value) != 0) {
                        throw std::logic_error("Batch and single values differ");
                    }
                }
            };
            batch(grid)();
            matches(rival);
            batch(reader)();
            matches(before);
            matches(after);
            const auto row = [&](const char* ours, const char* theirs) -> std::ostream& {
                return out << name << ',' << caps[i] << ',' << kind << ',' << ours << ',' << theirs
                           << ',';
            };
            const auto alone = single(after, samples);
            const auto grid_alone = single(rival, samples);
            const auto plain = single(before, samples);
            time_rounds(row("blended", "grid"), plain, grid_alone);
            time_rounds(row("reader", "blended"), alone, plain);
            time_rounds(row("reader", "grid"), alone, grid_alone);
            time_rounds(row("reader", "brick"), alone, single(first, samples));
            time_rounds(row("reader_batch", "reader"), batch(reader), alone);
            time_rounds(row("reader_batch", "grid_batch"), batch(reader), batch(grid));
        }
    }
}

void speed(const std::filesystem::path& folder) {
    const auto all = cases(true);
    std::vector<Speed> ready(all.size());
    share(all.size(), 4, [&](std::size_t i) { ready[i] = prepare_speed(all[i]); });
    std::filesystem::create_directories(folder);
    std::ofstream rows(folder / "query.csv"), index(folder / "index.csv");
    rows << speed_header;
    index << "shape,kib,payload_bytes,index_bytes,prepare_us\n";
    for (std::size_t i = 0; i < all.size(); ++i) {
        time_reader(rows, index, all[i].solid.name, ready[i]);
        rows.flush();
    }
    rows.close();
    index.close();
    if (!rows || !index) {
        throw std::runtime_error("Cannot write timings");
    }
}

// Added after the final test, at a reviewer's request. The same cases as the final
// test with stronger ways to read or fill the q8 grid, and with each brick payload
// read in the other version's way.
struct FollowUp {
    std::string cells, payloads;
    Speed speed;
    std::array<std::shared_ptr<PackedGrid>, caps.size()> cubic;
};

struct Grids {
    std::shared_ptr<PackedGrid> fitted, cubic, linear;
};

// The plan's grid, then grids refitted for a cubic and for a trilinear reading.
Grids follow_up_grids(const Distance& truth, const Samples& fit, unsigned side) {
    const auto start = decoded_samples(plain_grid(truth, side));
    const auto refit = [&](Reading reading) {
        return std::make_shared<PackedGrid>(refit_grid(fit, start, side, reading), side, 8);
    };
    return {std::make_shared<PackedGrid>(fit_brick_samples(truth, {}, side - 1), side, 8),
            refit(cubic_weights), refit(linear_weights)};
}

FollowUp follow_up(const Case& c) {
    FollowUp result;
    std::ostringstream cells;
    cells << std::setprecision(10);
    const auto& truth = c.solid.distance;
    const Sampler sampler(c.solid);
    const Reference reference(c.solid, sampler, probes, c.seed + 10000, c.seed + 20000);
    const auto fit = sample_queries(sampler, pool, c.seed, .5, .02);
    result.speed.points = {
        {{"volume", reference.volume}, {"near", reference.near}, {"mesh", mesh_points(truth)}}};
    BrickSolver before(truth, fit);
    BrickOptions options;
    options.ordered_ties = true;
    BrickSolver after(truth, fit, options);
    for (std::size_t i = 0; i < caps.size(); ++i) {
        const auto cap = caps[i] * 1024;
        const auto grids = follow_up_grids(truth, fit, PackedGrid::largest(cap, 8));
        const auto &fitted = grids.fitted, &cubic = grids.cubic, &linear = grids.linear;
        const BrickField first(before.solve(cap).field.payload());
        const auto second = std::make_shared<BrickField>(after.solve(cap).field.payload());
        const auto row = [&](const char* method, std::size_t bytes, const Distance& f,
                             const BrickField* bricks) {
            report(cells, c, reference, caps[i], method, bytes, f, bricks);
        };
        row(
            "cubic_grid_q8", fitted->bytes(), [&](Vec3 p) { return fitted->query_cubic(p); },
            nullptr);
        row(
            "refit_cubic_grid_q8", cubic->bytes(), [&](Vec3 p) { return cubic->query_cubic(p); },
            nullptr);
        row("refit_grid_q8", linear->bytes(), [&](Vec3 p) { return linear->query(p); }, nullptr);
        row(
            "brick_read_blended", first.payload_bytes(),
            [&](Vec3 p) { return first.query_blended(p); }, &first);
        row(
            "blended_read_directly", second->payload_bytes(),
            [&](Vec3 p) { return second->query(p); }, second.get());
        result.payloads += c.solid.name + ',' + std::to_string(caps[i]) + ',' +
                           (first.payload() == second->payload() ? "1\n" : "0\n");
        result.speed.bricks[i] = second;
        result.speed.grids[i] = fitted;
        result.cubic[i] = cubic;
    }
    result.cells = cells.str();
    return result;
}

void time_cubic(std::ostream& out, const std::string& name, const FollowUp& f) {
    for (std::size_t i = 1; i < caps.size(); i += 2) {
        const auto& bricks = *f.speed.bricks[i];
        const BrickReader reader(bricks);
        const auto cubic = [&](Vec3 p) { return f.cubic[i]->query_cubic(p); };
        for (const auto& [kind, points] : f.speed.points) {
            const auto row = [&](const char* ours, const char* theirs) -> std::ostream& {
                return out << name << ',' << caps[i] << ',' << kind << ',' << ours << ',' << theirs
                           << ',';
            };
            time_pair(
                row("cubic", "grid"), cubic, [&](Vec3 p) { return f.speed.grids[i]->query(p); },
                points);
            time_pair(
                row("blended", "cubic"), [&](Vec3 p) { return bricks.query_blended(p); }, cubic,
                points);
            time_pair(
                row("reader", "cubic"), [&](Vec3 p) { return reader.query_blended(p); }, cubic,
                points);
        }
    }
}

// The mesh checks again on a coarser and a finer grid.
std::string resolutions(const Case& c) {
    std::ostringstream out;
    const auto& truth = c.solid.distance;
    const auto fit = sample_queries(Sampler(c.solid), pool, c.seed, .5, .02);
    BrickOptions options;
    options.ordered_ties = true;
    BrickSolver solver(truth, fit, options);
    constexpr std::array<int, 3> cells{96, 128, 160};
    std::array<fair::Mesh, cells.size()> expected;
    for (std::size_t r = 0; r < cells.size(); ++r) {
        expected[r] = fair::extract(truth, cells[r]);
    }
    for (const auto kib : caps) {
        const BrickField bricks(solver.solve(1024 * kib).field.payload());
        const auto grids = follow_up_grids(truth, fit, PackedGrid::largest(1024 * kib, 8));
        const std::array<std::pair<const char*, Distance>, 5> fields{
            {{"blended", [&](Vec3 p) { return bricks.query_blended(p); }},
             {"fitted_grid_q8", [&](Vec3 p) { return grids.fitted->query(p); }},
             {"refit_grid_q8", [&](Vec3 p) { return grids.linear->query(p); }},
             {"cubic_grid_q8", [&](Vec3 p) { return grids.fitted->query_cubic(p); }},
             {"refit_cubic_grid_q8", [&](Vec3 p) { return grids.cubic->query_cubic(p); }}}};
        for (const auto& [method, field] : fields) {
            for (std::size_t r = 0; r < cells.size(); ++r) {
                const auto mesh = fair::extract(field, cells[r]);
                const auto& e = expected[r];
                out << c.solid.name << ',' << kib << ',' << method << ',' << cells[r] + 1 << ','
                    << std::max(0, mesh.components - e.components) << ','
                    << (mesh.components != e.components || mesh.chi != e.chi ||
                        mesh.boundary != e.boundary || mesh.nonmanifold != e.nonmanifold)
                    << '\n';
            }
        }
    }
    return out.str();
}

void run_resolutions(const std::filesystem::path& folder) {
    const auto all = cases(true);
    std::vector<std::string> results(all.size());
    share(all.size(), 4, [&](std::size_t i) { results[i] = resolutions(all[i]); });
    std::filesystem::create_directories(folder);
    std::ofstream out(folder / "resolution.csv");
    out << "shape,kib,method,side,loose,mesh_failed\n";
    for (const auto& rows : results) {
        out << rows;
    }
    out.close();
    if (!out) {
        throw std::runtime_error("Cannot write results");
    }
}

// Queries are timed on the final shapes only.
void run_follow_up(bool final, const std::filesystem::path& folder) {
    const auto all = cases(final);
    std::vector<FollowUp> results(all.size());
    share(all.size(), 4, [&](std::size_t i) { results[i] = follow_up(all[i]); });
    std::filesystem::create_directories(folder);
    std::ofstream cells(folder / "cells.csv"), payloads(folder / "same-payload.csv");
    cells << cells_header;
    payloads << "shape,kib,same_payload\n";
    for (const auto& r : results) {
        cells << r.cells;
        payloads << r.payloads;
    }
    for (auto* file : {&cells, &payloads}) {
        file->close();
        if (!*file) {
            throw std::runtime_error("Cannot write results");
        }
    }
    if (!final) {
        return;
    }
    std::ofstream timing(folder / "timing.csv");
    timing << speed_header;
    for (std::size_t i = 0; i < all.size(); ++i) {
        time_cubic(timing, all[i].solid.name, results[i]);
    }
    timing.close();
    if (!timing) {
        throw std::runtime_error("Cannot write timings");
    }
}

// Why the refitted cubic grid sometimes wins: the development shapes again, smaller
// and turned. Nothing else changes. At full size as drawn this repeats the
// development rows. Turned at full size, some shapes would leave the cube.
Solid moved(const Solid& s, double size, int turn) {
    std::array<Vec3, 3> axes{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    if (turn) {
        Vec3 unused;
        std::mt19937_64 rng(turn);
        fair::transform(rng, axes, unused);
    }
    Solid result = s;
    for (auto& p : result.centres) {
        p = (axes[0] * p.x + axes[1] * p.y + axes[2] * p.z) * size;
    }
    result.distance = [=, f = s.distance](Vec3 p) {
        p = p * (1 / size);
        return f({dot(p, axes[0]), dot(p, axes[1]), dot(p, axes[2])}) * size;
    };
    return result;
}

// The share of the cube within 0.08 of the surface.
double close_share(const Case& c) {
    const auto points = sample_queries(Sampler(c.solid), probes, c.seed + 10000, 0, .02);
    return double(std::count_if(points.begin(), points.end(),
                                [](const auto& q) { return std::abs(q.distance) < .08; })) /
           double(probes);
}

void run_moved(const std::filesystem::path& folder) {
    struct Pose {
        double size;
        int turn;
    };

    constexpr std::array<Pose, 9> poses{
        {{1, 0}, {.9, 0}, {.9, 1}, {.9, 2}, {.9, 3}, {.6, 0}, {.6, 1}, {.6, 2}, {.6, 3}}};
    auto all = cases(false);
    std::vector<std::string> lines(6 * poses.size());
    share(lines.size(), 4, [&](std::size_t i) {
        const auto [size, turn] = poses[i % poses.size()];
        auto c = all[i / poses.size()];
        c.solid = moved(c.solid, size, turn);
        const auto& truth = c.solid.distance;
        const Sampler sampler(c.solid);
        const auto fit = sample_queries(sampler, pool, c.seed, .5, .02);
        const auto near = sampler.band(probes, c.seed + 20000);
        const auto close = close_share(c);
        BrickOptions options;
        options.ordered_ties = true;
        BrickSolver solver(truth, fit, options);
        std::ostringstream out;
        out << std::setprecision(10);
        for (std::size_t k = 0; k < 4; ++k) {
            const auto cap = caps[k] * 1024;
            const auto side = PackedGrid::largest(cap, 8);
            const auto start = decoded_samples(plain_grid(truth, side));
            const PackedGrid grid(refit_grid(fit, start, side, cubic_weights), side, 8);
            const BrickField bricks(solver.solve(cap).field.payload());
            double ours = 0, theirs = 0;
            for (const auto& q : near) {
                ours += std::abs(bricks.query_blended(q.point) - q.distance);
                theirs += std::abs(grid.query_cubic(q.point) - q.distance);
            }
            out << c.solid.name << ',' << size << ',' << turn << ',' << caps[k] << ',' << close
                << ',' << ours / double(probes) << ',' << theirs / double(probes) << '\n';
        }
        lines[i] = out.str();
    });
    std::filesystem::create_directories(folder);
    std::ofstream file(folder / "moved.csv"), shares(folder / "close.csv");
    file << "shape,size,turn,kib,close,blended,refit_cubic_grid_q8\n";
    for (const auto& line : lines) {
        file << line;
    }
    const auto final = cases(true);
    all.insert(all.end(), final.begin(), final.end());
    shares << "shape,group,close\n";
    for (std::size_t i = 0; i < all.size(); ++i) {
        const char* group = i < 6 + fresh_count ? all[i].group.c_str() : "final";
        shares << all[i].solid.name << ',' << group << ',' << close_share(all[i]) << '\n';
    }
    for (auto* stream : {&file, &shares}) {
        stream->close();
        if (!*stream) {
            throw std::runtime_error("Cannot write results");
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
    cells << cells_header;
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
        } else if (mode == "speed" && argc == 3) {
            brick::speed(argv[2]);
        } else if ((mode == "follow-up" || mode == "follow-up-dev") && argc == 3) {
            brick::run_follow_up(mode == "follow-up", argv[2]);
        } else if (mode == "moved" && argc == 3) {
            brick::run_moved(argv[2]);
        } else if (mode == "resolution" && argc == 3) {
            brick::run_resolutions(argv[2]);
        } else {
            throw std::invalid_argument("Usage: sdf_brick_continuity shapes [TRIAL] | "
                                        "dev|final|speed|follow-up|follow-up-dev|"
                                        "moved|resolution DIR");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
