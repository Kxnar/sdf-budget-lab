// Brick leaves against a plain grid and the sparse Gauss tree at equal bytes.
// See docs/brick-plan.md. Fields are built on worker threads; timing runs alone.
#include "brick_shapes.hpp"
#include "fair_probes.hpp"
#include "sdf/brick.hpp"
#include "sdf/metrics.hpp"
#include <atomic>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <thread>

namespace brick {
constexpr std::array<std::size_t, 6> caps{4, 8, 16, 32, 64, 128};
constexpr std::size_t gauss_pool = 32768, brick_pool = 131072, probes = 32768;
constexpr std::uint64_t final_seed = 7204519, trial_seed = 118201, fit_seed = 912711;

// A uniform grid with one float offset and step for all samples. At eight bits
// with vertex samples this is the plain q8 grid of the earlier comparison.
class PackedGrid {
    unsigned side_, bits_;
    float low_{}, step_{};
    std::vector<unsigned char> data_;

    unsigned code(std::size_t i) const {
        const std::size_t bit = i * bits_;
        const unsigned word = data_[bit / 8] | unsigned(data_[bit / 8 + 1]) << 8;
        return word >> (bit % 8) & ((1u << bits_) - 1);
    }

    template <class Read> double blend(Vec3 p, Read read) const {
        std::array<std::size_t, 3> i;
        Vec3 t;
        for (int k = 0; k < 3; ++k) {
            const double v = (p[k] + 1) * .5 * (side_ - 1);
            i[k] = std::min(std::size_t(v), std::size_t(side_ - 2));
            t[k] = v - double(i[k]);
        }
        const std::size_t dy = side_, dz = dy * dy, base = i[0] + dy * i[1] + dz * i[2];
        const auto row = [&](std::size_t j) {
            const double a = read(j), b = read(j + 1);
            return a + (b - a) * t.x;
        };
        const double a = row(base), b = row(base + dy), c = row(base + dz), d = row(base + dy + dz);
        const double u = a + (b - a) * t.y, v = c + (d - c) * t.y;
        return low_ + double(step_) * (u + (v - u) * t.z);
    }

  public:
    static std::size_t bytes(unsigned side, unsigned bits) {
        return 8 + (std::size_t(side) * side * side * bits + 7) / 8;
    }

    static unsigned largest(std::size_t cap, unsigned bits) {
        unsigned side = 2;
        while (bytes(side + 1, bits) <= cap) {
            ++side;
        }
        return side;
    }

    PackedGrid(const std::vector<double>& samples, unsigned side, unsigned bits)
        : side_(side), bits_(bits), data_(bytes(side, bits) - 8 + 1) {
        const auto [lo, hi] = std::minmax_element(samples.begin(), samples.end());
        const unsigned top = (1u << bits) - 1;
        low_ = float(*lo);
        step_ = float((*hi - low_) / top);
        for (std::size_t i = 0; i < samples.size(); ++i) {
            const double value = step_ > 0 ? std::round((samples[i] - low_) / step_) : 0;
            const unsigned word = unsigned(std::clamp(value, 0., double(top))) << (i * bits % 8);
            data_[i * bits / 8] |= static_cast<unsigned char>(word);
            data_[i * bits / 8 + 1] |= static_cast<unsigned char>(word >> 8);
        }
    }

    double query(Vec3 p) const {
        return bits_ == 8 ? blend(p, [&](std::size_t i) { return double(data_[i]); })
                          : blend(p, [&](std::size_t i) { return double(code(i)); });
    }

    std::size_t bytes() const {
        return bytes(side_, bits_);
    }

    unsigned side() const {
        return side_;
    }

    unsigned bits() const {
        return bits_;
    }
};

PackedGrid plain_grid(const Distance& f, unsigned side) {
    std::vector<double> samples;
    for (unsigned z = 0; z < side; ++z) {
        for (unsigned y = 0; y < side; ++y) {
            for (unsigned x = 0; x < side; ++x) {
                samples.push_back(float(f(Box{}.point(
                    {double(x) / (side - 1), double(y) / (side - 1), double(z) / (side - 1)}))));
            }
        }
    }
    return {samples, side, 8};
}

struct Fields {
    std::shared_ptr<PackedGrid> grid;
    std::shared_ptr<PackedField> gauss;
    std::shared_ptr<BrickField> bricks;
};

struct Result {
    std::string cells, control;
    std::array<Fields, caps.size()> fields;
    Samples volume, near;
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
    result.volume = sample_queries(sampler, probes, fit_seed + 10000 + index, 0, .02);
    result.near = sampler.band(probes, fit_seed + 20000 + index);

    const auto mesh = fair::extract(truth);
    const auto rays = fair::trace(truth, true);
    const auto hits =
        std::count_if(rays.depths.begin(), rays.depths.end(), [](double t) { return t >= 0; });
    const auto inside = std::count_if(solid.centres.begin(), solid.centres.end(),
                                      [&](Vec3 p) { return truth(p) < 0; });
    double steepest = 0;
    for (std::size_t i = 1; i < result.volume.size(); ++i) {
        const auto &a = result.volume[i - 1], &b = result.volume[i];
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
        for (const Samples* samples : {&result.volume, &result.near}) {
            fair::Summary errors;
            for (const auto& s : *samples) {
                errors.add(f(s.point) - s.distance);
            }
            errors.write(cells);
        }
        const auto kept = std::count_if(solid.centres.begin(), solid.centres.end(),
                                        [&](Vec3 p) { return f(p) < 0; });
        cells << ',' << kept << ',' << solid.centres.size();
        fair::compare(cells, rays, fair::trace(f, false));
        const auto found = fair::extract(f);
        found.write(cells);
        cells << ','
              << (found.components != mesh.components || found.chi != mesh.chi ||
                  found.boundary != mesh.boundary || found.nonmanifold != mesh.nonmanifold)
              << '\n';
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

// Each round times both fields of a pair back to back and swaps their order.
void time_pairs(std::ostream& out, const std::string& name, const Result& r) {
    constexpr int rounds = 30;
    for (std::size_t i = 0; i < caps.size(); i += 2) {
        const auto& f = r.fields[i];
        for (const auto& [kind, points] : {std::pair{"volume", &r.volume}, {"near", &r.near}}) {
            const auto brick = [&](Vec3 p) { return f.bricks->query(p); };
            const auto against = [&](const char* rival, const auto& other) {
                std::vector<double> ours, theirs, ratio;
                warm_queries(brick, *points);
                warm_queries(other, *points);
                for (int k = 0; k < rounds; ++k) {
                    double a = 0, b = 0;
                    volatile double sink = 0;
                    for (int half : {k % 2, 1 - k % 2}) {
                        const auto batch = half ? measure_query_batch(other, *points)
                                                : measure_query_batch(brick, *points);
                        (half ? b : a) = batch.ns_per_query;
                        sink = batch.checksum;
                    }
                    (void)sink;
                    ours.push_back(a);
                    theirs.push_back(b);
                    ratio.push_back(a / b);
                }
                const auto at = [](std::vector<double>& v, double q) {
                    std::sort(v.begin(), v.end());
                    return v[std::size_t(q * double(v.size() - 1))];
                };
                out << name << ',' << caps[i] << ',' << kind << ',' << rival << ',' << at(ours, .5)
                    << ',' << at(theirs, .5) << ',' << at(ratio, .5) << ',' << at(ratio, .1) << ','
                    << at(ratio, .9) << '\n';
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
        double edge = 9;
        for (int k = 0; k < 6 * 64 * 64; ++k) {
            Vec3 p{(k % 64) / 31.5 - 1, (k / 64 % 64) / 31.5 - 1, k / 4096 % 2 ? 1. : -1.};
            if (k / 8192 == 1) {
                std::swap(p.x, p.z);
            } else if (k / 8192 == 2) {
                std::swap(p.y, p.z);
            }
            edge = std::min(edge, s.distance(p));
        }
        std::cout << s.name << " kept " << inside << '/' << s.centres.size() << " mesh "
                  << mesh.components << ' ' << mesh.chi << " expected " << s.expected.components
                  << ' ' << s.expected.chi << " bad edges " << mesh.boundary + mesh.nonmanifold
                  << " boundary clearance " << edge << '\n';
    }
}

void run(bool final, const std::filesystem::path& folder, unsigned workers) {
    std::vector<Solid> solids;
    for (int i = 0; i < (final ? fresh_count : 6); ++i) {
        solids.push_back(final ? fresh(i, final_seed) : development(i));
    }
    std::vector<Result> results(solids.size());
    std::vector<std::string> failures(solids.size());
    std::atomic<std::size_t> next{0};
    std::vector<std::thread> pool;
    for (unsigned w = 0; w < workers; ++w) {
        pool.emplace_back([&] {
            for (std::size_t i; (i = next++) < solids.size();) {
                try {
                    results[i] = evaluate(solids[i], int(i));
                } catch (const std::exception& e) {
                    failures[i] = e.what();
                }
            }
        });
    }
    for (auto& t : pool) {
        t.join();
    }
    for (std::size_t i = 0; i < solids.size(); ++i) {
        if (!failures[i].empty()) {
            throw std::runtime_error(solids[i].name + ": " + failures[i]);
        }
    }
    std::filesystem::create_directories(folder);
    std::ofstream cells(folder / "cells.csv"), control(folder / "controls.csv"),
        timing(folder / "timing.csv");
    cells << "shape,kib,method,bytes,layout,volume_count,volume_mean,volume_p99,volume_max,"
             "near_count,near_mean,near_p99,near_max,kept,centres,exhausted,missed,false,"
             "depth_count,depth_mean,depth_p99,depth_max,components,chi,boundary,nonmanifold,"
             "mesh_failed\n";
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
