// One-pass blended gradients versus two finite-difference normal estimators.
// Each method reads the same packed field and returns an unnormalized Vec3.
#include "live_scene.hpp"
#include "sdf/brick_reader.hpp"
#include <chrono>
#include <cstring>
#include <iomanip>
#include <iostream>

namespace {
using namespace live;
using Clock = std::chrono::steady_clock;
constexpr double h = 0x1p-20;
constexpr unsigned rounds = 12;
constexpr std::array<const char*, mesh_id> names{"knot", "gear",   "orbits",
                                                 "cube", "spring", "ring"};

template <class F> Vec3 central(const F& value, Vec3 point, double delta = h) {
    Vec3 result;
    for (int i = 0; i < 3; ++i) {
        Vec3 step;
        step[i] = delta;
        result[i] = (value(point + step) - value(point - step)) * (.5 / delta);
    }
    return result;
}

template <class F> Vec3 tetrahedral(const F& value, Vec3 point) {
    constexpr Vec3 directions[] = {{1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}, {1, 1, 1}};
    Vec3 sum;
    for (auto v : directions) {
        sum = sum + v * value(point + v * h);
    }
    return sum * (.25 / h);
}

struct Angles {
    std::vector<double> degrees;
    unsigned undefined{};

    void add(Vec3 v, Vec3 reference) {
        if (!std::isfinite(norm(v)) || !std::isfinite(norm(reference))) {
            throw std::runtime_error("Non-finite gradient");
        }
        if (norm(v) == 0 || norm(reference) == 0) {
            ++undefined;
            return;
        }
        degrees.push_back(std::atan2(norm(cross(v, reference)), dot(v, reference)) * 180 /
                          std::acos(-1.));
    }

    double median() {
        std::sort(degrees.begin(), degrees.end());
        if (degrees.empty()) {
            throw std::runtime_error("No defined normals");
        }
        return (degrees[degrees.size() / 2] + degrees[(degrees.size() - 1) / 2]) * .5;
    }
};

// Read every output outside the timed region. No reference work or allocations
// are timed. Rotate through all six permutations of the three methods twice.
volatile double observed = 0;

template <class F>
double measure(const Samples& probes, std::vector<Vec3>& answers, const F& query) {
    const auto start = Clock::now();
    for (std::size_t i = 0; i < probes.size(); ++i) {
        answers[i] = query(probes[i].point);
    }
    const auto end = Clock::now();
    double sum = 0;
    for (auto v : answers) {
        sum += v.x + v.y + v.z;
    }
    observed = sum;
    return std::chrono::duration<double, std::nano>(end - start).count() / probes.size();
}

void run(unsigned id, unsigned kib, const Probes& probes, const StoredField& stored) {
    const auto& points = probes.near;
    const BrickReader reader{BrickField(stored.payload())};
    const auto value = [&](Vec3 p) { return reader.query_blended(p); };
    const auto direct = [&](Vec3 p) { return reader.sample_blended(p).gradient; };
    const auto four = [&](Vec3 p) { return tetrahedral(value, p); };
    const auto six = [&](Vec3 p) { return central(value, p); };
    Angles analytic, tetra, axis;
    unsigned different = 0;
    double max_error = 0, max_fine_error = 0;
    for (const auto& probe : points) {
        const Vec3 p = probe.point;
        const auto sample = reader.sample_blended(p);
        const double plain = reader.field().query_blended(p);
        if (std::memcmp(&sample.value, &plain, sizeof(double)) != 0) {
            throw std::runtime_error("Value changed during differentiation");
        }
        const auto reference = central(probes.reference, p);
        const auto numeric = six(p);
        analytic.add(sample.gradient, reference);
        tetra.add(four(p), reference);
        axis.add(numeric, reference);
        const double error = norm(sample.gradient - numeric);
        different += error > 1e-5;
        max_error = std::max(max_error, error);
        // A large step can cross a knot. Recheck *all* probes at a smaller step.
        const double fine = norm(sample.gradient - central(value, p, 0x1p-25));
        if (!std::isfinite(fine)) {
            throw std::runtime_error("Non-finite difference");
        }
        max_fine_error = std::max(max_fine_error, fine);
    }
    const auto a = analytic.median(), t = tetra.median(), c = axis.median();
    std::vector<Vec3> answers(points.size());
    std::array<unsigned, 3> order{0, 1, 2};
    for (unsigned round = 0; round < rounds; ++round) {
        std::array<double, 3> ns{};
        for (auto method : order) {
            switch (method) {
            case 0:
                ns[0] = measure(points, answers, direct);
                break;
            case 1:
                ns[1] = measure(points, answers, four);
                break;
            case 2:
                ns[2] = measure(points, answers, six);
                break;
            }
        }
        std::cout << names[id] << ',' << kib << ',' << stored.payload().size() << ','
                  << reader.index_bytes() << ',' << points.size() << ',' << different << ','
                  << max_error << ',' << max_fine_error << ',' << a << ',' << t << ',' << c << ','
                  << analytic.undefined << ',' << tetra.undefined << ',' << axis.undefined << ','
                  << round << ',' << order[0] << order[1] << order[2] << ',' << ns[0] << ','
                  << ns[1] << ',' << ns[2] << '\n';
        std::next_permutation(order.begin(), order.end());
    }
    std::cout.flush();
}
} // namespace

int main() {
    try {
        std::cout << "shape,kib,bytes,index_bytes,points,different,max_error,max_fine_error,"
                     "analytic_deg,four_deg,six_deg,"
                     "analytic_undefined,four_undefined,six_undefined,round,order,analytic_ns,four_"
                     "ns,six_ns\n"
                  << std::setprecision(10);
        for (unsigned id = 0; id < names.size(); ++id) {
            const auto object = live::shape(id);
            const live::Probes probes(object);
            live::Codec codec(
                object.distance, live::training_for(object, id), [](double) {},
                live::smallest_budget, live::largest_budget);
            for (unsigned kib : {8u, 32u, 128u}) {
                run(id, kib, probes, codec.allocate(kib * 1024));
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
