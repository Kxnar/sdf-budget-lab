#pragma once
#include "benchmark_io.hpp"
#include "sdf/precision.hpp"
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <nanovdb/math/SampleFromVoxels.h>
#include <nanovdb/tools/CreateNanoGrid.h>
#include <type_traits>

namespace nano_study {
using namespace sdf;
using namespace sdf::bench;
namespace fs = std::filesystem;
namespace nv = nanovdb;
using Source = nv::tools::build::Grid<float>;
constexpr std::size_t count = 32768;

inline void require(bool ok, const char* error) {
    if (!ok) {
        throw std::runtime_error(error);
    }
}

// Build both encodings from the same analytic level set, with the same zero alignment.
inline std::unique_ptr<Source> level_set(const Oracle& oracle, int n, double minimum_support = 0) {
    require(n >= 16 && n <= 256 && n % 4 == 0, "Invalid grid resolution");
    const double h = 2.0 / n;
    // Every corner of a containing cube lies within sqrt(3) h of its query.
    const double band = std::max(3 * h, minimum_support + std::sqrt(3.) * h);
    auto grid = std::make_unique<Source>(float(band));
    grid->setTransform(h, nv::Vec3d(-1.0));
    {
        auto writer = grid->getWriteAccessor();
        for (int i = 0; i <= n; ++i) {
            for (int j = 0; j <= n; ++j) {
                for (int k = 0; k <= n; ++k) {
                    const double d = oracle.distance({i * h - 1, j * h - 1, k * h - 1});
                    if (std::abs(d) < band) {
                        writer.setValue(nv::Coord(i, j, k), float(d));
                    }
                }
            }
        }
    }
    nv::tools::build::NodeManager<Source> mgr(*grid);
    nv::tools::build::sdfToLevelSet(mgr);
    return grid;
}

template <class T> class NanoField {
    nv::GridHandle<> handle_;
    const nv::NanoGrid<T>* grid_;
    using Accessor = typename nv::NanoGrid<T>::AccessorType;
    Accessor acc_;
    nv::math::SampleFromVoxels<Accessor, 1, true> sampler_;

  public:
    explicit NanoField(const Source& source)
        : handle_(nv::tools::createNanoGrid<Source, T>(source)), grid_(handle_.grid<T>()),
          acc_(grid_->getAccessor()), sampler_(nv::math::createSampler<1>(acc_)) {
        require(grid_->isLevelSet() && handle_.gridCount() == 1, "Invalid NanoVDB level set");
    }

    // The sampler holds a reference to this instance's accessor.
    NanoField(const NanoField&) = delete;
    NanoField& operator=(const NanoField&) = delete;

    std::size_t bytes() const {
        return handle_.bufferSize() + sizeof(grid_) + sizeof(acc_) + sizeof(sampler_);
    }

    double query(Vec3 p) const {
        return sampler_(grid_->worldToIndex(nv::Vec3d(p.x, p.y, p.z)));
    }

    bool supported(Vec3 p) const {
        auto q = grid_->worldToIndex(nv::Vec3d(p.x, p.y, p.z));
        const auto low = nv::math::Floor<nv::Coord>(q);
        for (int i = 0; i < 8; ++i) {
            const nv::Coord c(low[0] + (i & 1), low[1] + ((i >> 1) & 1), low[2] + (i >> 2));
            if (!acc_.isActive(c)) {
                return false;
            }
        }
        return true;
    }
};

struct Method {
    std::string name;
    std::size_t bytes;
    std::function<void(const Samples&, double*)> run;
};

template <class Field> Method method(const std::string& name, const Field& field) {
    return {name, field.bytes(), [&field](const Samples& samples, double* out) {
                for (std::size_t i = 0; i < samples.size(); ++i) {
                    out[i] = field.query(samples[i].point);
                }
            }};
}

struct Busy {};

inline double load() {
#ifdef __linux__
    double value = 0;
    require(getloadavg(&value, 1) == 1, "Missing system load");
    if (value >= 2.5) {
        throw Busy{};
    }
    return value;
#else
    throw std::runtime_error("Timing requires Linux load averages");
#endif
}

inline void measure(const std::vector<Method>& methods, const Samples& samples,
                    const std::string& dataset, const fs::path& dir, std::ostream& stats,
                    std::ostream& times, bool timed) {
    require(!samples.empty(), "Empty query set");
    binary(dir / (dataset + ".bin"), samples);
    std::vector<std::vector<double>> expected;
    std::vector<double> out(samples.size());
    for (const auto& m : methods) {
        m.run(samples, out.data());
        expected.push_back(out);
        binary(dir / (dataset + "-" + m.name + ".bin"), out);
        double sum = 0, worst = 0;
        for (std::size_t i = 0; i < samples.size(); ++i) {
            const double err = std::abs(out[i] - samples[i].distance);
            require(std::isfinite(err), "Non-finite prediction");
            sum += err;
            worst = std::max(worst, err);
        }
        stats << dataset << ',' << m.name << ',' << m.bytes << ',' << samples.size() << ','
              << sum / samples.size() << ',' << worst << '\n';
    }
    if (!timed) {
        return;
    }
    for (unsigned r = 0; r < 12; ++r) {
        const auto n = methods.size();
        for (std::size_t j = 0; j < n; ++j) {
            const auto k = (r / 2 + ((r % 2) ? n - 1 - j : j)) % n;
            const auto& m = methods[k];
            const double before = load();
            const auto start = Clock::now();
            m.run(samples, out.data());
            const double ns = seconds(start) * 1e9 / samples.size();
            const double after = load();
            require(!std::memcmp(out.data(), expected[k].data(), out.size() * sizeof(double)),
                    "Unstable prediction bytes");
            times << dataset << ',' << m.name << ',' << r << ',' << j << ',' << before << ','
                  << after << ',' << ns << '\n';
        }
    }
}

} // namespace nano_study
