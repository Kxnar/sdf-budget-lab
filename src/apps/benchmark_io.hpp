#pragma once
#include "sdf/types.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>

namespace sdf::bench {
using Clock = std::chrono::steady_clock;

inline double seconds(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

inline std::ofstream output(const std::filesystem::path& path) {
    std::ofstream stream(path);
    stream.exceptions(std::ios::badbit | std::ios::failbit);
    stream << std::setprecision(17);
    return stream;
}

inline void save_samples(const std::filesystem::path& path, const Samples& samples) {
    auto stream = output(path);
    stream << "x,y,z,distance\n";
    for (const auto& sample : samples) {
        stream << sample.point.x << ',' << sample.point.y << ',' << sample.point.z << ','
               << sample.distance << '\n';
    }
}
} // namespace sdf::bench
