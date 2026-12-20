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

template <class T>
void binary(const std::filesystem::path& path, const T* data, std::size_t count) {
    std::ofstream stream(path, std::ios::binary);
    stream.exceptions(std::ios::badbit | std::ios::failbit);
    stream.write(reinterpret_cast<const char*>(data), std::streamsize(count * sizeof(T)));
    stream.close();
}

template <class T> void binary(const std::filesystem::path& path, const std::vector<T>& data) {
    binary(path, data.data(), data.size());
}

inline Samples load_samples(const std::filesystem::path& path) {
    std::ifstream stream(path, std::ios::binary | std::ios::ate);
    const std::streamoff bytes = stream.tellg();
    if (bytes < 0 || bytes % sizeof(Sample)) {
        throw std::runtime_error("Invalid sample file: " + path.string());
    }
    Samples samples(bytes / sizeof(Sample));
    stream.seekg(0);
    if (!stream.read(reinterpret_cast<char*>(samples.data()), bytes)) {
        throw std::runtime_error("Incomplete sample file: " + path.string());
    }
    for (const auto& sample : samples) {
        if (!Box{}.contains(sample.point) || !std::isfinite(sample.distance)) {
            throw std::runtime_error("Invalid query coordinate/label: " + path.string());
        }
    }
    return samples;
}
} // namespace sdf::bench
