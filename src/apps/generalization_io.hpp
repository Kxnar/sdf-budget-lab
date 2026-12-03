#pragma once
#include "benchmark_io.hpp"
#include "sdf/generalization.hpp"
#include <chrono>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <unordered_map>

namespace sdf::bench {
namespace fs = std::filesystem;

template <class T> void binary(const fs::path& p, const T* v, std::size_t n) {
    std::ofstream f(p, std::ios::binary);
    f.exceptions(std::ios::badbit | std::ios::failbit);
    f.write(reinterpret_cast<const char*>(v), std::streamsize(n * sizeof(T)));
}

struct Key {
    std::array<std::uint64_t, 3> bits;

    bool operator==(const Key& other) const {
        return bits == other.bits;
    }
};

struct KeyHash {
    std::size_t operator()(const Key& k) const {
        std::size_t h = 0;
        for (auto v : k.bits) {
            h ^= std::hash<std::uint64_t>{}(v) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        }
        return h;
    }
};

class MemoizingOracle final : public Oracle {
    GeneralizationOracle base_;
    fs::path cache_;
    std::string identity_;
    mutable std::unordered_map<Key, double, KeyHash> values_;
    mutable std::vector<Sample> added_;

    static Key key(Vec3 p) {
        Key k;
        double v[3] = {p.x, p.y, p.z};
        static_assert(sizeof(double) == sizeof(std::uint64_t));
        std::memcpy(k.bits.data(), v, sizeof(v));
        return k;
    }

  public:
    mutable std::size_t logical{}, physical{}, hits{};
    std::size_t loaded{};
    double load_seconds{};

    MemoizingOracle(GeometrySpec spec, fs::path cache, std::string identity)
        : base_(std::move(spec)), cache_(std::move(cache)), identity_(std::move(identity)) {
        auto start = Clock::now();
        if (!cache_.empty()) {
            if (identity_.size() != 64) {
                throw std::invalid_argument(
                    "Shared cache needs a64-character spec/mesh/kernel identity");
            }
            if (fs::exists(cache_)) {
                const auto file_size = fs::file_size(cache_);
                if (file_size < 65 || (file_size - 65) % sizeof(Sample)) {
                    throw std::runtime_error(
                        "Truncated shared cache; preserve and rebuild separately");
                }
                std::ifstream f(cache_, std::ios::binary);
                std::string header;
                std::getline(f, header);
                if (header != identity_) {
                    throw std::runtime_error("Shared cache spec/mesh/kernel identity mismatch");
                }
                Sample s;
                while (f.read(reinterpret_cast<char*>(&s), sizeof(s))) {
                    if (!Box{}.contains(s.point) || !std::isfinite(s.distance)) {
                        throw std::runtime_error("Invalid shared cache sample");
                    }
                    auto result = values_.emplace(key(s.point), s.distance);
                    if (!result.second && result.first->second != s.distance) {
                        throw std::runtime_error("Contradictory shared cache labels");
                    }
                    ++loaded;
                }
            }
        }
        load_seconds = seconds(start);
    }

    double distance(Vec3 p) const override {
        ++logical;
        if (!cache_.empty()) {
            auto k = key(p);
            auto it = values_.find(k);
            if (it != values_.end()) {
                ++hits;
                return it->second;
            }
            double d = base_.distance(p);
            ++physical;
            values_.emplace(k, d);
            added_.push_back({p, d});
            return d;
        }
        ++physical;
        return base_.distance(p);
    }

    Vec3 surface(std::mt19937_64& rng) const override {
        return base_.surface(rng);
    }

    std::string name() const override {
        return base_.name();
    }

    void save() {
        if (cache_.empty()) {
            return;
        }
        if (cache_.has_parent_path()) {
            fs::create_directories(cache_.parent_path());
        }
        bool exists = fs::exists(cache_);
        std::ofstream f(cache_, std::ios::binary | std::ios::app);
        f.exceptions(std::ios::badbit | std::ios::failbit);
        if (!exists) {
            f << identity_ << '\n';
        }
        f.write(reinterpret_cast<const char*>(added_.data()),
                std::streamsize(added_.size() * sizeof(Sample)));
    }
};

inline Samples load(const fs::path& p) {
    std::ifstream f(p, std::ios::binary | std::ios::ate);
    if (!f || std::size_t(f.tellg()) % sizeof(Sample)) {
        throw std::runtime_error("Bad samples");
    }
    Samples s(std::size_t(f.tellg()) / sizeof(Sample));
    f.seekg(0);
    f.read(reinterpret_cast<char*>(s.data()), std::streamsize(s.size() * sizeof(Sample)));
    return s;
}
} // namespace sdf::bench
