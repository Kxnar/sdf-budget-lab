#pragma once
#include "generalization_driver.hpp"
#include "sdf/precision.hpp"
#include <filesystem>
#include <iosfwd>

namespace sdf::bench {
struct Ray {
    int group;
    Vec3 o, d;
    double low, high;
};

std::vector<Ray> read_rays(const std::filesystem::path& path);
// The original protocol brackets sign changes on a fixed 1024-step grid.
std::vector<double> sampled_roots(const Distance& q, const Ray& r, bool& continuous);
bool evaluate_widths(GeneralizationProtocol protocol, const Distance& q, const PackedField* packed,
                     const UniformGrid* grid, const std::vector<Ray>& rs,
                     const std::vector<std::vector<double>>& rr, std::ostream& widths,
                     std::size_t cap);
} // namespace sdf::bench
