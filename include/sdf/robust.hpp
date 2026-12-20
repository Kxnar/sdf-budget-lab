#pragma once
#include "sdf/precision.hpp"

namespace sdf {
struct RegimeLoss {
    double uniform{}, surface{};
    double mixture(double surface_fraction) const;
};

// Empirical MAE contributions, divided by the full count of each regime.
std::vector<RegimeLoss> regime_losses(PrecisionTree& tree, const Samples& uniform,
                                      const Samples& surface);

struct MixDecision {
    std::size_t low{}, nominal{}, high{}, robust{};
    std::vector<double> worst_regret;
};

// Order candidates by increasing fitting weight. Exact ties prefer bytes then order.
MixDecision select_mix(const std::vector<RegimeLoss>& validation,
                       const std::vector<std::size_t>& bytes, double lower, double upper);
} // namespace sdf
