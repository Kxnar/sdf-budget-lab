#include "sdf/robust.hpp"
#include "sdf/tail.hpp"
#include <tuple>

namespace sdf {
double RegimeLoss::mixture(double p) const {
    if (!(p >= 0 && p <= 1) || !std::isfinite(uniform) || !std::isfinite(surface) || uniform < 0 ||
        surface < 0) {
        throw std::invalid_argument("Invalid mixture or regime loss");
    }
    return (1 - p) * uniform + p * surface;
}

std::vector<RegimeLoss> regime_losses(PrecisionTree& tree, const Samples& uniform,
                                      const Samples& surface) {
    std::vector<RegimeLoss> result(tree.nodes.size());
    // At threshold zero, the existing q8 excess sum is the absolute error sum.
    auto collect = [&](const Samples& samples, double RegimeLoss::* member) {
        Q8Losses(tree, samples).apply(tree, Q8Objective::excess, 0);
        for (std::size_t i = 0; i < result.size(); ++i) {
            result[i].*member = tree.nodes[i].loss[2] / samples.size();
        }
    };
    collect(uniform, &RegimeLoss::uniform);
    collect(surface, &RegimeLoss::surface);
    return result;
}

MixDecision select_mix(const std::vector<RegimeLoss>& validation,
                       const std::vector<std::size_t>& bytes, double lower, double upper) {
    if (validation.empty() || validation.size() != bytes.size() || lower > upper ||
        std::find(bytes.begin(), bytes.end(), 0) != bytes.end()) {
        throw std::invalid_argument("Invalid candidate menu or interval");
    }
    auto best = [&](auto score) {
        std::size_t winner = 0;
        for (std::size_t i = 1; i < validation.size(); ++i) {
            if (std::make_tuple(score(i), bytes[i]) <
                std::make_tuple(score(winner), bytes[winner])) {
                winner = i;
            }
        }
        return winner;
    };
    auto specialist = [&](double p) {
        return best([&](std::size_t i) { return validation[i].mixture(p); });
    };
    MixDecision result;
    result.low = specialist(lower);
    result.nominal = specialist((lower + upper) / 2);
    result.high = specialist(upper);
    const double left = validation[result.low].mixture(lower);
    const double right = validation[result.high].mixture(upper);
    for (auto loss : validation) {
        // Regret is convex in the mix, even when the best reference field changes.
        result.worst_regret.push_back(
            std::max(loss.mixture(lower) - left, loss.mixture(upper) - right));
    }
    result.robust = best([&](std::size_t i) { return result.worst_regret[i]; });
    return result;
}
} // namespace sdf
