#include "sdf/precision.hpp"
#include <limits>
#include <numeric>

namespace sdf {
namespace {
struct Cell {
    std::size_t node;
    Box box;
    std::vector<std::size_t> ids;
    double score{};
};

Corners coefficients(const Distance& oracle, Box box, LeafFit mode) {
    // Two-point Gauss-Legendre interpolation on each axis. For a quadratic
    // this removes the mean interpolation bias on a uniform cell.
    constexpr double root3 = 1.7320508075688772935;
    std::array<double, 8> values;
    for (unsigned i = 0; i < 8; ++i) {
        Vec3 p = box.corner(i);
        if (mode == LeafFit::gauss) {
            const auto t = [i](unsigned bit) { return 0.5 + (i & bit ? 0.5 : -0.5) / root3; };
            p = box.point({t(1), t(2), t(4)});
        }
        values[i] = oracle(p);
        if (!std::isfinite(values[i])) {
            throw std::invalid_argument("Nonfinite sparse sample");
        }
    }
    if (mode == LeafFit::gauss) {
        for (unsigned bit : {1u, 2u, 4u}) {
            for (unsigned i = 0; i < 8; ++i) {
                if (!(i & bit)) {
                    const double mid = (values[i] + values[i + bit]) * 0.5;
                    const double delta = (values[i + bit] - values[i]) * (0.5 * root3);
                    values[i] = mid - delta;
                    values[i + bit] = mid + delta;
                }
            }
        }
    }
    Corners result;
    for (unsigned i = 0; i < 8; ++i) {
        if (!(std::abs(values[i]) <= std::numeric_limits<float>::max())) {
            throw std::invalid_argument("Sparse coefficient overflow");
        }
        result[i] = static_cast<float>(values[i]);
    }
    return result;
}

// Correct signs before encoding. Only a mixed-sign cell can interpolate a
// crossing once its corner signs agree, so limit downward bias there.
Corners guarded(const Distance& oracle, Box box) {
    auto fit = coefficients(oracle, box, LeafFit::gauss);
    const auto vertices = coefficients(oracle, box, LeafFit::vertices);
    const auto bounds = std::minmax_element(vertices.begin(), vertices.end());
    const bool crossing = *bounds.first < 0 && *bounds.second >= 0;
    for (unsigned i = 0; i < 8; ++i) {
        if ((fit[i] < 0) != (vertices[i] < 0)) {
            fit[i] = vertices[i];
        }
        if (crossing) {
            fit[i] = std::max(fit[i], vertices[i] - 0.25f * std::abs(vertices[i]));
        }
    }
    return fit;
}

void evaluate(PrecisionTree& tree, Cell& cell, const Samples& fit) {
    auto& spatial = tree.spatial.nodes[cell.node];
    auto& node = tree.nodes[cell.node];
    const auto scale = tree.spatial.domain.scale();
    for (unsigned e = 0; e < 3; ++e) {
        node.corners[e] = encode_corners(spatial.field.values, static_cast<Encoding>(e + 1));
        const auto decoded = node.corners[e].decode();
        for (auto id : cell.ids) {
            const auto& s = fit[id];
            const double err = (interpolate(decoded, cell.box, s.point) - s.distance) / scale;
            node.loss[e] += err * err;
        }
        if (!std::isfinite(node.loss[e])) {
            throw std::invalid_argument("Sparse fitting loss overflow");
        }
    }
    spatial.loss = node.loss[0];
    if (cell.ids.empty()) {
        return;
    }
    const double width = cell.box.scale();
    const bool near = std::any_of(cell.ids.begin(), cell.ids.end(),
                                  [&](auto id) { return std::abs(fit[id].distance) <= width; });
    const double loss = std::max(node.loss[0], node.loss[2]);
    if (near || std::sqrt(loss / cell.ids.size()) * scale >= 0.03 * width) {
        cell.score = loss;
    }
}
} // namespace

PrecisionTree PrecisionTree::sparse(const Distance& oracle, const Samples& fit, unsigned depth,
                                    std::size_t parents_per_level, LeafFit mode, Box box) {
    if (depth < 6 || depth > 8 || parents_per_level == 0 || parents_per_level > 4096 ||
        (mode != LeafFit::vertices && mode != LeafFit::gauss && mode != LeafFit::guarded)) {
        throw std::invalid_argument("Invalid sparse refinement settings");
    }
    // The root keeps the standard vertex fit and validates the domain and all samples.
    PrecisionTree tree(oracle, fit, 0, box);
    const auto limit = 37449 + 8 * (depth - 5) * parents_per_level;
    tree.spatial.nodes.reserve(limit);
    tree.nodes.reserve(limit);
    std::vector<Cell> level{{0, box, {}}};
    level.front().ids.resize(fit.size());
    std::iota(level.front().ids.begin(), level.front().ids.end(), std::size_t{0});
    for (unsigned d = 0; d < depth; ++d) {
        if (d >= 5) {
            level.erase(std::remove_if(level.begin(), level.end(),
                                       [](const Cell& a) { return a.score == 0; }),
                        level.end());
            const auto keep = std::min(parents_per_level, level.size());
            std::partial_sort(
                level.begin(), level.begin() + keep, level.end(), [](const Cell& a, const Cell& b) {
                    return a.score > b.score || (a.score == b.score && a.node < b.node);
                });
            level.resize(keep);
        }
        std::vector<Cell> next;
        next.reserve(8 * level.size());
        for (const auto& parent : level) {
            const auto first = tree.nodes.size();
            tree.spatial.nodes[parent.node].field.first_child = static_cast<std::uint32_t>(first);
            tree.spatial.nodes.resize(first + 8);
            tree.nodes.resize(first + 8);
            std::array<std::vector<std::size_t>, 8> groups;
            for (auto id : parent.ids) {
                groups[parent.box.octant(fit[id].point)].push_back(id);
            }
            for (unsigned c = 0; c < 8; ++c) {
                const Box child = parent.box.child(c);
                auto& sn = tree.spatial.nodes[first + c];
                sn.field.values = mode == LeafFit::guarded ? guarded(oracle, child)
                                                           : coefficients(oracle, child, mode);
                const unsigned calls = mode == LeafFit::guarded ? 16 : 8;
                tree.spatial.oracle_calls += calls;
                tree.spatial.physical_oracle_calls += calls;
                next.push_back({first + c, child, std::move(groups[c])});
                evaluate(tree, next.back(), fit);
            }
        }
        level = std::move(next);
    }
    return tree;
}
} // namespace sdf
