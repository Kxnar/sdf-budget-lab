#pragma once
#include "sdf/oracle.hpp"
#include "sdf/surface.hpp"
#include <ostream>

namespace sdf::bench {
class ShiftedOracle final : public Oracle {
    std::unique_ptr<Oracle> base_;
    static constexpr Vec3 shift{.017, -.023, .011};

  public:
    ShiftedOracle(const std::string& shape, double feature)
        : base_(analytic_oracle(shape, feature)) {}

    double distance(Vec3 point) const override {
        return base_->distance(point - shift);
    }

    Vec3 surface(std::mt19937_64& rng) const override {
        return base_->surface(rng) + shift;
    }

    std::string name() const override {
        return base_->name();
    }

    Samples probes(const std::string& shape, double feature) const {
        auto samples = feature_probes(*base_, shape, feature);
        for (auto& sample : samples) {
            sample.point = sample.point + shift;
            sample.distance = distance(sample.point);
        }
        return samples;
    }
};

inline bool topology_pass(const std::string& shape, const SurfaceTopology& topology) {
    if (!topology.closed_manifold()) {
        return false;
    }
    if (shape == "torus") {
        return topology.component_euler == std::vector<long long>{0};
    }
    if (shape == "double_sphere") {
        return topology.component_euler == std::vector<long long>{2, 2};
    }
    return topology.component_euler == std::vector<long long>{2};
}

inline void write_topology_columns(std::ostream& stream, const SurfaceTopology& topology, bool pass,
                                   bool probe_pass) {
    stream << topology.components << ',' << topology.euler << ',' << topology.boundary_edges << ','
           << topology.nonmanifold_edges << ',' << topology.nonmanifold_vertices << ',' << pass
           << ',' << probe_pass << ',' << (pass && probe_pass);
}
} // namespace sdf::bench
