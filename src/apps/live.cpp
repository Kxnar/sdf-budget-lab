#include "live_scene.hpp"
#include <emscripten.h>
#define LIVE_API extern "C" EMSCRIPTEN_KEEPALIVE

namespace live {
std::unique_ptr<Scene> scene;
std::string error;
} // namespace live

LIVE_API const char* fit_scene(unsigned id, const double* input, unsigned count) {
    try {
        live::scene =
            std::make_unique<live::Scene>(input ? live::mesh(input, count) : live::shape(id));
        return nullptr;
    } catch (const std::exception& e) {
        live::error = e.what();
        return live::error.c_str();
    }
}

LIVE_API void allocate_field(unsigned bytes) {
    live::scene->allocate(bytes);
}

LIVE_API void build_grid(unsigned bytes) {
    live::scene->uniform(bytes);
}

LIVE_API const unsigned char* field_data() {
    return live::scene->field->data();
}

LIVE_API unsigned field_size() {
    return live::scene->field->payload_bytes();
}

LIVE_API const float* grid_data() {
    return live::scene->grid->data();
}

LIVE_API unsigned resolution() {
    return live::scene->grid->resolution();
}

LIVE_API double mean_error(int uniform) {
    const auto& s = *live::scene;
    double sum = 0;
    for (const auto& sample : s.probes) {
        const auto v = uniform ? s.grid->query(sample.point) : s.field->query(sample.point);
        sum += std::abs(v - sample.distance);
    }
    return sum / s.probes.size();
}
