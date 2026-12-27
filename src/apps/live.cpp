#include "live_scene.hpp"
#include <emscripten.h>
#define LIVE_API extern "C" EMSCRIPTEN_KEEPALIVE

// Runs in the worker, so the page hears about a long fit while it is running.
EM_JS(void, report_progress, (double done), { postMessage({type : "progress", done}); });

namespace {
// Built-in objects stay fitted after their first use, as does the last import.
std::map<unsigned, std::unique_ptr<live::Scene>> scenes;
live::Scene* scene = nullptr;
std::string error;
live::Measures measures[2];
} // namespace

LIVE_API const char* fit_scene(unsigned id, const double* input, unsigned count) {
    try {
        auto& slot = scenes[id];
        if (!slot || input) {
            // Assigned only on success. A rejected mesh leaves the last one in place.
            slot = std::make_unique<live::Scene>(input ? live::mesh(input, count) : live::shape(id),
                                                 id, report_progress);
        }
        scene = slot.get();
        return nullptr;
    } catch (const std::exception& e) {
        error = e.what();
        return error.c_str();
    }
}

LIVE_API void allocate_field(unsigned bytes) {
    scene->field->allocate(bytes);
}

LIVE_API void build_grid(unsigned bytes) {
    scene->uniform(bytes);
}

LIVE_API int prepare_grid() {
    return scene && scene->prepare_grid();
}

LIVE_API const unsigned char* field_data() {
    return scene->field->data();
}

LIVE_API unsigned field_size() {
    return scene->field->size();
}

LIVE_API unsigned field_cells() {
    return scene->field->cells();
}

LIVE_API const unsigned char* grid_data() {
    return scene->grid->data().data();
}

LIVE_API unsigned grid_size() {
    return scene->grid->data().size();
}

LIVE_API unsigned grid_side() {
    return scene->grid->resolution();
}

LIVE_API unsigned centre_count() {
    return scene->centres.size();
}

LIVE_API void measure() {
    measures[0] = scene->measure(*scene->field);
    measures[1] = scene->measure(*scene->grid);
}

LIVE_API double volume_error(int grid) {
    return measures[grid].volume;
}

LIVE_API double near_error(int grid) {
    return measures[grid].near;
}

LIVE_API unsigned centres_inside(int grid) {
    return measures[grid].inside;
}
