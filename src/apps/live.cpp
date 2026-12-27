// The solver for a visitor's own mesh, as WebAssembly. docs/live/worker.js calls it.
#include "live_scene.hpp"
#include <emscripten.h>
#include <optional>
#define LIVE_API extern "C" EMSCRIPTEN_KEEPALIVE

// Runs in the worker, so the page hears about a long fit while it is running.
EM_JS(void, report_progress, (double done), { postMessage({type : "progress", done}); });

namespace {
std::unique_ptr<live::Scene> scene;
std::optional<live::Solution> solution;
std::string error;
} // namespace

// Returns a message if the mesh is not usable.
LIVE_API const char* fit_mesh(const double* coords, unsigned triangles) {
    try {
        scene = std::make_unique<live::Scene>(live::mesh(coords, triangles), live::mesh_id,
                                              report_progress);
        return nullptr;
    } catch (const std::exception& e) {
        error = e.what();
        return error.c_str();
    }
}

// Returns the JSON record. The two payloads stay valid until the next call.
LIVE_API const char* solve(unsigned budget) {
    solution.emplace(scene->solve(budget));
    return solution->record.c_str();
}

LIVE_API const unsigned char* field_data() {
    return solution->field.payload().data();
}

LIVE_API const unsigned char* grid_data() {
    return solution->grid.payload().data();
}
