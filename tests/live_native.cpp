// Generate independent native buffers and reference queries for the browser checks.
#include "../src/apps/live_scene.hpp"
#include <fstream>

int main(int argc, char** argv) {
    if (argc < 4) {
        return 1;
    }
    using namespace live;
    Scene scene(shape(std::stoul(argv[2])));
    for (int i = 3; i < argc; ++i) {
        const auto cap = std::stoul(argv[i]);
        const auto allocation = scene.solver->allocate(cap + sizeof(PackedField));
        const PackedField field(*scene.tree, allocation);
        const UniformGrid grid(scene.reference, cap + sizeof(UniformGrid));
        const auto base = std::string(argv[1]) + "/" + argv[2] + "-" + argv[i];
        auto file = [&](const char* extension) {
            std::ofstream out(base + extension, std::ios::binary);
            out.exceptions(std::ios::badbit | std::ios::failbit);
            return out;
        };
        file(".field").write(reinterpret_cast<const char*>(field.data()), field.payload_bytes());
        const auto n = grid.resolution();
        file(".grid").write(reinterpret_cast<const char*>(grid.data()), n * n * n * sizeof(float));
        auto samples = file(".points");
        for (const auto& s : scene.probes) {
            double row[] = {
                s.point.x,          s.point.y, s.point.z, s.distance, field.query(s.point),
                grid.query(s.point)};
            samples.write(reinterpret_cast<const char*>(row), sizeof(row));
        }
    }
}
