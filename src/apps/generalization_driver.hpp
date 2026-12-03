#pragma once

namespace sdf::bench {
enum class GeneralizationProtocol { sampled, segmented };
int run_generalization(int argc, char** argv, GeneralizationProtocol protocol);
} // namespace sdf::bench
