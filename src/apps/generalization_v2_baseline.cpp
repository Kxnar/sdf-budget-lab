#include "generalization_driver.hpp"

int main(int argc, char** argv) {
    return sdf::bench::run_generalization(argc, argv,
                                          sdf::bench::GeneralizationProtocol::segmented);
}
