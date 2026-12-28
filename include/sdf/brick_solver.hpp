#pragma once
#include "sdf/brick.hpp"

namespace sdf {
struct BrickSolution {
    BrickField field;
    double loss{}, lower_bound{};
    std::size_t states{};
};

struct BrickSolverStats {
    std::size_t nodes{}, oracle_calls{};
    // Brick layouts (one node, one side, all bit depths) fitted and available.
    std::size_t fitted{}, available{};
};

// The same candidates, losses, optimum and payload as BrickTree, brick_allocate
// and BrickField, arranged for changing budgets. A layout is fitted only once
// its size alone no longer proves that the current optimum excludes it, and
// every fit is kept. So the oracle must return the same value for the same point,
// and a non-finite value goes unnoticed where no fit was needed. If two fields
// tie exactly in both size and summed loss, either of them may be returned.
class BrickSolver {
    struct Impl;
    std::unique_ptr<Impl> impl_;

  public:
    BrickSolver(Distance oracle, const Samples& fit, BrickOptions options = {}, Box box = {});
    ~BrickSolver();
    BrickSolver(BrickSolver&&) noexcept;
    BrickSolver& operator=(BrickSolver&&) noexcept;

    // Do the fits that budgets in this range are likely to need, so that later
    // calls to solve() are quick. Never changes a result.
    void prepare(std::size_t smallest, std::size_t largest);

    BrickSolution solve(std::size_t payload_bytes);
    BrickSolverStats stats() const;
};
} // namespace sdf
