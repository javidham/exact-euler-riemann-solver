#pragma once

#include "riemann_solution.hpp"
#include "state.hpp"

namespace ideal_euler
{

class RiemannSampler
{
public:
    PrimitiveState sample(const RiemannSolution& solution, Real xi) const;

private:
    PrimitiveState eval_rarefaction(Real xi, const PrimitiveState& W_K,
                                    Side side, Real gamma) const;
};

} // namespace ideal_euler