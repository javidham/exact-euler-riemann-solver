#pragma once

#include "state.hpp"

#include <functional>

namespace ideal_euler
{

class PositiveNewtonRaphsonSolver
{
public:
    struct Options
    {
        Real tol = 1e-6;
        int max_iter = 50;
    };

    PositiveNewtonRaphsonSolver() = default;

    explicit PositiveNewtonRaphsonSolver(const Options& options)
        : options_(options)
    {
    }

    Real solve(const std::function<Real(Real)>& function,
               const std::function<Real(Real)>& derivative,
               Real initial_guess) const;

private:
    Options options_;
};

} // namespace ideal_euler