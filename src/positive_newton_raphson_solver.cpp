#include "ideal_euler/positive_newton_raphson_solver.hpp"

#include <cmath>
#include <stdexcept>

using pnrs = ideal_euler::PositiveNewtonRaphsonSolver;

ideal_euler::Real pnrs::solve(const std::function<Real(Real)>& function,
                              const std::function<Real(Real)>& derivative,
                              Real initial_guess) const
{
    Real x_km1 = initial_guess;
    Real y_km1 = std::log(x_km1);

    auto is_changed = [&](Real x_new, Real x_old) -> bool {
        return Real(2) * std::fabs(x_new - x_old) / (x_new + x_old) >
               options_.tol;
    };

    auto advance = [&](Real y)
    {
        Real x = std::exp(y);
        return y - function(x) / (x * derivative(x));
    };

    for (int i = 0; i < options_.max_iter; ++i)
    {
        Real y_k = advance(y_km1);
        Real x_k = std::exp(y_k);

        if (!is_changed(x_k, x_km1))
            return x_k;

        x_km1 = x_k;
        y_km1 = y_k;
    }

    throw std::runtime_error("PositiveNewtonRaphsonSolver::solve: "
                             "Newton-Raphson method did not converge.");
}