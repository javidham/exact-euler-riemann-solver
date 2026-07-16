#include "ideal_euler/riemann_sampler.hpp"
#include "ideal_euler/state.hpp"
#include <ideal_euler/exact_riemann_solver.hpp>
#include <ideal_euler/riemann_solution.hpp>

#include <fstream>
#include <stdexcept>

int main()
{
    std::ofstream ost{"output.txt"};

    if (!ost)
        throw std::runtime_error("couldn't open file output.txt");

    ideal_euler::PrimitiveState W_L = {1, 0, 1};
    ideal_euler::PrimitiveState W_R = {0.125, 0, 0.1};

    ideal_euler::ExactRiemannSolver solver(
        {.gamma = 1.4, .tol = 1e-6, .max_iter = 50});

    auto soln = solver.solve(W_L, W_R);

    ideal_euler::Real x_min = 0.0;
    ideal_euler::Real x_max = 1.0;
    ideal_euler::Real x0 = (x_min + x_max) / ideal_euler::Real(2);
    ideal_euler::Real time = 0.25;
    int samples = 100;

    ideal_euler::Real dx = (x_max - x_min) / (samples - 1);

    ideal_euler::RiemannSampler sampler;

    for (int i = 0; i < samples; ++i)
    {
        ideal_euler::Real x = x_min + i * dx;
        ideal_euler::Real xi = (x - x0) / time;

        auto soln_pt = sampler.sample(soln, xi);

        ost << soln_pt.rho << ", " << soln_pt.u << ", " << soln_pt.p << '\n';
    }
}