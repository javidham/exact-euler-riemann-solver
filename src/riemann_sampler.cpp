#include "ideal_euler/riemann_sampler.hpp"
#include "ideal_euler/wave.hpp"
#include <cmath>

ideal_euler::PrimitiveState
ideal_euler::RiemannSampler::sample(const RiemannSolution& solution,
                                    Real xi) const
{
    Real rho_L_star = solution.rho_L_star;
    Real rho_R_star = solution.rho_R_star;
    Real u_star = solution.u_star;
    Real p_star = solution.p_star;

    Real thresh1, thresh2, thresh3, thresh4, thresh5;

    thresh3 = u_star;

    if (solution.left_wave.kind == WaveKind::Rarefaction)
    {
        thresh1 = solution.left_wave.head_speed;
        thresh2 = solution.left_wave.tail_speed;
    }
    else
    {
        thresh1 = solution.left_wave.speed;
        thresh2 = solution.left_wave.speed;
    }

    if (solution.right_wave.kind == WaveKind::Rarefaction)
    {
        thresh4 = solution.right_wave.tail_speed;
        thresh5 = solution.right_wave.head_speed;
    }
    else
    {
        thresh4 = solution.right_wave.speed;
        thresh5 = solution.right_wave.speed;
    }

    if (xi < thresh1)
        return solution.W_L;
    else if (xi < thresh2)
        return eval_rarefaction(xi, solution.W_L, Side::Left, solution.gamma);
    else if (xi < thresh3)
        return {rho_L_star, u_star, p_star};
    else if (xi < thresh4)
        return {rho_R_star, u_star, p_star};
    else if (xi < thresh5)
        return eval_rarefaction(xi, solution.W_R, Side::Right, solution.gamma);
    else
        return solution.W_R;
}

ideal_euler::PrimitiveState ideal_euler::RiemannSampler::eval_rarefaction(
    Real xi, const PrimitiveState& W_K, Side side, Real g) const
{
    auto [rho_K, u_K, p_K] = W_K;

    Real a_K = std::sqrt(g * p_K / rho_K);

    Real sign = side == Side::Left ? 1.0 : -1.0;

    Real c1 = (g + 1);
    Real c2 = (g - 1);
    Real c3 = c2 / c1;
    Real c4 = Real(2) / c1;
    Real c5 = Real(2) / c2;

    Real rho = rho_K * std::pow(c4 + sign * (c3 / a_K) * (u_K - xi), c5);

    Real u = c4 * (sign * a_K + u_K / c5 + xi);

    Real p = p_K * std::pow(c4 + sign * (c3 / a_K) * (u_K - xi), c5 * g);

    return {rho, u, p};
}
