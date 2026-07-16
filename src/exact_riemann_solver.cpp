#include "ideal_euler/exact_riemann_solver.hpp"
#include "ideal_euler/positive_newton_raphson_solver.hpp"
#include "ideal_euler/riemann_solution.hpp"
#include "ideal_euler/state.hpp"
#include "ideal_euler/wave.hpp"

#include <cmath>

ideal_euler::RiemannSolution
ideal_euler::ExactRiemannSolver::solve(const PrimitiveState& left,
                                       const PrimitiveState& right) const
{
    RiemannSolution soln{.gamma = options_.gamma, .W_L = left, .W_R = right};

    soln.p_star = calc_p_star(left, right);

    soln.u_star = calc_u_star(soln.p_star, left, right);

    soln.rho_L_star = calc_rho_star(left.rho, left.p, soln.p_star);

    soln.rho_R_star = calc_rho_star(right.rho, right.p, soln.p_star);

    soln.left_wave =
        det_wave(soln.rho_L_star, soln.u_star, soln.p_star, left, Side::Left);

    soln.right_wave =
        det_wave(soln.rho_R_star, soln.u_star, soln.p_star, right, Side::Right);

    return soln;
}

ideal_euler::Real
ideal_euler::ExactRiemannSolver::func_f_K(Real p,
                                          const PrimitiveState& W_K) const
{
    Real g = options_.gamma;
    auto [rho_K, u_K, p_K] = W_K;

    if (p > p_K)
    {
        Real A_K = Real(2) / ((g + 1) * rho_K);
        Real B_K = p_K * (g - 1) / (g + 1);

        return (p - p_K) * std::sqrt(A_K / (p + B_K));
    }
    else
    {
        Real c1 = Real(2) * std::sqrt(g * p_K / rho_K) / (g - 1);
        Real c2 = (g - 1) / (Real(2) * g);

        return c1 * (std::pow(p / p_K, c2) - 1);
    }
}

ideal_euler::Real
ideal_euler::ExactRiemannSolver::func_fp_K(Real p,
                                           const PrimitiveState& W_K) const
{
    Real g = options_.gamma;
    auto [rho_K, u_K, p_K] = W_K;

    if (p > p_K)
    {
        Real A_K = Real(2) / ((g + 1) * rho_K);
        Real B_K = p_K * (g - 1) / (g + 1);

        return (1 - (p - p_K) / (Real(2) * (p + B_K))) *
               std::sqrt(A_K / (p + B_K));
    }
    else
    {
        Real c1 = Real(1) / std::sqrt(g * p_K * rho_K);
        Real c2 = -(g + 1) / (Real(2) * g);

        return c1 * std::pow(p / p_K, c2);
    }
}

ideal_euler::Real
ideal_euler::ExactRiemannSolver::func_f(Real p, const PrimitiveState& W_L,
                                        const PrimitiveState& W_R) const
{
    return func_f_K(p, W_L) + func_f_K(p, W_R) + W_R.u - W_L.u;
}

ideal_euler::Real
ideal_euler::ExactRiemannSolver::func_fp(Real p, const PrimitiveState& W_L,
                                         const PrimitiveState& W_R) const
{
    return func_fp_K(p, W_L) + func_fp_K(p, W_R);
}

ideal_euler::Wave
ideal_euler::ExactRiemannSolver::det_wave(Real rho_star, Real u_star,
                                          Real p_star, const PrimitiveState& W,
                                          Side side) const
{
    Wave wave{.side = side};

    Real g = options_.gamma;

    auto [rho, u, p] = W;

    Real a = std::sqrt(g * p / rho);

    int sign = static_cast<int>(side);

    if (p_star > p)
    {
        wave.kind = WaveKind::Shock;

        Real expr =
            (g + 1) * p_star / (Real(2) * g * p) + (g - 1) / (Real(2) * g);

        wave.speed = u + sign * std::sqrt(expr);
    }
    else
    {
        wave.kind = WaveKind::Rarefaction;

        Real a_star = std::sqrt(g * p_star / rho_star);

        wave.head_speed = u + sign * a;

        wave.tail_speed = u_star + sign * a_star;
    }

    return wave;
}

ideal_euler::Real
ideal_euler::ExactRiemannSolver::calc_rho_star(Real rho_K, Real p_K,
                                               Real p_star) const
{
    if (p_star > p_K)
    {
        Real c = (options_.gamma - 1) / (options_.gamma + 1);

        Real num = rho_K * ((p_star / p_K) + c);

        Real denom = c * (p_star / p_K) + 1;

        Real rho_star = num / denom;

        return num / denom;
    }
    else
    {
        return rho_K * std::pow(p_star / p_K, Real(1) / options_.gamma);
    }
}

ideal_euler::Real ideal_euler::ExactRiemannSolver::calc_u_star(
    Real p_star, const PrimitiveState& W_L, const PrimitiveState& W_R) const
{
    Real u_star =
        0.5 * (W_L.u + W_R.u + func_f_K(p_star, W_R) - func_f_K(p_star, W_L));

    return u_star;
}

ideal_euler::Real
ideal_euler::ExactRiemannSolver::calc_p_star(const PrimitiveState& W_L,
                                             const PrimitiveState& W_R) const
{
    PStarGuess p_star_guess = calc_p_star_guess(W_L, W_R);

    if (p_star_guess.type == PStarGuessType::Exact)
        return p_star_guess.guess;

    PositiveNewtonRaphsonSolver nr_solver({options_.tol, options_.max_iter});

    Real p_star =
        nr_solver.solve([&](Real p) { return func_f(p, W_L, W_R); }, [&](Real p)
                        { return func_fp(p, W_L, W_R); }, p_star_guess.guess);

    return p_star;
}

ideal_euler::ExactRiemannSolver::PStarGuess
ideal_euler::ExactRiemannSolver::calc_p_star_guess(
    const PrimitiveState& W_L, const PrimitiveState& W_R) const
{
    Real p_min = std::min(W_L.p, W_R.p);
    Real p_max = std::max(W_L.p, W_R.p);

    Real f_min = func_f(p_min, W_L, W_R);
    Real f_max = func_f(p_max, W_L, W_R);

    if (f_min > 0 && f_max > 0)
        return {calc_p_star_TR(W_L, W_R), PStarGuessType::Exact};
    else if (f_min < 0 && f_max < 0)
        return {calc_p_star_TS(W_L, W_R), PStarGuessType::Approx};
    else
        return {0.5 * (W_L.p + W_R.p), PStarGuessType::Approx};
}

ideal_euler::Real
ideal_euler::ExactRiemannSolver::calc_p_star_TR(const PrimitiveState& W_L,
                                                const PrimitiveState& W_R) const
{
    Real g = options_.gamma;

    auto [rho_L, u_L, p_L] = W_L;
    auto [rho_R, u_R, p_R] = W_R;

    Real a_L = std::sqrt(g * p_L / rho_L);
    Real a_R = std::sqrt(g * p_R / rho_R);

    Real c = (g - 1) / (Real(2) * g);

    Real num = a_L + a_R - 0.5 * (g - 1) * (u_R - u_L);
    Real denom = a_L / std::pow(p_L, c) + a_R / std::pow(p_R, c);

    return std::pow(num / denom, Real(1) / c);
}

ideal_euler::Real
ideal_euler::ExactRiemannSolver::calc_p_star_PV(const PrimitiveState& W_L,
                                                const PrimitiveState& W_R) const
{
    Real g = options_.gamma;

    auto [rho_L, u_L, p_L] = W_L;
    auto [rho_R, u_R, p_R] = W_R;

    Real a_L = std::sqrt(g * p_L / rho_L);
    Real a_R = std::sqrt(g * p_R / rho_R);

    Real p_PV =
        0.5 * (p_L + p_R) - 0.125 * (u_R - u_L) * (rho_L + rho_R) * (a_L + a_R);

    return std::max(options_.tol, p_PV);
}

ideal_euler::Real
ideal_euler::ExactRiemannSolver::calc_p_star_TS(const PrimitiveState& W_L,
                                                const PrimitiveState& W_R) const
{
    Real g = options_.gamma;

    auto [rho_L, u_L, p_L] = W_L;
    auto [rho_R, u_R, p_R] = W_R;

    Real p_hat = calc_p_star_PV(W_L, W_R);

    Real A_L = Real(2) / ((g + 1) * rho_L);
    Real B_L = p_L * (g - 1) / (g + 1);

    Real A_R = Real(2) / ((g + 1) * rho_R);
    Real B_R = p_R * (g - 1) / (g + 1);

    Real g_L = std::sqrt(A_L / (p_hat + B_L));
    Real g_R = std::sqrt(A_R / (p_hat + B_R));

    Real p_TS = (g_L * p_L + g_R * p_R - u_R + u_L) / (g_L + g_R);

    return std::max(options_.tol, p_TS);
}