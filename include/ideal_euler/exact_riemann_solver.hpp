#pragma once

#include "riemann_solution.hpp"
#include "state.hpp"

namespace ideal_euler
{

class ExactRiemannSolver
{
public:
    struct Options
    {
        Real gamma = 1.4;
        Real tol = 1e-6;
        int max_iter = 50;
    };

    enum class PStarGuessType
    {
        Exact,
        Approx
    };

    struct PStarGuess
    {
        Real guess;
        PStarGuessType type;
    };

    ExactRiemannSolver() = default;

    explicit ExactRiemannSolver(const Options& options) : options_{options} {}

    RiemannSolution solve(const PrimitiveState& left,
                          const PrimitiveState& right) const;

    Real func_f_K(Real p, const PrimitiveState& W_K) const;

    Real func_fp_K(Real p, const PrimitiveState& W_K) const;

    Real func_f(Real p, const PrimitiveState& W_L,
                const PrimitiveState& W_R) const;

    Real func_fp(Real p, const PrimitiveState& W_L,
                 const PrimitiveState& W_R) const;

    Wave det_wave(Real rho_star, Real u_star, Real p_star,
                  const PrimitiveState& W, Side side) const;

    Real calc_rho_star(Real rho_K, Real p_K, Real p_star) const;

    Real calc_u_star(Real p_star, const PrimitiveState& W_L,
                     const PrimitiveState& W_R) const;

    Real calc_p_star(const PrimitiveState& W_L,
                     const PrimitiveState& W_R) const;

    PStarGuess calc_p_star_guess(const PrimitiveState& W_L,
                                 const PrimitiveState& W_R) const;

    Real calc_p_star_TR(const PrimitiveState& W_L,
                        const PrimitiveState& W_R) const;

    Real calc_p_star_PV(const PrimitiveState& W_L,
                        const PrimitiveState& W_R) const;

    Real calc_p_star_TS(const PrimitiveState& W_L,
                        const PrimitiveState& W_R) const;

private:
    Options options_;
};

} // namespace ideal_euler