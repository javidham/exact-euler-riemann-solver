#pragma once

#include "state.hpp"
#include "wave.hpp"

namespace ideal_euler
{

struct RiemannSolution
{
    Real gamma;

    PrimitiveState W_L;
    Real u_star, p_star;
    Real rho_L_star, rho_R_star;
    PrimitiveState W_R;

    Wave left_wave;
    Wave right_wave;
};

} // namespace ideal_euler