#pragma once

#include "state.hpp"

namespace ideal_euler
{

enum class Side
{
    Left = -1,
    Right = 1,
};

enum class WaveKind
{
    Shock,
    Rarefaction
};

struct Wave
{
    Side side;
    WaveKind kind;

    // For shocks only
    Real speed = 0.0;

    // For rarefactions only
    Real tail_speed = 0.0;
    Real head_speed = 0.0;
};

} // namespace ideal_euler