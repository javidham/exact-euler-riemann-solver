cmake_minimum_required(VERSION 3.5)

project(ExactEulerRiemannSolver
    VERSION 0.1.0
    LANGUAGES CXX
)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(solver_core
    src/exact_riemann_solver.cpp
    src/riemann_sampler.cpp
    src/positive_newton_raphson_solver.cpp
)

set_target_properties(solver_core PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
)

target_include_directories(solver_core
    PUBLIC
        ${PROJECT_SOURCE_DIR}/include
)

add_executable(exact_euler_cli
    apps/cli/main.cpp
)

target_link_libraries(exact_euler_cli
    PRIVATE
        solver_core
)