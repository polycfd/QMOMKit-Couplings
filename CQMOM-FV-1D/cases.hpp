#pragma once

// The cases and the mesh: the groups of particles at t = 0, the Courant number and the output times of each case, and the cells of the periodic
// unit interval.

#include "settings.hpp"

#include <cstddef>
#include <vector>

namespace cqmom_transport
{

// The exponents (k, l) of the moments M_{k,l} of d^k u^l that every cell stores, in the order of QMOMKit's moment layout.
using MomentExponents = std::vector<std::vector<std::size_t>>;

// The value d^k u^l for the exponents (k, l).
double monomial(double d, double u, const std::vector<std::size_t>& exponents);

// A group of particles that at t = 0 fills the interval [left, right] with the number density `density`. All its particles have the size `size`, and
// their velocities are normally distributed around `velocity` with the standard deviation `width`.
struct Population
{
    double left;
    double right;
    double density;
    double size;
    double velocity;
    double width;
};

struct Problem
{
    std::size_t cells = 0;
    double courant = 0.0;
    std::vector<double> output_times;
    std::vector<Population> populations;
};

// The case named in the settings, with the number of cells overridden by the settings when given.
Problem make_problem(const Settings& settings);

// Cells of width h over the periodic unit interval, numbered from x = 0.
struct Mesh
{
    explicit Mesh(const Problem& problem);

    std::size_t cells;
    double h;

    // The center of a cell.
    [[nodiscard]] double x(std::size_t cell) const;

    // The neighbors of a cell on its left and on its right. The boundaries wrap around.
    [[nodiscard]] std::size_t left_neighbor(std::size_t cell) const;
    [[nodiscard]] std::size_t right_neighbor(std::size_t cell) const;
};

} // namespace cqmom_transport
