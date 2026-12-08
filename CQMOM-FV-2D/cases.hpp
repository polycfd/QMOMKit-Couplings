#pragma once

// The cases and the mesh: the groups of particles at t = 0, the Courant number and the output times of each case, and the cells of the periodic
// unit square.

#include "settings.hpp"

#include <cstddef>
#include <vector>

namespace cqmom_transport
{

// The exponents (k, l) of the moments M_{k,l} of u^k v^l that every cell stores, in the order of QMOMKit's moment layout.
using MomentExponents = std::vector<std::vector<std::size_t>>;

// The value u^k v^l for the exponents (k, l).
double monomial(double u, double v, const std::vector<std::size_t>& exponents);

// A group of particles that at t = 0 fills the rectangle [x_min, x_max] x [y_min, y_max] with the number density `density`. The velocity components
// of its particles are independent and normally distributed around the mean velocity (u, v), each with the standard deviation `width`.
struct Population
{
    double x_min;
    double x_max;
    double y_min;
    double y_max;
    double density;
    double u;
    double v;
    double width;
};

struct Problem
{
    std::size_t cells_per_side = 0;
    double courant = 0.0;
    std::vector<double> output_times;
    std::vector<Population> populations;
};

// The case named in the settings, with the number of cells overridden by the settings when given.
Problem make_problem(const Settings& settings);

// Square cells of side h over the periodic unit square, numbered row by row: the cell in column i and row j, counted from x = 0 and y = 0, has the
// number i + cells_per_side * j.
struct Mesh
{
    explicit Mesh(const Problem& problem);

    std::size_t cells_per_side;
    std::size_t cells;
    double h;

    // The center of a cell.
    [[nodiscard]] double x(std::size_t cell) const;
    [[nodiscard]] double y(std::size_t cell) const;

    // The neighbor of a cell on its lower and on its upper side in the direction `dimension`, 0 for x and 1 for y. The boundaries wrap around.
    [[nodiscard]] std::size_t lower_neighbor(std::size_t cell, std::size_t dimension) const;
    [[nodiscard]] std::size_t upper_neighbor(std::size_t cell, std::size_t dimension) const;
};

} // namespace cqmom_transport
