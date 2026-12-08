#include "cases.hpp"

#include <stdexcept>
#include <string>

namespace cqmom_transport
{

double monomial(const double u, const double v, const std::vector<std::size_t>& exponents)
{
    double value = 1.0;
    for (std::size_t k = 0; k < exponents[0]; ++k)
    {
        value *= u;
    }
    for (std::size_t l = 0; l < exponents[1]; ++l)
    {
        value *= v;
    }
    return value;
}

Problem make_problem(const Settings& settings)
{
    Problem problem;
    const std::string& name = settings.case_name;

    // Two square blocks of particles whose mean velocities (1, 0.5) and (-0.5, 1) cross at right angles. The velocity components of each block are
    // normally distributed around its mean velocity with the standard deviation 0.1. Moved with their mean velocities, the blocks overlap completely
    // in the center of the domain at t = 0.3.
    if (name == "crossing")
    {
        problem.cells_per_side = 100;
        problem.courant = 0.9;
        problem.output_times = {0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6};
        problem.populations = {{0.1, 0.3, 0.25, 0.45, 1.0, 1.0, 0.5, 0.1}, {0.55, 0.75, 0.1, 0.3, 1.0, -0.5, 1.0, 0.1}};
    }
    else
    {
        throw std::invalid_argument("Unknown case " + name + ".");
    }

    if (settings.cells_per_side > 0)
    {
        problem.cells_per_side = settings.cells_per_side;
    }
    return problem;
}

Mesh::Mesh(const Problem& problem)
    : cells_per_side(problem.cells_per_side), cells(problem.cells_per_side * problem.cells_per_side),
      h(1.0 / static_cast<double>(problem.cells_per_side))
{
}

double Mesh::x(const std::size_t cell) const
{
    return (static_cast<double>(cell % cells_per_side) + 0.5) * h;
}

double Mesh::y(const std::size_t cell) const
{
    return (static_cast<double>(cell / cells_per_side) + 0.5) * h;
}

std::size_t Mesh::lower_neighbor(const std::size_t cell, const std::size_t dimension) const
{
    const std::size_t n = cells_per_side;
    const std::size_t i = cell % n;
    const std::size_t j = cell / n;
    return dimension == 0 ? (i + n - 1) % n + n * j : i + n * ((j + n - 1) % n);
}

std::size_t Mesh::upper_neighbor(const std::size_t cell, const std::size_t dimension) const
{
    const std::size_t n = cells_per_side;
    const std::size_t i = cell % n;
    const std::size_t j = cell / n;
    return dimension == 0 ? (i + 1) % n + n * j : i + n * ((j + 1) % n);
}

} // namespace cqmom_transport
