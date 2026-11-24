#include "cases.hpp"

#include <stdexcept>
#include <string>

namespace cqmom_transport
{

double monomial(const double d, const double u, const std::vector<std::size_t>& exponents)
{
    double value = 1.0;
    for (std::size_t k = 0; k < exponents[0]; ++k)
    {
        value *= d;
    }
    for (std::size_t l = 0; l < exponents[1]; ++l)
    {
        value *= u;
    }
    return value;
}

Problem make_problem(const Settings& settings)
{
    Problem problem;
    const std::string& name = settings.case_name;

    // Two blocks of particles of the sizes 1 and 2 that move toward each other with the mean velocities 0.5 and -0.5, as in the case lm-crossing-b
    // of HyQMOM-FV-1D. The velocities of each block are normally distributed around its mean velocity with the standard deviation 0.1. Moved with
    // their mean velocities, the blocks overlap completely in the center of the domain at t = 0.4.
    if (name == "crossing")
    {
        problem.cells = 600;
        problem.courant = 0.9;
        problem.output_times = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8};
        problem.populations = {{0.25, 0.35, 1.0, 1.0, 0.5, 0.1}, {0.65, 0.75, 1.0, 2.0, -0.5, 0.1}};
    }
    else
    {
        throw std::invalid_argument("Unknown case " + name + ".");
    }

    if (settings.cells > 0)
    {
        problem.cells = settings.cells;
    }
    return problem;
}

Mesh::Mesh(const Problem& problem) : cells(problem.cells), h(1.0 / static_cast<double>(problem.cells)) {}

double Mesh::x(const std::size_t cell) const
{
    return (static_cast<double>(cell) + 0.5) * h;
}

std::size_t Mesh::left_neighbor(const std::size_t cell) const
{
    return (cell + cells - 1) % cells;
}

std::size_t Mesh::right_neighbor(const std::size_t cell) const
{
    return (cell + 1) % cells;
}

} // namespace cqmom_transport
