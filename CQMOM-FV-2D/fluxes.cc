#include "fluxes.hpp"

#include <algorithm>
#include <cmath>

namespace cqmom_transport
{

double largest_speed(const CellFluxData& cell)
{
    double speed = 0.0;
    for (std::size_t p = 0; p < cell.weights.size(); ++p)
    {
        speed = std::max(speed, std::abs(cell.velocities[0][p]) + std::abs(cell.velocities[1][p]));
    }
    return speed;
}

std::vector<double> kinetic_flux(const CellFluxData& lower, const CellFluxData& upper, const std::size_t dimension, const MomentExponents& exponents)
{
    std::vector<double> flux(exponents.size(), 0.0);
    // Adds the moments that the weighted points of `cell` carry through the face, for the points whose velocity component in the direction of the
    // face has the sign `sign`.
    const auto add_points_moving = [&](const CellFluxData& cell, const double sign)
    {
        for (std::size_t p = 0; p < cell.weights.size(); ++p)
        {
            const double speed = cell.velocities[dimension][p];
            if (sign * speed <= 0.0)
            {
                continue;
            }
            for (std::size_t m = 0; m < exponents.size(); ++m)
            {
                flux[m] += cell.weights[p] * speed * monomial(cell.velocities[0][p], cell.velocities[1][p], exponents[m]);
            }
        }
    };
    add_points_moving(lower, 1.0);
    add_points_moving(upper, -1.0);
    return flux;
}

} // namespace cqmom_transport
