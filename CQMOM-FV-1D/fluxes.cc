#include "fluxes.hpp"

#include <algorithm>
#include <cmath>

namespace cqmom_transport
{

double largest_speed(const CellFluxData& cell)
{
    double speed = 0.0;
    for (const double velocity : cell.velocities)
    {
        speed = std::max(speed, std::abs(velocity));
    }
    return speed;
}

std::vector<double> kinetic_flux(const CellFluxData& left, const CellFluxData& right, const MomentExponents& exponents)
{
    std::vector<double> flux(exponents.size(), 0.0);
    // Adds the moments that the weighted points of `cell` carry through the face, for the points whose velocity has the sign `sign`.
    const auto add_points_moving = [&](const CellFluxData& cell, const double sign)
    {
        for (std::size_t p = 0; p < cell.weights.size(); ++p)
        {
            const double u = cell.velocities[p];
            if (sign * u <= 0.0)
            {
                continue;
            }
            for (std::size_t m = 0; m < exponents.size(); ++m)
            {
                flux[m] += cell.weights[p] * u * monomial(cell.sizes[p], u, exponents[m]);
            }
        }
    };
    add_points_moving(left, 1.0);
    add_points_moving(right, -1.0);
    return flux;
}

} // namespace cqmom_transport
