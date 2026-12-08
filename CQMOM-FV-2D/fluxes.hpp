#pragma once

// The fluxes through the faces between cells, built from the weighted points that QMOMKit reconstructs for each cell. Nothing in this file calls
// QMOMKit: main() fills a CellFluxData for each cell from the state that QMOMKit creates.

#include "cases.hpp"

#include <cstddef>
#include <vector>

namespace cqmom_transport
{

// The weighted points of a cell. velocities[d][p] is the velocity component d, 0 for u and 1 for v, of the weighted point p. An empty cell, whose
// M_{0,0} is below QMOMKit's cutoff, has no weighted points and contributes nothing to the fluxes.
struct CellFluxData
{
    std::vector<double> weights;
    std::vector<std::vector<double>> velocities;
};

// The largest |u| + |v| of the weighted points of a cell, or zero for an empty cell.
double largest_speed(const CellFluxData& cell);

// The kinetic flux of the moments M_{k,l} with the exponents `exponents` through the face between the cells `lower` and `upper`, which are neighbors
// in the direction `dimension`, 0 for x and 1 for y (Desjardins, Fox & Villedieu 2008). The weighted points of the lower cell that move toward the
// upper cell, and those of the upper cell that move toward the lower cell, carry their moments through the face: a weight w at the velocity (u, v)
// carries w u^k v^l times its velocity component in that direction as the flux of M_{k,l}.
std::vector<double> kinetic_flux(const CellFluxData& lower, const CellFluxData& upper, std::size_t dimension, const MomentExponents& exponents);

} // namespace cqmom_transport
