#pragma once

// The fluxes through the faces between cells, built from the weighted points that QMOMKit reconstructs for each cell. Nothing in this file calls
// QMOMKit: main() fills a CellFluxData for each cell from the state that QMOMKit creates.

#include "cases.hpp"

#include <cstddef>
#include <vector>

namespace cqmom_transport
{

// The weighted points (d, u) of a cell. An empty cell, whose M_{0,0} is below QMOMKit's cutoff, has no weighted points and contributes nothing to the
// fluxes.
struct CellFluxData
{
    std::vector<double> weights;
    std::vector<double> sizes;
    std::vector<double> velocities;
};

// The largest |u| of the weighted points of a cell, or zero for an empty cell.
double largest_speed(const CellFluxData& cell);

// The kinetic flux of the moments M_{k,l} with the exponents `exponents` through the face between the cells `left` and `right` (Desjardins, Fox &
// Villedieu 2008). The weighted points of the left cell that move to the right, and those of the right cell that move to the left, carry their
// moments through the face: a weight w at the size d and the velocity u carries w u d^k u^l as the flux of M_{k,l}.
std::vector<double> kinetic_flux(const CellFluxData& left, const CellFluxData& right, const MomentExponents& exponents);

} // namespace cqmom_transport
