#pragma once

// The exact solution of the cases: every particle keeps its size and its velocity, so the number density at time t is the initial number density
// moved along the velocities, n(x, d, u, t) = n(x - u t, d, u, 0).

#include "cases.hpp"

#include <vector>

namespace cqmom_transport
{

// The exact moments M_{k,l} with the exponents `exponents` at time t, averaged over each cell of the mesh.
std::vector<std::vector<double>> exact_moments(const Problem& problem, const Mesh& mesh, double time, const MomentExponents& exponents);

} // namespace cqmom_transport
