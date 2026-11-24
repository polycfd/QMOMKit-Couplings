// cqmomTransport2D
//
// Free transport of the velocity moments M_{k,l} of a number density n(x, y, u, v, t) in two space dimensions, with first-order finite volumes and
// forward Euler, and with the fluxes built from the weighted points that QMOMKit's CQMOM reconstructs:
//
//     dM_{k,l}/dt + dM_{k+1,l}/dx + dM_{k,l+1}/dy = 0,    M_{k,l} = integral of u^k v^l n du dv.
//
// CQMOM reconstructs the velocity component u first and then v for each value of u, from a fixed set of moments M_{k,l} that QMOMKit's moment layout
// lists. In every step, QMOMKit reconstructs the weighted points (u, v) of each cell from these moments, and the kinetic flux of the weighted points
// moves the moments between the cells.
//
// This file holds the time loop and every call to QMOMKit, so that it shows on its own how a host uses CQMOM. Everything from QMOMKit carries the
// prefix qmomkit::. The helpers of this program are in cqmom_transport:
//
//   settings.hpp        the command line
//   cases.hpp           the cases and the mesh
//   exact_solution.hpp  the exact cell averages of the moments
//   fluxes.hpp          the kinetic flux of the weighted points
//   output.hpp          the fields and the summary

#include "cases.hpp"
#include "exact_solution.hpp"
#include "fluxes.hpp"
#include "output.hpp"
#include "settings.hpp"

#include <qmomkit/qmomkit.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <exception>
#include <iostream>
#include <vector>

int main(int argc, char* argv[])
{
    using namespace cqmom_transport;

    try
    {
        const Settings settings = read_settings(argc, argv);
        const Problem problem = make_problem(settings);
        const Mesh mesh(problem);

        // The CQMOM hierarchy of the velocity components u and v with their node counts. The conditioning order {0, 1} reconstructs u first and then
        // v for each value of u. The moment layout lists the moments M_{k,l} that CQMOM reconstructs from, and these are the moments that every cell
        // stores and transports.
        const qmomkit::PhaseSpaceHierarchy hierarchy(settings.node_counts, {0, 1});
        const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
        const MomentExponents exponents = layout.required_indices.to_multi_indices();

        // The moments of every cell. At t = 0, they are the exact cell averages.
        std::vector<std::vector<double>> moments = exact_moments(problem, mesh, 0.0, exponents);

        // The QMOMKit case. It sets the hierarchy and the options of every state created from it, and its own moments are not used. The default
        // options are adaptive: where the moments of a cell support fewer weighted points than the node counts allow, for example because the cell
        // holds fewer velocities, QMOMKit returns fewer weighted points. The moments of one cell are passed to QMOMKit in the layout, of which only
        // the values change from cell to cell.
        qmomkit::CqmomMomentData cell_moments(layout, moments.front());
        qmomkit::CqmomCase case_definition{cell_moments};
        // An adaptive reconstruction accepts weighted points only if the smallest weight of a branch is at least rmin times its largest weight, and
        // otherwise uses fewer points. With the default rmin of 1e-10, the branches of cells where the two blocks meet can hold points of negligible
        // weight far outside the velocities of the particles, which would set the time step. This code therefore accepts no weight below 1 % of the
        // largest weight of its branch.
        case_definition.qmom_options.rmin = 1.0e-2;
        const qmomkit::CqmomPreparedCase cqmom_case(case_definition);

        Output output(settings, problem, mesh, exponents, moments);
        output.write_fields(0.0, moments, exact_moments(problem, mesh, 0.0, exponents));

        double time = 0.0;
        std::size_t next_output = 0;
        std::size_t steps = 0;
        std::vector<CellFluxData> cells(mesh.cells);
        // face_flux[d][cell] is the flux through the lower face of the cell in the direction d, 0 for x and 1 for y.
        std::array<std::vector<std::vector<double>>, 2> face_flux{std::vector<std::vector<double>>(mesh.cells),
                                                                  std::vector<std::vector<double>>(mesh.cells)};

        while (true)
        {
            // 1. QMOMKit: the weighted points of every cell.
            double largest_speed_now = 0.0;
            for (std::size_t cell = 0; cell < mesh.cells; ++cell)
            {
                cells[cell] = CellFluxData{};

                // The state of the moments of the cell, created the way a host creates a state for moments it changed itself. A cell whose M_{0,0} is
                // below QMOMKit's cutoff is empty and has no state, and any other failure stops the run.
                cell_moments.values = moments[cell];
                const qmomkit::CqmomStateCandidate candidate = cqmom_case.state_candidate(cell_moments);
                if (candidate.status == qmomkit::StateCandidateStatus::empty)
                {
                    continue;
                }
                if (!candidate.ok())
                {
                    output.report_qmomkit_failure(time, cell, candidate.message);
                    return 1;
                }
                const qmomkit::CqmomState& state = *candidate.state;

                // The moments of a cell and the weighted points reconstructed from them form one unit, so the moments of the weighted points, which
                // the state stores, replace those of the cell. The transport then changes the moments of the same weighted points that it moves.
                moments[cell] = state.moment_values();

                // The weights of the weighted points, and their velocities: abscissas()[d][p] is the velocity component d of the weighted point p.
                cells[cell].weights = state.quadrature().weights();
                cells[cell].velocities = state.quadrature().abscissas();
                largest_speed_now = std::max(largest_speed_now, largest_speed(cells[cell]));
            }

            // 2. The output at every output time that the moments have reached, and the end of the run after the last one.
            const double nominal_step = problem.courant * mesh.h / largest_speed_now;
            while (next_output < problem.output_times.size() && problem.output_times[next_output] - time <= 1.0e-9 * nominal_step)
            {
                time = problem.output_times[next_output];
                const std::vector<std::vector<double>> exact = exact_moments(problem, mesh, time, exponents);
                output.write_fields(time, moments, exact);
                output.report_output_time(time, moments, exact);
                ++next_output;
            }
            if (next_output == problem.output_times.size())
            {
                break;
            }

            // 3. The time step from the Courant number and the largest |u| + |v| of the weighted points, with the last step ending on the next output
            //    time. The kinetic flux keeps the weights of the weighted points positive while dt (|u| + |v|) / h stays below one.
            const double remaining = problem.output_times[next_output] - time;
            const double dt = remaining < nominal_step * (1.0 + 1.0e-9) ? remaining : nominal_step;

            // 4. The flux through the lower face of every cell in x and in y, between the cell and its lower neighbor.
            for (std::size_t d = 0; d < 2; ++d)
            {
                for (std::size_t cell = 0; cell < mesh.cells; ++cell)
                {
                    face_flux[d][cell] = kinetic_flux(cells[mesh.lower_neighbor(cell, d)], cells[cell], d, exponents);
                }
            }

            // 5. Forward Euler. Each face flux leaves one cell and enters the other, so the transport is conservative.
            for (std::size_t cell = 0; cell < mesh.cells; ++cell)
            {
                for (std::size_t d = 0; d < 2; ++d)
                {
                    const std::vector<double>& lower_face = face_flux[d][cell];
                    const std::vector<double>& upper_face = face_flux[d][mesh.upper_neighbor(cell, d)];
                    for (std::size_t m = 0; m < exponents.size(); ++m)
                    {
                        moments[cell][m] -= dt / mesh.h * (upper_face[m] - lower_face[m]);
                    }
                }
            }

            time += dt;
            ++steps;
        }

        output.report_final(steps);
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
