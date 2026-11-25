// cqmomTransport1D
//
// Free transport of the moments M_{k,l} of a number density n(x, d, u, t) of particles with the size d and the velocity u in one space dimension,
// with first-order finite volumes and forward Euler, and with the fluxes built from the weighted points that QMOMKit's CQMOM reconstructs:
//
//     dM_{k,l}/dt + dM_{k,l+1}/dx = 0,    M_{k,l} = integral of d^k u^l n dd du.
//
// CQMOM reconstructs the size d first, with classical QMOM, and then the velocity u for each value of d, with classical QMOM or HyQMOM, as the
// QMOMKit configuration file of the run sets. In every step, QMOMKit reconstructs the weighted points (d, u) of each cell from the moments M_{k,l}
// that QMOMKit's moment layout lists, and the kinetic flux of the weighted points moves the moments between the cells.
//
// This file holds the time loop and every call to QMOMKit, so that it shows on its own how a host uses CQMOM. Everything from QMOMKit carries the
// prefix qmomkit::. The helpers of this program are in cqmom_transport:
//
//   settings.hpp        the command line
//   cases.hpp           the cases and the mesh
//   exact_solution.hpp  the exact cell averages of the moments
//   fluxes.hpp          the kinetic flux of the weighted points
//   output.hpp          the profiles and the summary

#include "cases.hpp"
#include "exact_solution.hpp"
#include "fluxes.hpp"
#include "output.hpp"
#include "settings.hpp"

#include <qmomkit/qmomkit.hpp>

#include <algorithm>
#include <cstddef>
#include <exception>
#include <iostream>
#include <utility>
#include <vector>

int main(int argc, char* argv[])
{
    using namespace cqmom_transport;

    try
    {
        const Settings settings = read_settings(argc, argv);
        const Problem problem = make_problem(settings);
        const Mesh mesh(problem);

        // The QMOMKit case from the configuration file: the node counts and the QMOM families of the size d and the velocity u, their conditioning
        // order, which reconstructs d first and then u for each value of d, and the options of the reconstruction. The case sets the hierarchy and
        // the options of every state created from it, and its own initial moments are not used. QMOMKit reports a faulty file with the key and line.
        auto configured_case = qmomkit::config::load_cqmom(settings.configuration);
        if (!configured_case)
        {
            std::cerr << configured_case.error() << '\n';
            return 1;
        }
        qmomkit::CqmomCase case_definition = std::move(configured_case).value();
        // A cell whose M_{0,0} is below the cutoff is empty. The cutoff has no key in the configuration file and is set here, before the case is
        // prepared. The default cutoff of 1e-30 also reconstructs the nearly empty cells that numerical diffusion creates ahead of the blocks. There,
        // a size branch of negligible weight can hold weighted points far outside the velocities of the particles, which would set the time step.
        // With the blocks at M_{0,0} = 1, the cutoff of 1e-10 leaves the emptiest of these cells empty, and cells just above it can still hold such
        // points.
        case_definition.qmom_options.cutoff = 1.0e-10;
        const qmomkit::CqmomPreparedCase cqmom_case(case_definition);

        // The moment layout lists the moments M_{k,l} that CQMOM reconstructs from, and these are the moments that every cell stores and transports.
        // The moments of one cell are passed to QMOMKit in the layout, of which only the values change from cell to cell.
        const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(cqmom_case.hierarchy());
        const MomentExponents exponents = layout.required_indices.to_multi_indices();
        qmomkit::CqmomMomentData cell_moments{layout, {}};

        // The moments of every cell. At t = 0, they are the exact cell averages.
        std::vector<std::vector<double>> moments = exact_moments(problem, mesh, 0.0, exponents);

        Output output(settings, problem, mesh, exponents, moments);
        output.write_profiles(0.0, moments, moments);

        double time = 0.0;
        std::size_t next_output = 0;
        std::size_t steps = 0;
        std::vector<CellFluxData> cells(mesh.cells);
        // face_flux[cell] is the flux through the left face of the cell.
        std::vector<std::vector<double>> face_flux(mesh.cells);

        while (true)
        {
            // 1. QMOMKit: the weighted points of every cell.
            double largest_speed_now = 0.0;
            for (std::size_t cell = 0; cell < mesh.cells; ++cell)
            {
                cells[cell] = CellFluxData{};

                // The state of the moments of the cell, created the way a host creates a state for moments it changed itself. Any failure other than
                // an empty cell stops the run.
                cell_moments.values = moments[cell];
                const qmomkit::CqmomStateCandidate candidate = cqmom_case.state_candidate(cell_moments);
                if (candidate.status == qmomkit::StateCandidateStatus::empty)
                {
                    // An empty cell has no state and no weighted points. It sends no flux and does not limit the time step, and it keeps its moments,
                    // to which the fluxes from its neighbors add, so that the transport stays conservative.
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

                // The weights of the weighted points, and their sizes and velocities: abscissas()[0][p] is the size and abscissas()[1][p] the
                // velocity of the weighted point p.
                cells[cell].weights = state.quadrature().weights();
                cells[cell].sizes = state.quadrature().abscissas()[0];
                cells[cell].velocities = state.quadrature().abscissas()[1];
                largest_speed_now = std::max(largest_speed_now, largest_speed(cells[cell]));
            }

            // 2. The output at every output time that the moments have reached, and the end of the run after the last one.
            const double nominal_step = problem.courant * mesh.h / largest_speed_now;
            while (next_output < problem.output_times.size() && problem.output_times[next_output] - time <= 1.0e-9 * nominal_step)
            {
                time = problem.output_times[next_output];
                const std::vector<std::vector<double>> exact = exact_moments(problem, mesh, time, exponents);
                output.write_profiles(time, moments, exact);
                output.report_output_time(time, moments, exact);
                ++next_output;
            }
            if (next_output == problem.output_times.size())
            {
                break;
            }

            // 3. The time step from the Courant number and the largest |u| of the weighted points, with the last step ending on the next output time.
            //    The kinetic flux keeps the weights of the weighted points positive while dt |u| / h stays below one.
            const double remaining = problem.output_times[next_output] - time;
            const double dt = remaining < nominal_step * (1.0 + 1.0e-9) ? remaining : nominal_step;

            // 4. The flux through the left face of every cell, between the cell and its left neighbor.
            for (std::size_t cell = 0; cell < mesh.cells; ++cell)
            {
                face_flux[cell] = kinetic_flux(cells[mesh.left_neighbor(cell)], cells[cell], exponents);
            }

            // 5. Forward Euler. Each face flux leaves one cell and enters the other, so the transport is conservative.
            for (std::size_t cell = 0; cell < mesh.cells; ++cell)
            {
                const std::vector<double>& left_face = face_flux[cell];
                const std::vector<double>& right_face = face_flux[mesh.right_neighbor(cell)];
                for (std::size_t m = 0; m < exponents.size(); ++m)
                {
                    moments[cell][m] -= dt / mesh.h * (right_face[m] - left_face[m]);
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
