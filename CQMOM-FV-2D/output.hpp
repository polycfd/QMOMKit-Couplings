#pragma once

// The output of a run: the fields of the moments at the output times, and the summary lines, which the run prints and writes to a file.

#include "cases.hpp"
#include "settings.hpp"

#include <array>
#include <chrono>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

namespace cqmom_transport
{

class Output
{
public:
    // Creates the directory <output>/<case>/ and the summary file, reports the settings of the run and starts its clock. The initial moments give the
    // total M_{0,0} that later output times compare with.
    Output(const Settings& settings, const Problem& problem, const Mesh& mesh, const MomentExponents& exponents,
           const std::vector<std::vector<double>>& initial_moments);

    // Writes the moments M_{0,0}, M_{1,0} and M_{0,1} of every cell, as computed and exact, into N<Nu>x<Nv>_t<time>.txt, with the columns x and y
    // first, and into N<Nu>x<Nv>_t<time>.vtk for ParaView. N<Nu>x<Nv>.vtk.series lists the VTK files of the run with their times.
    void write_fields(double time, const std::vector<std::vector<double>>& moments, const std::vector<std::vector<double>>& exact);

    // Reports at an output time the relative L1 errors of M_{0,0}, M_{1,0} and M_{0,1}, and the relative change of the total M_{0,0}.
    void report_output_time(double time, const std::vector<std::vector<double>>& moments, const std::vector<std::vector<double>>& exact);

    // Reports the number of steps and the run time.
    void report_final(std::size_t steps);

    // Reports that QMOMKit could not create the state of a cell, with QMOMKit's message, on the error stream and in the summary file.
    void report_qmomkit_failure(double time, std::size_t cell, const std::string& message);

private:
    void report(const std::string& line);
    [[nodiscard]] double total_m00(const std::vector<std::vector<double>>& moments) const;

    std::filesystem::path directory_;
    std::string label_;
    const Mesh& mesh_;
    // The positions of M_{0,0}, M_{1,0} and M_{0,1} among the moments of a cell.
    std::array<std::size_t, 3> written_;
    double initial_m00_;
    std::chrono::steady_clock::time_point start_;
    std::ofstream summary_;
    // The VTK files written so far, with their times.
    std::vector<std::pair<std::string, double>> vtk_files_;
};

} // namespace cqmom_transport
