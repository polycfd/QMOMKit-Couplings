#include "output.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <locale>
#include <sstream>

namespace cqmom_transport
{

namespace
{

const std::array<const char*, 3> written_names = {"m00", "m10", "m01"};

std::string time_label(const double time)
{
    std::ostringstream label;
    label << std::fixed << std::setprecision(3) << time;
    return label.str();
}

// The position of M_{k,l} among the moments of a cell.
std::size_t position_of(const MomentExponents& exponents, const std::size_t k, const std::size_t l)
{
    const std::vector<std::size_t> wanted{k, l};
    return static_cast<std::size_t>(std::find(exponents.begin(), exponents.end(), wanted) - exponents.begin());
}

// The relative L1 error of the moment at position m over the cells, normalized by the L1 norm of `exact`.
double relative_error(const std::vector<std::vector<double>>& moments, const std::vector<std::vector<double>>& exact, const std::size_t m)
{
    double difference = 0.0;
    double norm = 0.0;
    for (std::size_t cell = 0; cell < moments.size(); ++cell)
    {
        difference += std::abs(moments[cell][m] - exact[cell][m]);
        norm += std::abs(exact[cell][m]);
    }
    return difference / norm;
}

} // namespace

Output::Output(const Settings& settings, const Problem& problem, const Mesh& mesh, const MomentExponents& exponents,
               const std::vector<std::vector<double>>& initial_moments)
    : directory_(settings.output / settings.case_name), label_(run_label(settings)), mesh_(mesh),
      written_{position_of(exponents, 0, 0), position_of(exponents, 1, 0), position_of(exponents, 0, 1)}, initial_m00_(total_m00(initial_moments)),
      start_(std::chrono::steady_clock::now())
{
    std::filesystem::create_directories(directory_);
    summary_.open(directory_ / (label_ + "_summary.txt"));
    summary_.imbue(std::locale::classic());
    summary_ << std::setprecision(6);

    std::ostringstream line;
    line << "case " << settings.case_name << ", N = " << settings.node_counts[0] << " x " << settings.node_counts[1] << ", " << exponents.size()
         << " moments per cell, " << mesh.cells_per_side << " x " << mesh.cells_per_side << " cells, h = " << mesh.h << ", Courant number "
         << problem.courant;
    report(line.str());
}

void Output::write_fields(const double time, const std::vector<std::vector<double>>& moments, const std::vector<std::vector<double>>& exact)
{
    const std::string name = label_ + "_t" + time_label(time);
    const std::array<const std::vector<std::vector<double>>*, 2> sources{&moments, &exact};
    const std::array<std::string, 2> prefixes{"", "exact_"};

    // The text file, with one line per cell.
    std::ofstream text(directory_ / (name + ".txt"));
    text.imbue(std::locale::classic());
    text << std::setprecision(10) << "# x y";
    for (const std::string& prefix : prefixes)
    {
        for (const char* written_name : written_names)
        {
            text << ' ' << prefix << written_name;
        }
    }
    text << '\n';
    for (std::size_t cell = 0; cell < mesh_.cells; ++cell)
    {
        text << mesh_.x(cell) << ' ' << mesh_.y(cell);
        for (const std::vector<std::vector<double>>* source : sources)
        {
            for (const std::size_t m : written_)
            {
                text << ' ' << (*source)[cell][m];
            }
        }
        text << '\n';
    }

    // The legacy VTK file, with the same moments as cell data of the uniform grid of the cells. The cells are numbered in x first, as VTK expects.
    std::ofstream vtk(directory_ / (name + ".vtk"));
    vtk.imbue(std::locale::classic());
    vtk << std::setprecision(10);
    vtk << "# vtk DataFile Version 3.0\n"
        << "cqmomTransport2D " << label_ << ", t = " << time << "\nASCII\nDATASET STRUCTURED_POINTS\n"
        << "DIMENSIONS " << mesh_.cells_per_side + 1 << ' ' << mesh_.cells_per_side + 1 << " 1\n"
        << "ORIGIN 0 0 0\nSPACING " << mesh_.h << ' ' << mesh_.h << " 1\nCELL_DATA " << mesh_.cells << '\n';
    for (std::size_t s = 0; s < sources.size(); ++s)
    {
        for (std::size_t i = 0; i < written_.size(); ++i)
        {
            vtk << "SCALARS " << prefixes[s] << written_names[i] << " double 1\nLOOKUP_TABLE default\n";
            for (std::size_t cell = 0; cell < mesh_.cells; ++cell)
            {
                vtk << (*sources[s])[cell][written_[i]] << '\n';
            }
        }
    }

    // The series file lists every VTK file of the run with its time, so that ParaView opens them as one time series. It is written again at every
    // output time, so that it is complete even when a run stops.
    vtk_files_.emplace_back(name + ".vtk", time);
    std::ofstream series(directory_ / (label_ + ".vtk.series"));
    series.imbue(std::locale::classic());
    series << "{\n  \"file-series-version\" : \"1.0\",\n  \"files\" : [\n";
    for (std::size_t f = 0; f < vtk_files_.size(); ++f)
    {
        series << "    { \"name\" : \"" << vtk_files_[f].first << "\", \"time\" : " << vtk_files_[f].second << " }"
               << (f + 1 < vtk_files_.size() ? "," : "") << '\n';
    }
    series << "  ]\n}\n";
}

void Output::report_output_time(const double time, const std::vector<std::vector<double>>& moments, const std::vector<std::vector<double>>& exact)
{
    std::ostringstream line;
    line << "t = " << time_label(time) << ": relative L1 error";
    for (std::size_t i = 0; i < written_.size(); ++i)
    {
        line << (i == 0 ? " " : ", ") << written_names[i] << ' ' << relative_error(moments, exact, written_[i]);
    }
    line << "; relative change of the total m00 " << (total_m00(moments) - initial_m00_) / initial_m00_;
    report(line.str());
}

void Output::report_final(const std::size_t steps)
{
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
    std::ostringstream line;
    line << steps << " steps, " << seconds << " s";
    report(line.str());
}

void Output::report_qmomkit_failure(const double time, const std::size_t cell, const std::string& message)
{
    std::ostringstream reason;
    reason << "QMOMKit failed in cell " << cell << " at (x, y) = (" << mesh_.x(cell) << ", " << mesh_.y(cell) << "), t = " << time << ": " << message;
    std::cerr << reason.str() << '\n';
    summary_ << reason.str() << '\n';
}

void Output::report(const std::string& line)
{
    std::cout << line << '\n';
    summary_ << line << '\n';
}

double Output::total_m00(const std::vector<std::vector<double>>& moments) const
{
    double sum = 0.0;
    for (const std::vector<double>& cell_moments : moments)
    {
        sum += cell_moments[written_[0]] * mesh_.h * mesh_.h;
    }
    return sum;
}

} // namespace cqmom_transport
