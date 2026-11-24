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
    line << "case " << settings.case_name << ", configuration " << settings.configuration.filename().string() << ", " << exponents.size()
         << " moments per cell, " << mesh.cells << " cells, h = " << mesh.h << ", Courant number " << problem.courant;
    report(line.str());
}

void Output::write_profiles(const double time, const std::vector<std::vector<double>>& moments, const std::vector<std::vector<double>>& exact)
{
    std::ofstream text(directory_ / (label_ + "_t" + time_label(time) + ".txt"));
    text.imbue(std::locale::classic());
    text << std::setprecision(10) << "# x";
    for (const char* prefix : {"", "exact_"})
    {
        for (const char* written_name : written_names)
        {
            text << ' ' << prefix << written_name;
        }
    }
    text << '\n';
    for (std::size_t cell = 0; cell < mesh_.cells; ++cell)
    {
        text << mesh_.x(cell);
        for (const std::vector<std::vector<double>>* source : {&moments, &exact})
        {
            for (const std::size_t m : written_)
            {
                text << ' ' << (*source)[cell][m];
            }
        }
        text << '\n';
    }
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
    reason << "QMOMKit failed in cell " << cell << " at x = " << mesh_.x(cell) << ", t = " << time << ": " << message;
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
        sum += cell_moments[written_[0]] * mesh_.h;
    }
    return sum;
}

} // namespace cqmom_transport
