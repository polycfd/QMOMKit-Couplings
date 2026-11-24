#pragma once

// The settings of a run, read from the command line.

#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

namespace cqmom_transport
{

struct Settings
{
    std::string case_name;
    // The node counts of the velocity components u and v. CQMOM reconstructs up to node_counts[0] values of u, and up to node_counts[1] values of
    // v for each of them.
    std::vector<std::size_t> node_counts;
    std::size_t cells_per_side = 0; // zero keeps the number of cells of the case
    std::filesystem::path output = "output";
};

Settings read_settings(int argc, char* argv[]);

// The name of a run in the output, N<Nu>x<Nv>.
std::string run_label(const Settings& settings);

} // namespace cqmom_transport
