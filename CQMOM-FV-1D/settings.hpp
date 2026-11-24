#pragma once

// The settings of a run, read from the command line.

#include <cstddef>
#include <filesystem>
#include <string>

namespace cqmom_transport
{

struct Settings
{
    std::string case_name;
    // The QMOMKit configuration file of the CQMOM case: the node counts and the QMOM families of the size and the velocity, and the options of the
    // reconstruction.
    std::filesystem::path configuration;
    std::size_t cells = 0; // zero keeps the number of cells of the case
    std::filesystem::path output = "output";
};

Settings read_settings(int argc, char* argv[]);

// The name of a run in the output, the name of its configuration file without the extension .qmom.
std::string run_label(const Settings& settings);

} // namespace cqmom_transport
