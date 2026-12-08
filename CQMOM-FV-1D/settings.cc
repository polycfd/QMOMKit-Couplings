#include "settings.hpp"

#include <stdexcept>

namespace cqmom_transport
{

Settings read_settings(const int argc, char* argv[])
{
    Settings settings;
    for (int i = 1; i < argc; i += 2)
    {
        // Every option has one value.
        const std::string option = argv[i];
        if (i + 1 >= argc)
        {
            throw std::invalid_argument("The option " + option + " needs a value.");
        }
        const std::string value = argv[i + 1];
        if (option == "--case")
        {
            settings.case_name = value;
        }
        else if (option == "--configuration")
        {
            settings.configuration = value;
        }
        else if (option == "--cells")
        {
            settings.cells = std::stoul(value);
        }
        else if (option == "--output")
        {
            settings.output = value;
        }
        else
        {
            throw std::invalid_argument("Unknown option " + option + ".");
        }
    }
    if (settings.case_name.empty() || settings.configuration.empty())
    {
        throw std::invalid_argument("Usage: cqmomTransport1D --case <case> --configuration <file.qmom> [--cells <n>] [--output <dir>]");
    }
    return settings;
}

std::string run_label(const Settings& settings)
{
    return settings.configuration.stem().string();
}

} // namespace cqmom_transport
