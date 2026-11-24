#include "settings.hpp"

#include <stdexcept>

namespace cqmom_transport
{

Settings read_settings(const int argc, char* argv[])
{
    Settings settings;
    for (int i = 1; i < argc; ++i)
    {
        // Every option has one value, apart from --nodes, which has two.
        const std::string option = argv[i];
        const int value_count = option == "--nodes" ? 2 : 1;
        if (i + value_count >= argc)
        {
            throw std::invalid_argument("The option " + option + (value_count == 2 ? " needs two values." : " needs a value."));
        }
        const std::string value = argv[i + 1];
        if (option == "--case")
        {
            settings.case_name = value;
        }
        else if (option == "--nodes")
        {
            settings.node_counts = {std::stoul(value), std::stoul(argv[i + 2])};
        }
        else if (option == "--cells")
        {
            settings.cells_per_side = std::stoul(value);
        }
        else if (option == "--output")
        {
            settings.output = value;
        }
        else
        {
            throw std::invalid_argument("Unknown option " + option + ".");
        }
        i += value_count;
    }
    if (settings.case_name.empty() || settings.node_counts.size() != 2 || settings.node_counts[0] == 0 || settings.node_counts[1] == 0)
    {
        throw std::invalid_argument("Usage: cqmomTransport2D --case <case> --nodes <Nu> <Nv> [--cells <n>] [--output <dir>]");
    }
    return settings;
}

std::string run_label(const Settings& settings)
{
    return "N" + std::to_string(settings.node_counts[0]) + "x" + std::to_string(settings.node_counts[1]);
}

} // namespace cqmom_transport
