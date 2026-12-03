# include "output_format.h"

# include <nlohmann/json.hpp>

namespace output_format {

void write_output_format(const std::string& lifetime_filename, const std::vector<unsigned int>& fluorescence_limits) {
    nlohmann::ordered_json files;
    files["gillespie_timesteps.bin"] = dtype<real_t>();
    files["gillespie_process.bin"] = dtype<reaction_t>();
    files["gillespie_interval_times.bin"] = dtype<real_t>();
    files["gillespie_lengths.bin"] = dtype<count_t>();
    files["gillespie_cappers.bin"] = dtype<count_t>();
    files["gillespie_sequestrated.bin"] = dtype<count_t>();
    files[lifetime_filename] = dtype<real_t>();
    files["gillespie_frap.bin"] = dtype<fluorescence_t>();
    files["gillespie_frap_times.bin"] = dtype<real_t>();
    for (unsigned int limit : fluorescence_limits) {
        files["gillespie_frap_limit" + std::to_string(limit) + ".bin"] = dtype<fluorescence_t>();
    }

    nlohmann::ordered_json format;
    format["format_version"] = version;
    format["byte_order"] = "little";
    format["files"] = files;

    std::ofstream out("output_format.json");
    out << format.dump(4) << "\n";
}

}  // namespace output_format
