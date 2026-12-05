#include "input_validation.h"
#include "input_keys_spec.h"

#include <cmath>
#include <stdexcept>

using json = nlohmann::json;

const json& input_spec() {
    static const json spec = json::parse(input_keys::spec_json());
    return spec;
}

json mode_keys(const json& spec, const std::string& run_mode) {
    const json& mode = spec.at("run_modes").at(run_mode);
    json keys;
    if (mode.contains("extends")) {
        keys = mode_keys(spec, mode.at("extends").get<std::string>());
        if (mode.contains("exclude")) {
            for (const auto& excluded : mode.at("exclude")) {
                keys.erase(excluded.get<std::string>());
            }
        }
    } else {
        keys = spec.at("common");
    }
    for (const auto& item : mode.at("keys").items()) {
        keys[item.key()] = item.value();
    }
    return keys;
}

namespace {

bool is_whole(const json& value) {
    if (value.is_number_integer()) {
        return true;
    }
    if (value.is_number_float()) {
        double v = value.get<double>();
        return std::isfinite(v) && std::floor(v) == v;
    }
    return false;
}

bool is_negative(const json& value) {
    return value.is_number() && value.get<double>() < 0.0;
}

std::string type_error(const std::string& key, const json& entry, const json& value) {
    const std::string kind = entry.at("type").get<std::string>();
    bool ok = false;
    if (kind == "float") {
        ok = value.is_number();
    } else if (kind == "count" || kind == "integer") {
        ok = is_whole(value);
        if (ok && kind == "count" && is_negative(value)) {
            return "'" + key + "' must be >= 0, got " + value.dump();
        }
    } else if (kind == "bool") {
        ok = value.is_boolean();
    } else if (kind == "string") {
        ok = value.is_string();
        if (ok && entry.contains("choices")) {
            bool found = false;
            for (const auto& choice : entry.at("choices")) {
                found = found || choice == value;
            }
            if (!found) {
                return "'" + key + "' must be one of " + entry.at("choices").dump() + ", got " + value.dump();
            }
        }
    } else if (kind == "count_list") {
        ok = value.is_array();
        if (ok) {
            for (const auto& element : value) {
                ok = ok && element.is_number_integer() && !is_negative(element);
            }
        }
    } else {
        throw std::invalid_argument("input_keys.json: unknown type '" + kind + "' of '" + key + "'");
    }
    return ok ? std::string() : "'" + key + "' must be of type " + kind + ", got " + value.dump();
}

}  // namespace

InputCheck validate_input(const json& config, const json& spec) {
    InputCheck check;
    if (!config.is_object()) {
        check.errors.push_back("the input must be a JSON object");
        return check;
    }
    std::vector<std::string> modes;
    for (const auto& item : spec.at("run_modes").items()) {
        modes.push_back(item.key());
    }
    if (!config.contains("run_mode") || !config.at("run_mode").is_string() ||
        !spec.at("run_modes").contains(config.at("run_mode").get<std::string>())) {
        check.errors.push_back("'run_mode' must be one of " + json(modes).dump() + ", got " +
                               (config.contains("run_mode") ? config.at("run_mode").dump() : std::string("nothing")));
        return check;
    }
    const std::string run_mode = config.at("run_mode").get<std::string>();
    const json keys = mode_keys(spec, run_mode);
    const json& mode = spec.at("run_modes").at(run_mode);
    const json ignored = mode.contains("ignored") ? mode.at("ignored") : json::object();

    for (const auto& item : config.items()) {
        if (keys.contains(item.key())) {
            std::string message = type_error(item.key(), keys.at(item.key()), item.value());
            if (!message.empty()) {
                check.errors.push_back(message);
            }
        } else if (ignored.contains(item.key())) {
            check.warnings.push_back("'" + item.key() + "' has no effect in run_mode '" + run_mode + "': " +
                                     ignored.at(item.key()).get<std::string>());
        } else {
            check.errors.push_back("unknown key '" + item.key() + "' for run_mode '" + run_mode + "'");
        }
    }
    for (const auto& item : keys.items()) {
        if (item.value().value("required", false) && !config.contains(item.key())) {
            check.errors.push_back("required key '" + item.key() + "' is missing");
        }
    }
    return check;
}
