#include "OutputFactory.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <utility>

#include "config/json_settings.h"
#include "coupling/stencil.h"
#include "diagnostics/outputs/EnergySpectrumOutput.h"
#include "diagnostics/outputs/ProbeOutput.h"
#include "diagnostics/outputs/SliceOutputs.h"
#include "diagnostics/outputs/StateOutputs.h"
#include "diagnostics/outputs/TableOutputs.h"
#include "diagnostics/outputs/distribution_output.h"
#include "io/text_input.h"
#include "runtime/logger.h"

namespace {
[[noreturn]] void invalid_setting(const std::string& name, const std::string& reason) {
    const std::string message = "OutputFactory: '" + name + "' " + reason;
    logger::error(message);
    throw std::runtime_error(message);
}

int read_integer(const nlohmann::json& value, const std::string& name) {
    if (!value.is_number_integer() || value.get<double>() < std::numeric_limits<int>::min() ||
        value.get<double>() > std::numeric_limits<int>::max()) {
        invalid_setting(name, "must be an integer in the int range");
    }
    return value.get<int>();
}

double read_coordinate(const nlohmann::json& value, const std::string& name) {
    if (!value.is_number() || !std::isfinite(value.get<double>())) {
        invalid_setting(name, "must contain finite numeric coordinates");
    }
    return value.get<double>();
}

DiagnosticPlanes parse_planes(const nlohmann::json& config, const Domain& domain) {
    DiagnosticPlanes planes;
    if (!config.contains("planes")) {
        return planes;
    }
    const auto& entries = config["planes"];
    if (!entries.is_object()) {
        invalid_setting("planes", "must be an object with x/y/z arrays");
    }
    for (const auto& entry : entries.items()) {
        if (entry.key() != "x" && entry.key() != "y" && entry.key() != "z") {
            invalid_setting("planes", "has unknown axis '" + entry.key() + "'");
        }
    }
    const std::array<std::vector<double>*, 3> coordinates{&planes.x, &planes.y, &planes.z};
    for (int axis = 0; axis < 3; ++axis) {
        const std::string name(1, "xyz"[axis]);
        if (!entries.contains(name)) {
            continue;
        }
        if (!entries[name].is_array()) {
            invalid_setting("planes." + name, "must be an array");
        }
        for (const auto& entry : entries[name]) {
            const double coordinate = read_coordinate(entry, "planes." + name);
            // Same storage index as slice_indices(); check representability before rounding.
            Vector3R point(0, 0, 0);
            point[axis] = coordinate;
            const double index = domain.to_storage_cell_coordinates(point)[axis];
            if (!std::isfinite(index) || index <= std::numeric_limits<int>::min() + 1.0 ||
                index >= std::numeric_limits<int>::max() - 1.0) {
                invalid_setting("planes." + name, "cannot be represented as a plane index");
            }
            coordinates[axis]->push_back(coordinate);
        }
    }
    return planes;
}

int get_interval(const nlohmann::json& config, int default_val = 1) {
    const int interval = config.contains("interval") ? read_integer(config["interval"], "interval") : default_val;
    if (interval <= 0) {
        invalid_setting("interval", "must be > 0");
    }
    return interval;
}

// For 2D slices, an absent interval means no instantaneous output.
int get_slice_interval(const nlohmann::json& config) {
    return config.contains("interval") ? get_interval(config) : 0;
}

int get_average_steps(const nlohmann::json& config) {
    const int steps = config.contains("average_steps") ? read_integer(config["average_steps"], "average_steps") : 0;
    if (steps < 0) {
        invalid_setting("average_steps", "must be >= 0");
    }
    return steps;
}

// `guiding_centers`: species of the drift-kinetic model, accepted only by the
// grid-moment outputs; `all` includes them there.
std::vector<std::string> resolve_species_names(const Species& all_species, const nlohmann::json& config,
                                               const std::vector<std::string>& guiding_centers = {},
                                               const std::string& output = "") {
    std::vector<std::string> names;
    if (!config.contains("species") || (config["species"].is_string() && config["species"] == "all")) {
        for (const auto& kv : all_species) {
            names.push_back(kv.first);
        }
        names.insert(names.end(), guiding_centers.begin(), guiding_centers.end());
        return names;
    }
    const auto& entries = config["species"];
    if (!entries.is_array()) {
        invalid_setting("species", "must be 'all' or an array of species names");
    }
    for (const auto& entry : entries) {
        if (!entry.is_string()) {
            invalid_setting("species", "must contain only species names");
        }
        const auto name = entry.get<std::string>();
        const bool guiding_center =
            std::find(guiding_centers.begin(), guiding_centers.end(), name) != guiding_centers.end();
        if (!all_species.contains(name) && !guiding_center) {
            invalid_setting("species", "contains unknown species '" + name + "'" +
                                           (output.empty() ? "" : " (" + output + " supports kinetic species only)"));
        }
        names.push_back(name);
    }
    return names;
}

// {"projection": ..., "axes": [{"min", "max", "bins"} x 2], "region": {"min": [x, y, z], "max": [x, y, z]}};
// the region defaults to the whole box. vpar_mu selects guiding-centre species,
// the other projections kinetic ones; `all` takes the matching species only.
std::unique_ptr<IDiagnosticOutput> make_distribution_output(const nlohmann::json& config, const Domain& domain,
                                                            const Species& species,
                                                            const std::vector<std::string>& guiding_centers,
                                                            int index) {
    DistributionRequest request;
    if (!config.contains("projection") || !config["projection"].is_string()) {
        invalid_setting("projection", "must be one of vx_vy, vz_vxy, vr_vphi, vpar_mu");
    }
    request.projection = config["projection"].get<std::string>();
    const bool guiding = request.projection == "vpar_mu";
    if (!guiding && request.projection != "vx_vy" && request.projection != "vz_vxy" &&
        request.projection != "vr_vphi") {
        invalid_setting("projection", "must be one of vx_vy, vz_vxy, vr_vphi, vpar_mu");
    }
    if (!config.contains("axes") || !config["axes"].is_array() || config["axes"].size() != 2) {
        invalid_setting("axes", "must be two objects {min, max, bins}");
    }
    for (int a = 0; a < 2; ++a) {
        const nlohmann::json& axis = config["axes"][a];
        if (!axis.is_object()) {
            invalid_setting("axes", "must be two objects {min, max, bins}");
        }
        request.axes[a] = {get_checked<double>(axis, "min"), get_checked<double>(axis, "max"),
                           get_checked<int>(axis, "bins")};
        if (!(request.axes[a].min < request.axes[a].max) || request.axes[a].bins < 1) {
            invalid_setting("axes", "need min < max and bins >= 1");
        }
    }
    request.region_min = domain.geom.box_min;
    request.region_max = domain.geom.box_max;
    if (config.contains("region")) {
        const nlohmann::json& region = config["region"];
        for (const char* key : {"min", "max"}) {
            if (!region.contains(key) || !region[key].is_array() || region[key].size() != 3) {
                invalid_setting("region", "needs min and max as [x, y, z]");
            }
            Vector3R& target = std::string(key) == "min" ? request.region_min : request.region_max;
            for (int d = 0; d < 3; ++d) {
                target[d] = region[key][d].get<double>();
            }
        }
        for (int d = 0; d < 3; ++d) {
            if (!(request.region_min[d] < request.region_max[d])) {
                invalid_setting("region", "needs min < max on every axis");
            }
        }
    }
    const std::function<bool(const std::string&)> is_guiding = [&](const std::string& name) {
        return std::find(guiding_centers.begin(), guiding_centers.end(), name) != guiding_centers.end();
    };
    std::vector<std::string> names;
    const bool all = !config.contains("species") || (config["species"].is_string() && config["species"] == "all");
    for (const std::string& name : resolve_species_names(species, config, guiding_centers)) {
        if (is_guiding(name) == guiding) {
            names.push_back(name);
        } else if (!all) {
            invalid_setting("projection", request.projection + " does not apply to species '" + name + "'");
        }
    }
    const std::string basename = config.value("name", "f_" + request.projection + "_" + std::to_string(index));
    return std::make_unique<DistributionOutput>(names, request, get_interval(config), basename);
}

SliceOutputSettings parse_slice_settings(const nlohmann::json& config, const Domain& domain) {
    const int interval = get_slice_interval(config);
    const int average_steps = get_average_steps(config);
    return {parse_planes(config, domain), interval, average_steps};
}

std::vector<OutputField> parse_fields(const nlohmann::json& config, const Field3d& en, const Field3d& bn,
                                      const Field3d& external_e, const Field3d& external_b) {
    const auto entries = config.contains("fields") ? config["fields"] : nlohmann::json::array({"E", "B"});
    if (!entries.is_array()) {
        invalid_setting("fields", "must be an array of field names");
    }
    const std::array<std::pair<const char*, OutputField>, 6> fields{{{"E", {"FieldE", &en, &external_e}},
                                                                     {"B", {"FieldB", &bn, &external_b}},
                                                                     {"En", {"FieldEn", &en}},
                                                                     {"Bn", {"FieldBn", &bn}},
                                                                     {"E_ex", {"FieldE_external", &external_e}},
                                                                     {"B_init", {"FieldBInit", &external_b}}}};
    std::vector<OutputField> selected;
    for (const auto& entry : entries) {
        if (!entry.is_string()) {
            invalid_setting("fields", "must contain only field names");
        }
        const auto name = entry.get<std::string>();
        const auto field =
            std::find_if(fields.begin(), fields.end(), [&](const auto& candidate) { return name == candidate.first; });
        if (field == fields.end() || (name == "B_init" && config["type"] != "fields_2d")) {
            invalid_setting("fields",
                            "contains unsupported field '" + name + "' for " + config["type"].get<std::string>());
        }
        selected.push_back(field->second);
    }
    return selected;
}

std::vector<int> parse_timesteps(const nlohmann::json& config) {
    std::vector<int> steps;
    if (!config.contains("timesteps")) {
        return steps;
    }
    if (!config["timesteps"].is_array()) {
        invalid_setting("timesteps", "must be an array");
    }
    for (const auto& entry : config["timesteps"]) {
        const int step = read_integer(entry, "timesteps");
        if (step < 0) {
            invalid_setting("timesteps", "must contain nonnegative steps");
        }
        steps.push_back(step);
    }
    return steps;
}

std::vector<Vector3R> parse_probe_points(const nlohmann::json& config, const Domain& domain) {
    std::vector<Vector3R> points;
    if (!config.contains("points")) {
        return points;
    }
    if (!config["points"].is_array()) {
        invalid_setting("points", "must be an array of [x,y,z] points");
    }
    for (const auto& entry : config["points"]) {
        if (!entry.is_array() || entry.size() != 3) {
            invalid_setting("points", "must contain [x,y,z] points");
        }
        const Vector3R point(read_coordinate(entry[0], "points"), read_coordinate(entry[1], "points"),
                             read_coordinate(entry[2], "points"));
        const Vector3R normalized = domain.to_cell_coordinates(point);
        for (int axis = 0; axis < 3; ++axis) {
            if (!std::isfinite(normalized[axis]) || normalized[axis] <= std::numeric_limits<int>::min() + 1.0 ||
                normalized[axis] >= std::numeric_limits<int>::max() - 1.0) {
                invalid_setting("points", "has a probe outside the interpolation stencil");
            }
        }
        const Stencil3D<2> integer = make_point_stencil<ShapeType::Linear>(normalized);
        const Stencil3D<2> half = make_point_stencil<ShapeType::Linear>(normalized, Vector3R::Constant(0.5));
        const Vector3I integer_start = to_storage_index(integer.origin);
        const Vector3I half_start = to_storage_index(half.origin);
        for (int axis = 0; axis < 3; ++axis) {
            for (const Vector3I* start : {&integer_start, &half_start}) {
                const int lower = (*start)[axis];
                // Both nodes are read even when the weight of one is zero.
                if (lower < 0 || lower >= domain.size()[axis] - 1) {
                    invalid_setting("points", "has a probe outside the interpolation stencil");
                }
            }
        }
        points.push_back(point);
    }
    return points;
}

}   // namespace

// ============================================================
//  OutputFactory
// ============================================================
std::vector<std::unique_ptr<IDiagnosticOutput>> OutputFactory::create(
    const nlohmann::json& diag_config, const Domain& domain, const Species& species,
    const nlohmann::json& system_config, const Field3d& fieldEn, const Field3d& fieldBn, const Field3d& fieldE_external,
    const Field3d& fieldBInit, const std::vector<std::string>& guiding_centers) {
    if (!diag_config.is_object()) {
        invalid_setting("diagnostics", "must be an object");
    }
    if (!diag_config.contains("outputs")) {
        return {};
    }
    if (!diag_config["outputs"].is_array()) {
        throw std::runtime_error(
            "OutputFactory: missing 'outputs' array in diagnostics config. "
            "Update your gen_config.py to use the new format.");
    }
    return create_from_list(diag_config["outputs"], domain, species, system_config, fieldEn, fieldBn, fieldE_external,
                            fieldBInit, guiding_centers);
}

std::vector<std::unique_ptr<IDiagnosticOutput>> OutputFactory::create_from_list(
    const nlohmann::json& outputs, const Domain& domain, const Species& species, const nlohmann::json& system_config,
    const Field3d& fieldEn, const Field3d& fieldBn, const Field3d& fieldE_external, const Field3d& fieldBInit,
    const std::vector<std::string>& guiding_centers) {
    std::vector<std::unique_ptr<IDiagnosticOutput>> result;

    for (const auto& cfg : outputs) {
        if (!cfg.is_object() || !cfg.contains("type") || !cfg["type"].is_string()) {
            invalid_setting("type", "must be specified as a string in every output object");
        }
        const std::string type = cfg["type"].get<std::string>();

        if (type == "charge_continuity") {
            if (system_config.value("Scheme", std::string()) != "ecsim_corr") {
                invalid_setting("charge_continuity", "requires the ECSIM-Corr trajectory current");
            }
            result.push_back(
                std::make_unique<ChargeContinuityOutput>(get_checked<double>(system_config, "Dt"), get_interval(cfg)));
        } else if (type == "energy_balance") {
            result.push_back(
                std::make_unique<EnergyBalanceOutput>(get_checked<double>(system_config, "Dt"), get_interval(cfg)));
        } else if (type == "boundary_stats") {
            result.push_back(
                std::make_unique<BoundaryOutput>(get_checked<double>(system_config, "Dt"), get_interval(cfg)));
        } else if (type == "console_summary") {
            result.push_back(std::make_unique<ConsoleOutput>(get_checked<double>(system_config, "Dt")));
        } else if (type == "fields_2d") {
            result.push_back(
                std::make_unique<Fields2DOutput>(domain, parse_slice_settings(cfg, domain),
                                                 parse_fields(cfg, fieldEn, fieldBn, fieldE_external, fieldBInit)));
        } else if (type == "density_2d" || type == "current_2d" || type == "pressure_2d") {
            const auto quantity = type == "density_2d"   ? SpeciesGridQuantity::Density
                                  : type == "current_2d" ? SpeciesGridQuantity::Current
                                                         : SpeciesGridQuantity::SecondMoment;
            result.push_back(std::make_unique<Species2DOutput>(domain, parse_slice_settings(cfg, domain),
                                                               resolve_species_names(species, cfg, guiding_centers),
                                                               quantity));
        } else if (type == "distribution_function") {
            result.push_back(
                make_distribution_output(cfg, domain, species, guiding_centers, static_cast<int>(result.size())));
        } else if (type == "energy_spectrum") {
            result.push_back(std::make_unique<EnergySpectrumOutput>(resolve_species_names(species, cfg, {}, type),
                                                                    get_interval(cfg)));
        } else if (type == "recovery") {
            // Recovery is optional: absent interval disables it, but an
            // explicitly configured interval must be positive.
            if (cfg.contains("interval")) {
                const int interval = get_interval(cfg);
                result.push_back(std::make_unique<RecoveryOutput>(fieldEn, fieldBn, species, interval,
                                                                  system_config.value("StartTimeStep", 0)));
            }
        } else if (type == "fields_3d") {
            result.push_back(std::make_unique<Fields3DOutput>(
                parse_fields(cfg, fieldEn, fieldBn, fieldE_external, fieldBInit), parse_timesteps(cfg)));
        } else if (type == "charge_density_2d" || type == "total_current_2d") {
            const auto quantity =
                type == "charge_density_2d" ? TotalGridQuantity::ChargeDensity : TotalGridQuantity::Current;
            result.push_back(
                std::make_unique<TotalGrid2DOutput>(domain, parse_planes(cfg, domain), get_interval(cfg), quantity));
        } else if (type == "full3d_all") {
            result.push_back(std::make_unique<Full3DAllOutput>(fieldEn, fieldBn, fieldE_external, fieldBInit, species,
                                                               parse_timesteps(cfg)));
        } else if (type == "probes") {
            result.push_back(std::make_unique<ProbeOutput>(resolve_species_names(species, cfg, guiding_centers),
                                                           parse_probe_points(cfg, domain), get_interval(cfg)));
        } else {
            const std::string msg = "OutputFactory: unknown output type '" + type + "'";
            logger::error(msg);
            throw std::runtime_error(msg);
        }
    }
    return result;
}
