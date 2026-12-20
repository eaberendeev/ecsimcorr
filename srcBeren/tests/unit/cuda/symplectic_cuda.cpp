#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <tuple>

#include "diagnostics/Diagnostic.h"
#include "simulation/symplectic/simulation_symplectic.h"
#include "tests/unit/test_support.h"

// The device pass, field flow and walls against the host scheme: the same steps from
// the same initial state must agree to rounding.
namespace {
nlohmann::json thermal_species(const std::string& name, double charge, double mass, double sigma,
                               const nlohmann::json& space) {
    nlohmann::json species = check::species(name, charge, mass, 1, 16);
    // Quiet sampling covers only a rectangle.
    const bool quiet = space.at("type") == "rectangle";
    species["distribution"] = {
        {{"type", "initial"},
         {"density", 1.0},
         {"dist_space", space},
         {"dist_pulse", {{"type", "gaussian"}, {"mean", {0, 0, 0}}, {"sigma", {sigma, sigma, sigma}}}}}};
    if (quiet) {
        species["distribution"][0]["sampling"] = "halton_quiet";
    }
    return species;
}

nlohmann::json periodic_settings() {
    return {{"Scheme", "symplectic"},
            {"Dt", 0.2},
            {"Dx", 0.5},
            {"Dy", 0.5},
            {"Dz", 0.5},
            {"NumCellsX", 8},
            {"NumCellsY", 6},
            {"NumCellsZ", 10},
            {"StartFromTime", 0},
            {"n0", 1e10},
            {"k_particles_reservation", 0},
            {"Symplectic", {{"initial_magnetic", {0.2, -0.1, 0.6}}, {"initial_electric", {0.01, 0.0, -0.02}}}},
            {"diagnostics", {{"outputs", nlohmann::json::array()}}},
            {"Boundary_conditions",
             nlohmann::json::parse(
                 R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])")}};
}

nlohmann::json cylinder_settings() {
    nlohmann::json cfg = periodic_settings();
    cfg["NumCellsX"] = 12;
    cfg["NumCellsY"] = 12;
    cfg["NumCellsZ"] = 8;
    cfg["Dt"] = 0.25;
    cfg["Symplectic"] = nlohmann::json::object();
    cfg["CylinderDomain"] = {{"radius", 2.5}, {"center", {3.0, 3.0}}};
    cfg["ExternalFieldB"] = {{"coils", {{{"z", 2.0}, {"R", 3.0}, {"I", 0.2}}}}};
    cfg["Boundary_conditions"] =
        nlohmann::json::parse(R"([{"open":[{"face":"CYLINDER"},{"face":"ZMIN"},{"face":"ZMAX"}]}])");
    return cfg;
}

std::unique_ptr<SimulationSymplectic> make_simulation(const nlohmann::json& config, const nlohmann::json& species,
                                                      bool device) {
    setenv("BEREN_SYMPLECTIC_CUDA", device ? "1" : "0", 1);
    char name[] = "symplectic_cuda";
    char* argv[] = {name};
    std::unique_ptr<SimulationSymplectic> sim =
        std::make_unique<SimulationSymplectic>(config, nlohmann::json{{"particles", species}}, 1, argv);
    sim->init();
    return sim;
}

bool lexicographic(const Particle& a, const Particle& b) {
    return std::tie(a.coord.x(), a.coord.y(), a.coord.z()) < std::tie(b.coord.x(), b.coord.y(), b.coord.z());
}

std::vector<Particle> sorted_particles(const ParticlesArray& particles) {
    std::vector<Particle> result;
    for (int cell = 0; cell < particles.size(); ++cell) {
        result.insert(result.end(), particles(cell).begin(), particles(cell).end());
    }
    std::sort(result.begin(), result.end(), lexicographic);
    return result;
}

double max_abs(const Field3d& field) {
    return field.data().lpNorm<Eigen::Infinity>();
}

void compare_runs(const nlohmann::json& config, const nlohmann::json& species, int steps, const std::string& label) {
    const std::unique_ptr<SimulationSymplectic> host = make_simulation(config, species, false);
    const std::unique_ptr<SimulationSymplectic> device = make_simulation(config, species, true);
    int lost[2] = {0, 0};
    for (int step = 1; step <= steps; ++step) {
        for (int run = 0; run < 2; ++run) {
            SimulationSymplectic& sim = run == 0 ? *host : *device;
            sim.prepare_step(step);
            sim.make_step(step);
            for (const Species::value_type& entry : sim.species) {
                for (const std::pair<const Face, BoundaryStepEvents>& face : entry.second->step_state.boundary) {
                    lost[run] += face.second.lost_count;
                }
            }
        }
    }
    // The device measures the diagnostic values without copying the fields or the particles.
    check::near(max_abs(host->gauss_defect() - device->gauss_defect()), 0, 1e-11, label + ": Gauss defect");
    Diagnostics host_values(host->species), device_values(device->species);
    host->diagnostic_values(host_values);
    device->diagnostic_values(device_values);
    for (const char* key : {"energyFieldE", "energyFieldB", "energyTotal", "divB", "gaussError"}) {
        const double expected = host_values.values.at(key);
        check::near(device_values.values.at(key), expected, 1e-11 * std::max(1.0, std::abs(expected)),
                    label + ": " + key);
    }
    host->synchronize();
    device->synchronize();
    check::equal(lost[0], lost[1], label + ": wall losses");

    const double field_scale = std::max(max_abs(host->electric), max_abs(host->magnetic));
    check::near(max_abs(host->electric - device->electric), 0, 1e-11 * field_scale, label + ": E");
    check::near(max_abs(host->magnetic - device->magnetic), 0, 1e-11 * field_scale, label + ": B");
    for (const Species::value_type& entry : host->species) {
        const ParticlesArray& a = *entry.second;
        const ParticlesArray& b = *device->species.at(entry.first);
        check::near(max_abs(a.currentOnGrid - b.currentOnGrid), 0, 1e-11 * std::max(1.0, max_abs(a.currentOnGrid)),
                    label + ": current of " + entry.first);
        const std::vector<Particle> pa = sorted_particles(a), pb = sorted_particles(b);
        check::equal(pa.size(), pb.size(), label + ": population of " + entry.first);
        for (size_t i = 0; i < pa.size(); ++i) {
            check::vector(pa[i].coord, pb[i].coord, 1e-11, label + ": position");
            check::vector(pa[i].velocity, pb[i].velocity, 1e-11, label + ": velocity");
        }
    }
    std::cout << label << ": " << lost[0] << " wall losses, fields agree to "
              << max_abs(host->electric - device->electric) / field_scale << "\n";
}

void periodic_plasma() {
    const nlohmann::json box = {{"type", "rectangle"}, {"center", {2.0, 1.5, 2.5}}, {"half_length", {2.0, 1.5, 2.5}}};
    compare_runs(periodic_settings(),
                 nlohmann::json::array(
                     {thermal_species("Electrons", -1, 1, 0.3, box), thermal_species("Ions", 1, 20, 0.05, box)}),
                 6, "periodic plasma");
}

void open_cylinder_with_coils_and_injection() {
    const nlohmann::json column = {{"type", "cylinder_z"}, {"center", {3, 3, 2}}, {"radius", 2.4}, {"half_length", 2}};
    nlohmann::json electrons = thermal_species("Electrons", -1, 1, 0.25, column);
    electrons["distribution"].push_back(nlohmann::json::parse(R"(
      {"type":"injection","dist_space":{"type":"cylinder_z","center":[3,3,2],"radius":0.75,"half_length":0.5},
       "dist_pulse":{"type":"gaussian","mean":[0.15,0,0],"sigma":[0.1,0.1,0.1]},"density":1})"));
    compare_runs(cylinder_settings(), nlohmann::json::array({electrons, thermal_species("Ions", 1, 20, 0.1, column)}),
                 8, "open cylinder");
}

void open_cylinder_with_er0_plate() {
    nlohmann::json cfg = cylinder_settings();
    cfg["Boundary_conditions"] = nlohmann::json::parse(R"([{"open":[{"face":"CYLINDER"},{"face":"ZMAX"}]},
        {"er0":{"face":"ZMIN","profile":"cosine","r0":1.25,"width":1.0,"potential_drop":0.1,"mode":"solv"}}])");
    const nlohmann::json column = {{"type", "cylinder_z"}, {"center", {3, 3, 2}}, {"radius", 2.4}, {"half_length", 2}};
    compare_runs(cfg, nlohmann::json::array({thermal_species("Electrons", -1, 1, 0.2, column)}), 6,
                 "open cylinder er0");
}
}   // namespace

int main() {
    return check::run([] {
        periodic_plasma();
        open_cylinder_with_coils_and_injection();
        open_cylinder_with_er0_plate();
    });
}
