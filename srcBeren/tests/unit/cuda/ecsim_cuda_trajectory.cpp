// CUDA trajectory current against the independent Esirkepov reference.
//
// ecsim_cuda::drift_and_deposit / push_and_deposit deposit the same four-node
// quadratic path current as coupling::drift_and_deposit_current_reference.
// Covered here: an interior drift, an oblique crossing, a reflected ZMIN leg,
// absorption at XMAX, a periodic crossing through the ghost band, and the
// Boris-push composition with its predictor work term.

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "config/boundary_config.h"
#include "coupling/current.h"
#include "particles/boris_pusher.h"
#include "particles/particle_path.h"
#include "simulation/boundary_conditions.h"
#include "simulation/ecsim_corr/algorithms_ecsim_corr.h"
#include "simulation/ecsim_corr/cuda/cuda_trajectory.h"
#include "tests/unit/test_support.h"

namespace {
constexpr double half_dt = 0.2;
constexpr double dt = 0.4;

struct TrajectorySetup {
    Domain domain;
    // Electron reflection is keyed on the species name and the threshold is
    // stored in MC2 units by boundary_conditions_from_config.
    nlohmann::json config = check::species("Electrons", -1.0, 1.0, 2.0, 4);
};

TrajectorySetup make_setup() {
    TrajectorySetup setup;
    setup.domain.init(Vector3I(6, 5, 4), Vector3R(0.7, 1.1, 0.9));
    return setup;
}

void add_particle(ParticlesArray& species, const Vector3R& position, const Vector3R& velocity) {
    species.add_particle(Particle(position, velocity));
}

void compare_states(const ParticlesArray& reference, const ParticlesArray& device, double tolerance) {
    check::require(reference.size() == device.size(), "trajectory changed the binning");
    for (int cell = 0; cell < reference.size(); ++cell) {
        check::require(reference(cell).size() == device(cell).size(), "trajectory changed the particle count");
        for (std::size_t i = 0; i < reference(cell).size(); ++i) {
            check::vector(device(cell)[i].coord, reference(cell)[i].coord, tolerance, "trajectory particle position");
            check::vector(device(cell)[i].velocity, reference(cell)[i].velocity, tolerance,
                          "trajectory particle velocity");
        }
    }
}

void compare_currents(const Field3d& reference, const Field3d& device, double tolerance, const std::string& what) {
    check::near((device.data() - reference.data()).norm(), 0.0, tolerance, "CUDA " + what + " current");
}

void drift_matches_reference(const Vector3R& position, const Vector3R& velocity, const std::string& boundaries,
                             const std::string& what) {
    const TrajectorySetup setup = make_setup();
    BoundaryConditionHandler handler =
        boundary_conditions_from_config(nlohmann::json::parse(boundaries), setup.domain);
    ParticlesArray reference(setup.config, setup.domain), device(setup.config, setup.domain);
    add_particle(reference, position, velocity);
    add_particle(device, position, velocity);
    Field3d reference_current(setup.domain.size(), 3), device_current(setup.domain.size(), 3);
    reference_current.setZero();
    device_current.setZero();
    ParticleBoundaryEvents reference_events, device_events;
    const PathPolicy reference_policy = handler.path_policy(reference, setup.domain, &reference_events);
    const PathPolicy device_policy = handler.path_policy(device, setup.domain, &device_events);
    coupling::drift_and_deposit_current_reference<ShapeType::Quadratic>(reference, half_dt, reference_current,
                                                                       reference_policy);
    ecsim_cuda::drift_and_deposit(device, half_dt, device_current, device_policy);
    compare_currents(reference_current, device_current, 1e-13, what);
    compare_states(reference, device, 0.0);
    check::require(reference_events.size() == device_events.size(), "CUDA and CPU path classification differ");
}

void push_matches_production(const Vector3R& position, const Vector3R& velocity) {
    const TrajectorySetup setup = make_setup();
    const nlohmann::json config = setup.config;
    ParticlesArray reference(config, setup.domain), device(config, setup.domain);
    add_particle(reference, position, velocity);
    add_particle(device, position, velocity);
    Field3d electric(setup.domain.size(), 3), magnetic(setup.domain.size(), 3);
    const Vector3R e_field(0.02, -0.03, 0.01), b_field(-0.2, 0.3, 0.1);
    for (int i = 0; i < electric.capacity(); ++i) {
        electric[i] = e_field[i % 3] + 0.005 * std::sin(0.31 * i);
        magnetic[i] = b_field[i % 3] + 0.02 * std::cos(0.19 * i);
    }
    Field3d reference_current(setup.domain.size(), 3), device_current(setup.domain.size(), 3);
    reference_current.setZero();
    device_current.setZero();
    double reference_power = 0.0, device_power = 0.0;
    fused_push_and_deposit<ShapeType::Quadratic>(reference, electric, magnetic, dt, half_dt, reference_current,
                                                 reference_power, PathPolicy::none());
    ecsim_cuda::push_and_deposit(device, electric, magnetic, dt, half_dt, device_current, device_power,
                                 PathPolicy::none());
    compare_currents(reference_current, device_current, 1e-13, "push");
    compare_states(reference, device, 1e-14);
    check::near(device_power, reference_power, 1e-13 * std::max(1.0, std::abs(reference_power)),
                "CUDA push predictor work");
}
}   // namespace

int main() {
    return check::run([] {
               check::scenario("Interior drift deposits the reference path current",
                               [] { drift_matches_reference(Vector3R(1.8, 2.4, 1.5), Vector3R(0.4, -0.3, 0.35), "{}",
                                                            "interior drift"); });
               check::scenario("Cell-crossing drift deposits the reference path current",
                               [] { drift_matches_reference(Vector3R(2.05, 2.6, 1.75), Vector3R(1.1, -0.9, 0.8), "{}",
                                                            "oblique drift"); });
               check::scenario("Displacement beyond the four-node envelope rebases like the reference",
                               [] { drift_matches_reference(Vector3R(1.5, 2.4, 1.5), Vector3R(4.0, -1.0, 0.5), "{}",
                                                            "rebased drift"); });
               check::scenario("Reflected electron deposits both path legs",
                               [] {
                                   drift_matches_reference(
                                       Vector3R(2.1, 2.75, 0.15), Vector3R(0.0, 0.0, -1.2),
                                       R"({"Boundary_conditions":[{"electron_reflection":{"face":"ZMIN","radius":2,"energy_threshold":2000}}]})",
                                       "reflected drift");
                               });
               check::scenario("Absorbed particle deposits up to the open wall",
                               [] {
                                   drift_matches_reference(
                                       Vector3R(4.05, 2.0, 1.5), Vector3R(1.0, 0.0, 0.0),
                                       R"({"Boundary_conditions":[{"open":[{"face":"XMAX"}]}]})", "absorbed drift");
                               });
               check::scenario("Segment entering the upper ghost band is clipped like the reference",
                               [] {
                                   drift_matches_reference(Vector3R(4.15, 2.0, 1.5), Vector3R(0.5, 0.0, 0.0), "{}",
                                                           "ghost-band drift");
                               });
               check::scenario("Boris push and drift match the production deposit",
                               [] { push_matches_production(Vector3R(1.9, 2.3, 1.6), Vector3R(0.3, -0.25, 0.2)); });
           });
}
